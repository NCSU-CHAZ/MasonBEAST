# Script to run L2R MAE training on HPC
# Version: lower beach only (cross-shore index >= 200). ALL lower-beach data is normalized with
# one global mean and standard deviation (computed from the training surveys only) before it is
# given to the MAE. No per-survey demeaning and no per-window normalization.
# Gaps are filled only when bounded by observed data on both sides.
import os
import re
import gc
import json
from collections import Counter

# Force non-interactive backend BEFORE importing pyplot (prevents crashes on HPC)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation

import numpy as np
import pandas as pd
from scipy.io import loadmat

from sklearn.model_selection import train_test_split

import tensorflow as tf
tf.config.threading.set_intra_op_parallelism_threads(8)
tf.config.threading.set_inter_op_parallelism_threads(2)
import keras
from tensorflow.keras import layers
from tensorflow.keras.models import Model


# ==========================================
# 0. CONFIGURATION
# ==========================================

LOWER_BEACH_START = 200   # only cross-shore index >= this is trained on and reconstructed
WINDOW_NORM = False       # False: model works on the globally normalized elevations as they are.
                          # True: also normalize each window by its visible mean/std.
SD_FLOOR = 0.02           # m; floor on the per-window std (only used when WINDOW_NORM=True)
RECON_BATCH = 2048        # windows per model call during reconstruction


CONTEXT_FRACTION = 0.25   # visible context required on EACH side of a gap, as a fraction
                          # of the window. 0.125 = original (gaps up to ~75% of the window);
                          # 0.25 = gaps up to ~50% of the window (easier task, more iterations).
# Runs with a non-default CONTEXT_FRACTION save into a subfolder (e.g. .../dense1820_L2R/ctx25/)
RUN_SUBDIR = "" if CONTEXT_FRACTION == 0.125 else f"ctx{int(round(CONTEXT_FRACTION * 100))}"


def context_for(window_size):
    """Observed points required on EACH side of a gap inside a window.
    The largest gap a window can fill is window_size - 2 * context_for(window_size)."""
    return max(2, int(int(window_size) * CONTEXT_FRACTION))


def max_gap_for(window_size):
    return int(window_size) - 2 * context_for(window_size)


# ==========================================
# 1. DATA LOADING & PREPROCESSING FUNCTIONS
# ==========================================

def loadNprep(training_datapath):
    raw_mat = loadmat(training_datapath)
    train_struct = raw_mat['tran_struct']

    all_trans = []
    names = []

    for elem in train_struct.ravel():
        name = elem['name'].item()
        data_matrix = elem['data']

        temp_df = pd.DataFrame(data_matrix)
        temp_df['name'] = name

        all_trans.append(temp_df)
        names.append(name)

    train_trans_df = pd.concat(
        all_trans, axis=0, keys=names, names=['transect_name', 'original_index']
    )
    train_ds1 = train_trans_df.drop(columns=['name'])
    print("Dataset 1 Shape:", train_ds1.shape)

    return train_ds1


def sort_transects(ds, descending=True):
    transects = {
        transect_name: group.droplevel('transect_name')
        for transect_name, group in ds.groupby(level='transect_name')
    }
    print(f"{len(transects)} transects in given ds")

    def extract_y_loc(name):
        match = re.search(r'y([-+]?\d+\.?\d*)', name)
        if match:
            return float(match.group(1))
        return 0

    sorted_transect_keys = sorted(
        transects.keys(), key=extract_y_loc, reverse=descending
    )
    sorted_transects = {k: transects[k] for k in sorted_transect_keys}
    return sorted_transects


def compute_norm_stats(df):
    """One mean and one standard deviation over every observed lower-beach value in df."""
    vals = df.to_numpy(dtype=float)
    vals = vals[~np.isnan(vals)]
    return {"mean": float(vals.mean()), "std": float(vals.std()), "n_values": int(vals.size)}


def normalize(df, norm_stats):
    return (df - norm_stats["mean"]) / norm_stats["std"]


def denormalize(df, norm_stats):
    """Back to metres."""
    return df * norm_stats["std"] + norm_stats["mean"]


def save_norm_stats(norm_stats, *folders):
    for p in folders:
        with open(os.path.join(p, "norm_stats.json"), "w") as f:
            json.dump(norm_stats, f, indent=1)


def load_norm_stats(path):
    with open(path) as f:
        return json.load(f)


def build_datasets(mat_path):
    """
    Returns
      ds_full  : full profiles (all cross-shore rows), raw elevation (m)
      ds_lower : lower beach only (CrossShore >= LOWER_BEACH_START), raw elevation (m)
    Normalization is applied in train_MAE, after the split, using training surveys only.
    """
    tran = loadNprep(mat_path)
    sorted_dict = sort_transects(tran, descending=True)
    ds_full = pd.concat(sorted_dict)
    ds_full.index.names = ["Transect", "CrossShore"]
    ds_full = ds_full.apply(pd.to_numeric, errors="coerce").astype(float)

    ds_lower = ds_full[ds_full.index.get_level_values("CrossShore") >= LOWER_BEACH_START].copy()
    print(f"Lower beach dataset (CrossShore >= {LOWER_BEACH_START}): {ds_lower.shape}")
    return ds_full, ds_lower


# ==========================================
# 2. GAP UTILITIES
# ==========================================

def bounded_gaps(valid):
    """
    valid: 1-D boolean array (True = data present).
    Returns a list of (gap_start, gap_end) inclusive index pairs for NaN runs that have
    observed data on BOTH sides. Runs touching either end of the profile are skipped.
    """
    valid = np.asarray(valid, dtype=bool)
    n = len(valid)
    d = np.diff(np.concatenate([[0], (~valid).astype(np.int8), [0]]))
    starts = np.where(d == 1)[0]
    ends = np.where(d == -1)[0] - 1
    return [(int(s), int(e)) for s, e in zip(starts, ends) if s > 0 and e < n - 1]


def transect_slices(df):
    """(start_row, stop_row) of each transect block in a Transect/CrossShore-indexed frame.
    Every window and every gap is kept inside one transect, never across two."""
    if not isinstance(df.index, pd.MultiIndex):
        return [(0, len(df))]
    codes = pd.factorize(df.index.get_level_values(0))[0]
    cuts = np.flatnonzero(np.diff(codes)) + 1
    edges = np.r_[0, cuts, len(codes)]
    return [(int(a), int(b)) for a, b in zip(edges[:-1], edges[1:])]


def bounded_gap_lengths(mask_df):
    m = np.asarray(mask_df, dtype=float) > 0.5
    lengths = []
    for a, b in transect_slices(mask_df):
        for t in range(m.shape[1]):
            lengths.extend(e - s + 1 for s, e in bounded_gaps(m[a:b, t]))
    return np.asarray(lengths, dtype=int)


def next_window_size(current_ws, remaining_mode, n_pts, step=15):
    """Grow the window by at least `step`, and far enough that it can hold the most common
    remaining bounded gap plus context on both sides. Capped at the profile length."""
    ws = current_ws + step
    if remaining_mode is not None:
        while max_gap_for(ws) < remaining_mode and ws < n_pts:
            ws += 1
    return int(min(ws, n_pts))


# ==========================================
# 3. MODEL & TRAINING FUNCTIONS
# ==========================================

def define_L2R_functions():

    class Denoise(Model):
        def __init__(self, window_size, **kwargs):
            super(Denoise, self).__init__(**kwargs)
            self.window_size = window_size

            self.enc_input = layers.InputLayer(shape=(window_size, 2))
            self.enc_conv1 = layers.Conv1D(32, 3, activation='relu', padding='same', strides=2)
            self.enc_conv2 = layers.Conv1D(16, 3, activation='relu', padding='same', strides=2)
            self.enc_conv3 = layers.Conv1D(8, 3, activation='relu', padding='same', strides=2)

            self.dec_tr1 = layers.Conv1DTranspose(8, 3, strides=2, activation='relu', padding='same')
            self.dec_tr2 = layers.Conv1DTranspose(16, 3, strides=2, activation='relu', padding='same')
            self.dec_tr3 = layers.Conv1DTranspose(32, 3, strides=2, activation='relu', padding='same')
            self.dec_flat = layers.Flatten()
            self.dec_dense = layers.Dense(window_size, activation='linear')
            self.dec_reshape = layers.Reshape((window_size, 1))
            # Keras 3 overwrites a "loss" key returned from a custom train_step with its own
            # (empty) compiled-loss tracker and logs 0, so the masked MSE gets its own metric.
            self.mse_tracker = keras.metrics.Mean(name="masked_mse")
            self.build((None, window_size, 2))

        @property
        def metrics(self):
            return [self.mse_tracker]

        def call(self, x):
            data = x[..., 0:1]   # elevation channel (0 at masked points)
            vis = x[..., 1:2]    # 1 = visible/observed, 0 = gap or MAE mask
            h = self.enc_conv1(x)
            h = self.enc_conv2(h)
            encoded = self.enc_conv3(h)
            h = self.dec_tr1(encoded)
            h = self.dec_tr2(h)
            h = self.dec_tr3(h)
            h = self.dec_flat(h)
            h = self.dec_dense(h)
            decoded = self.dec_reshape(h)
            # Observed points are passed straight through; the network's output is used
            # ONLY at gaps / masked points, so the model can never alter measured data.
            return vis * data + (1.0 - vis) * decoded

        def get_config(self):
            config = super(Denoise, self).get_config()
            config.update({"window_size": self.window_size})
            return config

        @classmethod
        def from_config(cls, config):
            return cls(**config)

        # data = (x_input, y_normalized, loss_weight, start, timestep)
        # loss_weight = 1 only at hidden points that the loss should score
        def train_step(self, data):
            x_input, y, w, start_idx, t_step = data

            with tf.GradientTape() as tape:
                y_pred = self(x_input, training=True)
                loss = tf.reduce_sum(tf.square(y_pred - y) * w) / (tf.reduce_sum(w) + 1e-6)

            trainable_vars = self.trainable_variables
            gradients = tape.gradient(loss, trainable_vars)
            self.optimizer.apply_gradients(zip(gradients, trainable_vars))

            self.mse_tracker.update_state(loss)
            return {"masked_mse": self.mse_tracker.result()}

        def test_step(self, data):
            x_input, y, w, start_idx, t_step = data
            y_pred = self(x_input, training=False)
            loss = tf.reduce_sum(tf.square(y_pred - y) * w) / (tf.reduce_sum(w) + 1e-6)
            self.mse_tracker.update_state(loss)
            return {"masked_mse": self.mse_tracker.result()}

    class WindowReconCallback(keras.callbacks.Callback):
        """
        Saves a reconstruction snapshot of a fixed validation window
        during training at epoch 1, every `plot_freq` epochs, and the final epoch.
        """
        def __init__(self, sample_batch, window_size, stage_dir, plot_fn, plot_freq=5, total_epochs=30, stage_label=""):
            super().__init__()
            self.x_input, self.y_true, _, _, _ = sample_batch
            self.window_size = window_size
            self.stage_dir = stage_dir
            self.plot_fn = plot_fn
            self.plot_freq = plot_freq
            self.total_epochs = total_epochs
            self.stage_label = stage_label

        def on_epoch_end(self, epoch, logs=None):
            current_epoch = epoch + 1
            if current_epoch == 1 or current_epoch % self.plot_freq == 0 or current_epoch == self.total_epochs:
                y_pred = self.model(self.x_input, training=False).numpy()
                x_np = self.x_input.numpy()
                self.plot_fn(
                    x_input=x_np,
                    y_true=self.y_true.numpy(),
                    mask=x_np[..., 1],          # visible-point channel
                    y_pred=y_pred,
                    window_size=self.window_size,
                    epoch=current_epoch,
                    stage_dir=self.stage_dir,
                    stage_label=self.stage_label,
                    sample_idx=0
                )

    def make_masking_fn(window_size, score_filled_points=False):
        """
        Builds the tf.data map function for one window size.

        Synthetic gaps are always bounded: the first and last `ctx` points of every window
        stay visible, matching how gaps are chosen at reconstruction time.

        The window is normalized with the mean/std of its VISIBLE points only, so the model
        predicts shape relative to the local level, and a "do nothing" output means
        "local mean" instead of a global zero.

        score_filled_points=False: points filled in earlier iterations are used as input
        context but are not scored by the loss (only originally observed points are).
        """
        ctx = context_for(window_size)
        max_gap = max_gap_for(window_size)
        if max_gap < 1:
            raise ValueError(f"window_size={window_size} too small for context={ctx}")

        def masking_fn(x, orig_valid, start, t_step):
            x = tf.reshape(tf.cast(x, tf.float32), [window_size, 1])
            ov = tf.reshape(tf.cast(orig_valid, tf.float32), [window_size, 1])
            idx = tf.range(window_size)

            def contiguous():
                g = tf.random.uniform([], 1, max_gap + 1, dtype=tf.int32)
                s = tf.random.uniform([], ctx, window_size - ctx - g + 1, dtype=tf.int32)
                return tf.logical_and(idx >= s, idx < s + g)

            def scattered():
                ratio = tf.random.uniform([], 0.1, 0.6)
                inner = tf.logical_and(idx >= ctx, idx < window_size - ctx)
                return tf.logical_and(tf.random.uniform([window_size]) < ratio, inner)

            hidden = tf.cond(tf.random.uniform([]) < 0.7, contiguous, scattered)
            hidden = tf.reshape(tf.cast(hidden, tf.float32), [window_size, 1])
            vis = 1.0 - hidden

            if WINDOW_NORM:
                n_vis = tf.reduce_sum(vis) + 1e-6
                mu = tf.reduce_sum(x * vis) / n_vis
                sd = tf.sqrt(tf.reduce_sum(tf.square(x - mu) * vis) / n_vis)
                sd = tf.maximum(sd, SD_FLOOR)
                xn = (x - mu) / sd
            else:
                xn = x

            w = hidden if score_filled_points else hidden * ov
            x_input = tf.concat([xn * vis, vis], axis=-1)
            return x_input, xn, w, start, t_step

        return masking_fn

    def prep_training(
        train_source_df, train_orig_valid_df, split_windows_idx,
        val_source_df, val_orig_valid_df, val_windows_idx,
        window_size, batch_size=16, score_filled_points=False
    ):
        """
        Windows come from the CURRENT (reconstructed) data, so the model sees earlier fills.
        The matching original-observation mask travels with each window for the loss weight.
        """
        def grab_windows(source_df, valid_df, win_dict):
            X, OV, starts, tsteps = [], [], [], []
            for t, spans in win_dict.items():
                transect = source_df[t].values
                ov = valid_df[t].values
                for (start, stop) in spans:
                    X.append(transect[start:stop])
                    OV.append(ov[start:stop])
                    starts.append(start)
                    tsteps.append(t)
            return (np.array(X, dtype="float32").reshape(-1, window_size),
                    np.array(OV, dtype="float32").reshape(-1, window_size),
                    np.array(starts), np.array(tsteps))

        Xtr, OVtr, s_tr, t_tr = grab_windows(train_source_df, train_orig_valid_df, split_windows_idx)
        Xva, OVva, s_va, t_va = grab_windows(val_source_df, val_orig_valid_df, val_windows_idx)
        print(f"Window count --- Train: {len(Xtr)}, Val: {len(Xva)}")

        mask_fn = make_masking_fn(window_size, score_filled_points=score_filled_points)

        def build_ds(X, OV, s, t, shuffle=False):
            ds = tf.data.Dataset.from_tensor_slices((X, OV, s, t))
            if shuffle and len(X) > 0:
                ds = ds.shuffle(buffer_size=len(X), reshuffle_each_iteration=True)
            return (
                ds.map(mask_fn, num_parallel_calls=tf.data.AUTOTUNE)
                .batch(batch_size, drop_remainder=False)
                .prefetch(tf.data.AUTOTUNE)
            )

        return (build_ds(Xtr, OVtr, s_tr, t_tr, shuffle=True),
                build_ds(Xva, OVva, s_va, t_va, shuffle=False),
                len(Xtr), len(Xva))

    def window_split(start, stop, size, overlap):
        return [(i, i + size) for i in range(start, stop - size + 1, int(overlap))]

    def run_MAE(
        window_size,
        train_ds,
        val_ds,
        epochs=20,
        model=None,
        stage_dir=None,
        plot_window_fn=None,
        plot_freq=5,
        stage_label=""
    ):
        if model is None:
            model = Denoise(window_size=window_size)
        else:
            print("training on pre-existing model")
        model.compile(optimizer='adam')

        callbacks = []
        if stage_dir is not None and plot_window_fn is not None:
            sample_batch = next(iter(val_ds), None)
            if sample_batch is not None:
                callbacks.append(
                    WindowReconCallback(
                        sample_batch=sample_batch,
                        window_size=window_size,
                        stage_dir=os.path.join(stage_dir, "training_window_snapshots"),
                        plot_fn=plot_window_fn,
                        plot_freq=plot_freq,
                        total_epochs=epochs,
                        stage_label=stage_label
                    )
                )

        # verbose=2 prints one clean line per epoch for LSF/SLURM logs
        history = model.fit(
            train_ds,
            validation_data=val_ds,
            epochs=epochs,
            callbacks=callbacks,
            verbose=2
        )
        return model, history

    def _blend_edges(fill, left_anchor, right_anchor, zone=4):
        """Linear ramp from the observed anchor into the prediction at both gap edges."""
        g = len(fill)
        if g <= 6:
            return fill
        f = fill.copy()
        z = min(zone, g // 2)
        for b in range(z):
            a = (b + 1) / (z + 1)
            f[b] = (1 - a) * left_anchor + a * fill[b]
            f[g - 1 - b] = (1 - a) * right_anchor + a * fill[g - 1 - b]
        return f

    def reconstruct_ds_with_MAE(model, current_df, active_mask_df, window_size, stride=5, blend=True):
        """
        Fills only gaps that are bounded by data on both sides AND fit inside a window with
        `context_for(window_size)` observed points on each side. Every window placement that
        contains the whole gap plus that context (stepped by `stride`) is predicted, and the
        predictions are averaged. Unfillable gaps stay NaN for a later, larger window.
        """
        window_size = int(window_size)
        ctx = context_for(window_size)
        max_gap = max_gap_for(window_size)

        vals = current_df.to_numpy(dtype=float)
        mask = np.asarray(active_mask_df, dtype=float) > 0.5
        n_t = vals.shape[1]
        out = np.where(mask, vals, np.nan)
        slices = transect_slices(current_df)

        sums = {}
        batch, meta = [], []

        def flush():
            if not batch:
                return
            preds = model(np.asarray(batch, dtype=np.float32), training=False).numpy()
            preds = preds.reshape(len(batch), window_size)
            for (t, s, gs, ge, mu, sd), p in zip(meta, preds):
                seg = p[gs - s: ge - s + 1] * sd + mu
                key = (t, gs, ge)
                if key in sums:
                    sums[key][0] += seg
                    sums[key][1] += 1
                else:
                    sums[key] = [seg.astype(float), 1]
            batch.clear()
            meta.clear()

        for a, b in slices:
            n_pts = b - a
            if window_size > n_pts:
                continue
            for t in range(n_t):
                v = mask[a:b, t]
                x = np.where(v, vals[a:b, t], 0.0)
                for gs, ge in bounded_gaps(v):
                    if ge - gs + 1 > max_gap:
                        continue
                    lo = max(0, ge + ctx + 1 - window_size)
                    hi = min(gs - ctx, n_pts - window_size)
                    if hi < lo:
                        continue  # too close to the profile end to fit context on both sides
                    starts = sorted(set(range(lo, hi + 1, stride)) | {hi})
                    for s in starts:
                        wv = v[s:s + window_size]
                        if wv[:gs - s].sum() < ctx or wv[ge - s + 1:].sum() < ctx:
                            continue
                        wx = x[s:s + window_size]
                        wvf = wv.astype(np.float32)
                        if WINDOW_NORM:
                            n = wvf.sum()
                            mu = float((wx * wvf).sum() / n)
                            sd = max(float(np.sqrt((((wx - mu) ** 2) * wvf).sum() / n)), SD_FLOOR)
                        else:
                            mu, sd = 0.0, 1.0
                        batch.append(np.stack([((wx - mu) / sd) * wvf, wvf], axis=-1))
                        # row positions stored in whole-column coordinates
                        meta.append((t, a + s, a + gs, a + ge, mu, sd))
                        if len(batch) >= RECON_BATCH:
                            flush()
        flush()

        for (t, gs, ge), (ssum, c) in sums.items():
            fill = ssum / c
            if blend:
                fill = _blend_edges(fill, vals[gs - 1, t], vals[ge + 1, t])
            out[gs:ge + 1, t] = fill

        return pd.DataFrame(out, index=current_df.index, columns=current_df.columns)

    def find_windows_of_data(df, window_size, overlap_stride):
        """Windows that are completely non-NaN in df (df may include earlier fills)."""
        slices = transect_slices(df)
        split_windows_idx = {}
        for timestep, column in df.items():
            col_vals = column.values
            new_windows = []
            for a, b in slices:
                clumps = np.ma.clump_unmasked(np.ma.masked_invalid(col_vals[a:b]))
                for sl in clumps:
                    if sl.stop - sl.start >= window_size:
                        new_windows.extend(window_split(a + sl.start, a + sl.stop, window_size,
                                                        max(1, overlap_stride)))
            split_windows_idx[timestep] = new_windows
        return split_windows_idx

    return {
        "Denoise": Denoise,
        "prep_training": prep_training,
        "run_MAE": run_MAE,
        "reconstruct_ds_with_MAE": reconstruct_ds_with_MAE,
        "find_windows_of_data": find_windows_of_data,
        "window_split": window_split
    }


# ==========================================
# 4. PLOTTING FUNCTIONS
# ==========================================

def define_plotting_functions():

    def plot_training_window_recon(
        x_input,
        y_true,
        mask,
        y_pred,
        window_size,
        epoch,
        stage_dir,
        stage_label="",
        sample_idx=0
    ):
        os.makedirs(stage_dir, exist_ok=True)

        truth = y_true[sample_idx].flatten()
        pred = y_pred[sample_idx].flatten()
        m = mask[sample_idx].flatten()
        observed = np.where(m == 1.0, truth, np.nan)
        x_idx = np.arange(window_size)

        plt.figure(figsize=(10, 4))

        is_gap = (m == 0.0)
        if np.any(is_gap):
            diff = np.diff(is_gap.astype(int))
            gap_starts = np.where(diff == 1)[0] + 1
            gap_ends = np.where(diff == -1)[0] + 1
            if is_gap[0]:
                gap_starts = np.insert(gap_starts, 0, 0)
            if is_gap[-1]:
                gap_ends = np.append(gap_ends, window_size)

            for idx_g, (gs, ge) in enumerate(zip(gap_starts, gap_ends)):
                plt.axvspan(
                    gs - 0.5, ge - 0.5,
                    color='gray', alpha=0.25,
                    label='Masked Gap' if idx_g == 0 else ""
                )

        pred_masked = np.where(m == 0.0, pred, np.nan)
        plt.plot(x_idx, truth, color='black', linestyle='--', linewidth=1.8, label='Ground Truth')
        plt.plot(x_idx, pred_masked, color='deeppink', linewidth=2.2, marker='o', markersize=3,
                 label='MAE Prediction (masked points only)')
        plt.scatter(x_idx, observed, color='#1f77b4', s=30, zorder=4, label='Unmasked Input')

        prefix = f"{stage_label} | " if stage_label else ""
        plt.title(f"{prefix}Window Recon (Size: {window_size}) | Epoch: {epoch}", fontsize=12, fontweight='bold')
        plt.xlabel("Window Index")
        plt.ylabel("Window-Normalized Elevation" if WINDOW_NORM else "Normalized Elevation (z)")
        plt.grid(True, linestyle=':', alpha=0.6)
        plt.legend(loc='best')

        tag = f"{stage_label}_" if stage_label else ""
        filename = f"val_recon_{tag}w{window_size}_epoch_{epoch:03d}.png"
        plt.savefig(os.path.join(stage_dir, filename), dpi=200, bbox_inches='tight')
        plt.close()

    def reeval_and_hist(active_mask_df, min_length, plot_histogram=True, stage_label="", savepath=""):
        """Histogram of remaining BOUNDED gaps that the current window could not fill.
        Returns the mode length, or None if none remain."""
        lengths = bounded_gap_lengths(active_mask_df)
        filtered_lengths = [int(l) for l in lengths if l >= min_length]
        print(f"remaining bounded gaps: {len(lengths)} total, {len(filtered_lengths)} >= {min_length}")
        if not filtered_lengths:
            print(f"No bounded gaps >= {min_length} found for {stage_label}.")
            return None

        mode_size = Counter(filtered_lengths).most_common(1)[0][0]
        print(f"mode: {mode_size}")
        print(f"max length: {max(filtered_lengths)}")
        print(f"min length: {min(filtered_lengths)}")

        if plot_histogram:
            os.makedirs(savepath, exist_ok=True)
            plt.figure(figsize=(9, 4))
            plt.hist(
                filtered_lengths,
                bins=np.arange(min(filtered_lengths) - 0.5, max(filtered_lengths) + 1.5, 1),
                color='pink',
                edgecolor='deeppink',
                alpha=0.7
            )
            plt.axvline(mode_size, color='black', linestyle='--', linewidth=2, label=f'Mode:{mode_size}')
            plt.title(f'Distribution of Remaining Bounded Gaps ({stage_label})')
            plt.xlabel('Gap Length')
            plt.ylabel('Frequency')
            plt.legend()
            plt.grid(axis='y', linestyle=':', alpha=0.6)
            plt.savefig(os.path.join(savepath, f"histogram_{stage_label}.png"), bbox_inches='tight')
            plt.close()

        return mode_size

    def save_stage_video_animation(
        orig_df,
        recon_df,
        window_size,
        stage_dir="stage_outputs",
        interval=500,
        include_dune=True,
        filename_prefix="profile_animation"
    ):
        """
        recon_df: lower beach only (rows >= LOWER_BEACH_START).
        orig_df : either the full profile or the lower beach only.
        """
        os.makedirs(stage_dir, exist_ok=True)

        DUNE_OFFSET = LOWER_BEACH_START
        orig_data = orig_df.values
        recon_data = recon_df.values
        n_lower = recon_data.shape[0]
        TOTAL_POINTS = DUNE_OFFSET + n_lower
        orig_is_full = orig_data.shape[0] == TOTAL_POINTS

        n_timesteps = orig_data.shape[1]
        x_coords = np.arange(TOTAL_POINTS)

        fig, ax = plt.subplots(figsize=(12, 5))

        plot_orig = orig_data if (orig_is_full and include_dune) else (
            orig_data[DUNE_OFFSET:] if orig_is_full else orig_data)
        all_valid = np.concatenate([
            plot_orig[~np.isnan(plot_orig)],
            recon_data[~np.isnan(recon_data)]
        ])
        y_min, y_max = (np.min(all_valid), np.max(all_valid)) if len(all_valid) > 0 else (-1.0, 1.0)

        ax.set_xlim(0 if include_dune else DUNE_OFFSET, TOTAL_POINTS)
        ax.set_ylim(y_min - 0.1, y_max + 0.1)
        ax.set_xlabel("Full Cross-shore Index")
        ax.set_ylabel("Elevation (m)" if include_dune else "Normalized Elevation (z)")

        label_recon = f'MAE-{window_size} Gap Fill'
        label_orig = 'Original Survey' + (' (with Dune)' if include_dune else ' (Lower Beach)')

        line_recon, = ax.plot([], [], color='deeppink', linewidth=2, label=label_recon)
        line_orig, = ax.plot([], [], color='blue', alpha=0.8, label=label_orig)
        ax.axvline(x=DUNE_OFFSET, color='black', linestyle=':', alpha=0.5)

        gap_spans = []
        gap_patch = plt.Rectangle((0, 0), 1, 1, fc="gray", alpha=0.3, label='Gaps')
        ax.legend(handles=[line_orig, line_recon, gap_patch], loc='lower left')

        def update(frame):
            nonlocal gap_spans
            for span in gap_spans:
                span.remove()
            gap_spans.clear()

            y_orig_full = np.full(TOTAL_POINTS, np.nan)
            y_recon_full = np.full(TOTAL_POINTS, np.nan)

            if orig_is_full:
                y_orig_full[:] = orig_data[:, frame]
                if not include_dune:
                    y_orig_full[:DUNE_OFFSET] = np.nan
            else:
                y_orig_full[DUNE_OFFSET:] = orig_data[:, frame]

            y_recon_full[DUNE_OFFSET:] = recon_data[:, frame]
            if include_dune:
                y_recon_full[:DUNE_OFFSET] = y_orig_full[:DUNE_OFFSET]

            is_gap = np.isnan(y_orig_full)
            is_gap[:DUNE_OFFSET] = False
            if np.any(is_gap):
                diff = np.diff(is_gap.astype(int))
                gap_starts = np.where(diff == 1)[0] + 1
                gap_ends = np.where(diff == -1)[0] + 1
                if is_gap[0]:
                    gap_starts = np.insert(gap_starts, 0, 0)
                if is_gap[-1]:
                    gap_ends = np.append(gap_ends, TOTAL_POINTS - 1)
                for start, end in zip(gap_starts, gap_ends):
                    gap_spans.append(ax.axvspan(start, end, color='gray', alpha=0.25, zorder=0))

            y_fill_only = np.where(np.isnan(y_orig_full) & ~np.isnan(y_recon_full), y_recon_full, np.nan)
            line_recon.set_data(x_coords, y_fill_only)
            line_orig.set_data(x_coords, y_orig_full)
            mode_title = "Full Profile" if include_dune else "Lower Beach"
            ax.set_title(f"Reconstruction [{mode_title}] | Stage: MAE-{window_size} | Timestep: {frame}")
            return [line_orig, line_recon] + gap_spans

        anim = FuncAnimation(fig, update, frames=n_timesteps, interval=interval, blit=True)
        anim.save(os.path.join(stage_dir, f"{filename_prefix}_MAE{window_size}.gif"), writer="pillow")
        plt.close()

    def save_stage_loss_plot(history, window_size, stage_dir='stage_results', stage_label=""):
        os.makedirs(stage_dir, exist_ok=True)
        history_dict = history.history if hasattr(history, 'history') else history

        loss = history_dict.get('masked_mse', history_dict.get('loss', []))
        val_loss = history_dict.get('val_masked_mse', history_dict.get('val_loss', []))
        epochs = range(1, len(loss) + 1)

        if len(loss) == 0:
            print(f"Warning: No 'loss' data found in history for window size {window_size}.")
            return

        plt.figure(figsize=(8, 5))
        plt.plot(epochs, loss, color='#1f77b4', linestyle='-', linewidth=2, label='Training Loss')
        if val_loss:
            plt.plot(epochs, val_loss, color='#d62728', linestyle='--', linewidth=2, label='Validation Loss')

        title_prefix = f"{stage_label} — " if stage_label else ""
        plt.title(f'{title_prefix}Training Loss (Window Size: {window_size})', fontsize=14, fontweight='bold', pad=15)
        plt.xlabel('Epochs', fontsize=12)
        plt.ylabel('Masked MSE (normalized units)', fontsize=12)
        plt.grid(True, linestyle='--', alpha=0.5)
        plt.legend(fontsize=11, loc='upper right')

        tag = f"{stage_label}_" if stage_label else ""
        filepath = os.path.join(stage_dir, f"loss_{tag}window_{window_size}.png")
        plt.savefig(filepath, dpi=300, bbox_inches='tight')
        plt.close()
        print(f"-> Successfully saved loss plot to: {filepath}")

    def plot_hovmoller_comparison(
        orig_transect_df,
        recon_transect_df,
        fill_stage_transect_df,
        transect_id,
        savepath,
        tag="",
        max_iterations=10
    ):
        """3-panel Hovmoller: original, reconstructed, and which iteration filled each cell."""
        os.makedirs(savepath, exist_ok=True)

        orig_vals = orig_transect_df.values
        recon_vals = recon_transect_df.values
        stage_vals = fill_stage_transect_df.values

        cross_shore = orig_transect_df.index.values
        n_tsteps = orig_vals.shape[1]

        valid_elev = np.concatenate([
            orig_vals[~np.isnan(orig_vals)],
            recon_vals[~np.isnan(recon_vals)]
        ])
        vmin, vmax = (np.percentile(valid_elev, 2), np.percentile(valid_elev, 98)) if len(valid_elev) > 0 else (-1.0, 1.0)

        fig, axes = plt.subplots(3, 1, figsize=(13, 11), sharex=True, sharey=True)
        cmap_elev = plt.cm.viridis.copy()
        cmap_elev.set_bad(color='#e0e0e0')
        extent = [0, n_tsteps, cross_shore[-1], cross_shore[0]]

        im0 = axes[0].imshow(orig_vals, aspect='auto', origin='upper', extent=extent,
                             cmap=cmap_elev, vmin=vmin, vmax=vmax)
        axes[0].set_title(f"Transect {transect_id} ({tag}) — Original Survey (Gray = Missing Data)", fontweight='bold')
        axes[0].set_ylabel("Cross-Shore Index")
        fig.colorbar(im0, ax=axes[0], pad=0.01, label="Normalized Elevation (z)")

        im1 = axes[1].imshow(recon_vals, aspect='auto', origin='upper', extent=extent,
                             cmap=cmap_elev, vmin=vmin, vmax=vmax)
        axes[1].set_title(f"Transect {transect_id} ({tag}) — Final Reconstructed Profile", fontweight='bold')
        axes[1].set_ylabel("Cross-Shore Index")
        fig.colorbar(im1, ax=axes[1], pad=0.01, label="Normalized Elevation (z)")

        cmap_iter = plt.cm.plasma.copy()
        cmap_iter.set_under(color='#d9d9d9')
        cmap_iter.set_bad(color='#2b2b2b')
        im2 = axes[2].imshow(stage_vals, aspect='auto', origin='upper', extent=extent,
                             cmap=cmap_iter, vmin=0.5, vmax=max_iterations + 0.5)
        axes[2].set_title(f"Transect {transect_id} ({tag}) — Gap-Fill Stage Map (Light Gray = Original, Dark = Unfilled)",
                          fontweight='bold')
        axes[2].set_ylabel("Cross-Shore Index")
        axes[2].set_xlabel("Timestep Index")
        cbar2 = fig.colorbar(im2, ax=axes[2], pad=0.01, ticks=range(1, max_iterations + 1))
        cbar2.set_label("Iteration Filled")

        plt.tight_layout()
        safe_id = str(transect_id).replace("/", "_")
        out_file = os.path.join(savepath, f"hovmoller_{tag}_transect_{safe_id}.png")
        plt.savefig(out_file, dpi=250, bbox_inches='tight')
        plt.close()
        print(f"-> Saved Hovmoller heatmap to: {out_file}")

    def plot_cross_shore_error_and_variance(
        orig_df,
        recon_df,
        modelsavepath,
        reconstruct_fn,
        Denoise_cls,
        savepath,
        iterations=10,
        tag="test_10pct",
        block_len=15,
        unit_scale=1.0
    ):
        """
        3-panel cross-shore diagnostic:
          1. Coverage (%) original vs reconstructed
          2. Temporal std dev original vs reconstructed
          3. RMSE from hiding a bounded `block_len`-point block of real data in each survey
             and refilling it with the saved model chain.
        """
        os.makedirs(savepath, exist_ok=True)

        cross_shore_idx = orig_df.groupby(level="CrossShore").mean().index.values
        orig_cov = orig_df.notna().groupby(level="CrossShore").mean().mean(axis=1).values * 100.0
        recon_cov = recon_df.notna().groupby(level="CrossShore").mean().mean(axis=1).values * 100.0
        # unit_scale converts normalized units back to metres (pass the global std)
        orig_std = orig_df.std(axis=1).groupby(level="CrossShore").mean().values * unit_scale
        recon_std = recon_df.std(axis=1).groupby(level="CrossShore").mean().values * unit_scale

        rng = np.random.default_rng(42)
        vals = orig_df.values.copy()
        eval_mask = np.zeros(vals.shape, dtype=bool)
        n_cols = vals.shape[1]
        margin = 5
        for a, b in transect_slices(orig_df):
            for c in range(n_cols):
                ok = ~np.isnan(vals[a:b, c])
                candidates = [
                    s for s in range(margin, (b - a) - block_len - margin)
                    if ok[s - 1] and ok[s:s + block_len].all() and ok[s + block_len]
                ]
                if candidates:
                    s = a + int(rng.choice(candidates))
                    vals[s:s + block_len, c] = np.nan
                    eval_mask[s:s + block_len, c] = True

        current_eval_df = pd.DataFrame(vals, index=orig_df.index, columns=orig_df.columns)
        current_eval_mask = current_eval_df.notna().astype(float)

        for it in range(1, iterations + 1):
            mpath = os.path.join(modelsavepath, f"it{it}_L2R_MAE.keras")
            if not os.path.exists(mpath):
                break
            m = tf.keras.models.load_model(mpath, custom_objects={"Denoise": Denoise_cls}, compile=False)
            current_eval_df = reconstruct_fn(
                model=m, current_df=current_eval_df, active_mask_df=current_eval_mask,
                window_size=m.window_size, stride=5
            )
            current_eval_df.index = orig_df.index
            current_eval_mask = current_eval_df.notna().astype(float)
            del m
            tf.keras.backend.clear_session()
            gc.collect()

        sq_err = (current_eval_df.values - orig_df.values) ** 2
        sq_err[~eval_mask] = np.nan
        sq_err_df = pd.DataFrame(sq_err, index=orig_df.index, columns=orig_df.columns)
        cs_rmse = np.sqrt(sq_err_df.groupby(level="CrossShore").mean().mean(axis=1).values) * unit_scale
        overall = np.sqrt(np.nanmean(sq_err)) * unit_scale
        print(f"Synthetic-gap RMSE ({tag}): {overall:.4f} m "
              f"({np.isfinite(sq_err).sum()} of {eval_mask.sum()} hidden points refilled)")

        fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)
        axes[0].plot(cross_shore_idx, orig_cov, color='#1f77b4', linewidth=2, label='Original Coverage (%)')
        axes[0].plot(cross_shore_idx, recon_cov, color='deeppink', linewidth=2, label='Reconstructed Coverage (%)')
        axes[0].set_ylabel("Valid Data (%)")
        axes[0].set_ylim(0, 105)
        axes[0].set_title(f"Cross-Shore Coverage, Variance & Error Profile ({tag})", fontsize=13, fontweight='bold')
        axes[0].grid(True, linestyle=':', alpha=0.6)
        axes[0].legend(loc='lower left')

        axes[1].plot(cross_shore_idx, orig_std, color='#1f77b4', linewidth=2, label='Original Elevation Std Dev (m)')
        axes[1].plot(cross_shore_idx, recon_std, color='deeppink', linestyle='--', linewidth=2, label='Reconstructed Elevation Std Dev (m)')
        axes[1].set_ylabel("Std Dev (m)")
        axes[1].grid(True, linestyle=':', alpha=0.6)
        axes[1].legend(loc='upper right')

        axes[2].plot(cross_shore_idx, cs_rmse, color='#d62728', linewidth=2,
                     label=f'Cross-Shore RMSE (m), overall {overall:.3f} m')
        axes[2].fill_between(cross_shore_idx, 0, np.nan_to_num(cs_rmse), color='#d62728', alpha=0.15)
        axes[2].set_ylabel("RMSE (m)")
        axes[2].set_xlabel("Cross-Shore Index")
        axes[2].grid(True, linestyle=':', alpha=0.6)
        axes[2].legend(loc='upper right')

        plt.tight_layout()
        out_file = os.path.join(savepath, f"cross_shore_error_variance_{tag}.png")
        plt.savefig(out_file, dpi=250, bbox_inches='tight')
        plt.close()
        print(f"-> Saved cross-shore error & variance profile to: {out_file}")

    return {
        "plot_training_window_recon": plot_training_window_recon,
        "reeval_and_hist": reeval_and_hist,
        "save_stage_video_animation": save_stage_video_animation,
        "save_stage_loss_plot": save_stage_loss_plot,
        "plot_hovmoller_comparison": plot_hovmoller_comparison,
        "plot_cross_shore_error_and_variance": plot_cross_shore_error_and_variance,
    }


# ==========================================
# 5. UNPACK TOOLS, TRAINER & EVALUATORS
# ==========================================

L2R_tools = define_L2R_functions()
Denoise = L2R_tools["Denoise"]
prep_training = L2R_tools["prep_training"]
run_MAE = L2R_tools["run_MAE"]
reconstruct_ds_with_MAE = L2R_tools["reconstruct_ds_with_MAE"]
find_windows_of_data = L2R_tools["find_windows_of_data"]
window_split = L2R_tools["window_split"]

plot_tools = define_plotting_functions()
plot_training_window_recon = plot_tools["plot_training_window_recon"]
reeval_and_hist = plot_tools["reeval_and_hist"]
save_stage_video_animation = plot_tools["save_stage_video_animation"]
save_stage_loss_plot = plot_tools["save_stage_loss_plot"]
plot_hovmoller_comparison = plot_tools["plot_hovmoller_comparison"]
plot_cross_shore_error_and_variance = plot_tools["plot_cross_shore_error_and_variance"]


def plot_dem_density(ds, savepath, dem_id="", train_cols=None, val_cols=None, test_cols=None,
                     included_transects=None):
    """
    Heatmap of how many valid (non-NaN) lower-beach points each transect has in each survey.
      - dem_density_<dem_id>.png        : density only
      - dem_density_split_<dem_id>.png  : same, with the train / validation / test surveys marked
                                          (top strip + shaded columns) and transects outside the
                                          training range greyed out
    ds should contain ALL transects (raw or normalized; only NaN/non-NaN is used).
    """
    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch, Rectangle

    os.makedirs(savepath, exist_ok=True)
    counts = ds.notna().groupby(level="Transect", sort=False).sum()
    transects = [str(t) for t in counts.index]
    cols = list(counts.columns)
    n_tran, n_time = counts.shape
    n_pts = int(ds.groupby(level="Transect", sort=False).size().max())
    fig_h = max(6.0, 0.17 * n_tran + 2.5)
    ytick_fs = max(4, min(8, int(650 / max(n_tran, 1))))
    tick_step = max(1, int(round(n_time / 12 / 5.0)) * 5) if n_time > 12 else 1
    xticks = np.arange(0, n_time, tick_step)
    title_tag = f" at Epoch {dem_id}" if dem_id else ""

    def draw_density(ax, cmap="bwr"):
        im = ax.imshow(counts.values, aspect="auto", cmap=cmap, vmin=0, vmax=n_pts,
                       interpolation="nearest")
        ax.set_yticks(np.arange(n_tran))
        ax.set_yticklabels(transects, fontsize=ytick_fs)
        ax.set_xticks(xticks)
        ax.set_xticklabels([str(cols[i]) for i in xticks], fontsize=8)
        ax.set_xlabel("Timestep")
        ax.set_ylabel("Transect")
        return im

    # 1. density only
    fig, ax = plt.subplots(figsize=(14, fig_h))
    im = draw_density(ax)
    ax.set_title(f"# of Points in Transects over Time{title_tag} (CrossShore >= {LOWER_BEACH_START})",
                 fontweight="bold")
    fig.colorbar(im, ax=ax, pad=0.01, label=f"Valid points (of {n_pts})")
    out1 = os.path.join(savepath, f"dem_density_{dem_id or 'all'}.png")
    plt.savefig(out1, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"-> Saved DEM density plot to: {out1}")

    if train_cols is None:
        return

    # 2. density with the split marked
    split_colors = {"train": "#D9D9D9", "val": "#7B2CBF", "test": "#FF4FB8"}
    code = np.zeros(n_time)
    col_pos = {c: i for i, c in enumerate(cols)}
    for name, cset, val in (("train", train_cols, 1), ("val", val_cols, 2), ("test", test_cols, 3)):
        for c in cset:
            if c in col_pos:
                code[col_pos[c]] = val
    in_train_range = np.array([t in set(map(str, included_transects or counts.index)) for t in transects])

    fig, (ax_s, ax) = plt.subplots(2, 1, figsize=(14, fig_h + 0.6), sharex=True,
                                   gridspec_kw={"height_ratios": [0.6, fig_h]})
    fig.subplots_adjust(hspace=0.03)
    ax_s.imshow(code[None, :], aspect="auto", interpolation="nearest", vmin=-0.5, vmax=3.5,
                cmap=ListedColormap(["#EAEAEA", split_colors["train"], split_colors["val"], split_colors["test"]]))
    ax_s.set_yticks([0])
    ax_s.set_yticklabels(["Split"], fontsize=8)
    ax_s.tick_params(axis="x", bottom=False)
    ax_s.set_title(
        f"# of Points in Transects over Time{title_tag} — Train / Validation / Test Surveys "
        f"(Train {int((code == 1).sum())}, Val {int((code == 2).sum())}, Test {int((code == 3).sum())})",
        fontweight="bold")

    im = draw_density(ax, cmap="bwr")   # red = dense, blue = sparse

    # contiguous blocks of transects that are in the training range
    runs, r = [], 0
    while r < n_tran:
        if in_train_range[r]:
            r0 = r
            while r < n_tran and in_train_range[r]:
                r += 1
            runs.append((r0, r))
        else:
            r += 1

    # shade validation and test columns over the training-range transects
    for i in range(n_time):
        if code[i] in (2, 3):
            color = split_colors["val"] if code[i] == 2 else split_colors["test"]
            for r0, r1 in runs:
                ax.add_patch(Rectangle((i - 0.5, r0 - 0.5), 1, r1 - r0, facecolor=color, alpha=0.85,
                                       edgecolor="black", linewidth=0.4, zorder=3))
    # outline the training-range block
    for r0, r1 in runs:
        ax.add_patch(Rectangle((-0.5, r0 - 0.5), n_time, r1 - r0, facecolor="none",
                               edgecolor="black", linewidth=2.0, zorder=4))
    # transects outside the training range are left as-is (outside the gold outline)

    handles = [
        Patch(facecolor=split_colors["train"], edgecolor="#999999", label="Train surveys (strip; unshaded below)"),
        Patch(facecolor=split_colors["val"], alpha=0.85, edgecolor="black", linewidth=0.4, label="Validation surveys"),
        Patch(facecolor=split_colors["test"], alpha=0.85, edgecolor="black", linewidth=0.4, label="Test surveys"),
        Patch(facecolor="none", edgecolor="black", linewidth=2.0,
              label="Transects in training range (outside = not used)"),
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.06), ncol=3, fontsize=9,
              frameon=False)
    fig.colorbar(im, ax=[ax_s, ax], pad=0.01, label=f"Valid points (of {n_pts})")
    out2 = os.path.join(savepath, f"dem_density_split_{dem_id or 'all'}.png")
    plt.savefig(out2, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"-> Saved DEM density + split plot to: {out2}")


def plot_data_split_on_transects(selected_ds, train_cols, val_cols, test_cols, savepath):
    """Plots the Train / Validation / Test split across transects and timesteps,
    plus cross-shore valid-data coverage (%) for each split."""
    os.makedirs(savepath, exist_ok=True)
    transects = list(selected_ds.index.get_level_values("Transect").unique())
    timesteps = list(selected_ds.columns)
    n_tran = len(transects)
    n_time = len(timesteps)

    train_set, val_set, test_set = set(train_cols), set(val_cols), set(test_cols)

    grid = np.zeros((n_tran, n_time), dtype=float)
    for r_idx, tid in enumerate(transects):
        has_data = (~np.isnan(selected_ds.xs(tid).values)).any(axis=0)
        for c_idx, col in enumerate(timesteps):
            if not has_data[c_idx]:
                grid[r_idx, c_idx] = 0.0
            elif col in train_set:
                grid[r_idx, c_idx] = 1.0
            elif col in val_set:
                grid[r_idx, c_idx] = 2.0
            elif col in test_set:
                grid[r_idx, c_idx] = 3.0

    from matplotlib.colors import ListedColormap
    from matplotlib.patches import Patch

    cmap = ListedColormap(["#EAEAEA", "#BDBDBD", "#7B2CBF", "#FF4FB8"])
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(15, 8.5), gridspec_kw={"height_ratios": [2.2, 1.0]})

    ax1.imshow(grid, aspect="auto", cmap=cmap, vmin=-0.5, vmax=3.5, interpolation="nearest")
    ax1.set_yticks(np.arange(n_tran))
    ax1.set_yticklabels([str(t) for t in transects], fontsize=8)
    ax1.set_ylabel("Transect ID", fontsize=11)
    ax1.set_xlabel("Survey Timestep Index", fontsize=11)
    ax1.set_title(
        f"Temporal Data Split Across Transects — Train: {len(train_cols)} ({len(train_cols)/n_time:.1%}) | "
        f"Val: {len(val_cols)} ({len(val_cols)/n_time:.1%}) | Test: {len(test_cols)} ({len(test_cols)/n_time:.1%})",
        fontsize=12, fontweight="bold"
    )
    ax1.legend(handles=[
        Patch(facecolor="#BDBDBD", label=f"Train ({len(train_cols)} surveys)"),
        Patch(facecolor="#7B2CBF", label=f"Validation ({len(val_cols)} surveys)"),
        Patch(facecolor="#FF4FB8", label=f"Test ({len(test_cols)} surveys)"),
        Patch(facecolor="#EAEAEA", edgecolor="#BBBBBB", label="No Survey Data (All NaN)"),
    ], loc="upper right", frameon=True, fontsize=9)

    cross_shore_idx = selected_ds.index.get_level_values("CrossShore").unique().values
    for label, cols, color in [
        ("Train", train_cols, "#BDBDBD"),
        ("Validation", val_cols, "#7B2CBF"),
        ("Test", test_cols, "#FF4FB8"),
    ]:
        sub = selected_ds[cols].values
        cov = (~np.isnan(sub)).reshape(n_tran, len(cross_shore_idx), len(cols)).mean(axis=(0, 2)) * 100.0
        ax2.plot(cross_shore_idx, cov, label=label, color=color, linewidth=1.8)

    ax2.set_xlabel("Cross-Shore Index", fontsize=11)
    ax2.set_ylabel("Valid Data Coverage (%)", fontsize=11)
    ax2.set_title("Cross-Shore Survey Coverage by Split", fontsize=11, fontweight="bold")
    ax2.set_ylim(0, 105)
    ax2.grid(True, linestyle=":", alpha=0.6)
    ax2.legend(loc="lower left", fontsize=9)

    plt.tight_layout()
    out_path = os.path.join(savepath, "data_split_80_10_10_transects.png")
    plt.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved data-split plot to: {out_path}")


def select_transects(ds, num_training, exclude_tran):
    """Spatial selection by transect number range, then optional exclusions."""
    if isinstance(num_training, (list, tuple)) and len(num_training) == 2:
        start_col, end_col = float(num_training[0]), float(num_training[1])

        def extract_transect_num(name):
            match = re.search(r'(-?\d+\.?\d*)', str(name))
            return float(match.group(1)) if match else np.nan

        row_nums = np.array([extract_transect_num(t) for t in ds.index.get_level_values(0)])
        selected_ds = ds[(row_nums >= start_col) & (row_nums <= end_col)].copy()
    else:
        selected_ds = ds.copy()

    if selected_ds.empty or selected_ds.shape[1] == 0:
        raise ValueError(f"No valid transects in range {num_training}")

    if exclude_tran:
        exclude_list = exclude_tran if isinstance(exclude_tran, list) else [exclude_tran]
        exclude_list = [ex for ex in exclude_list if ex not in (None, "")]
        if exclude_list:
            all_transects = selected_ds.index.get_level_values("Transect").unique()
            to_drop = [t for t in all_transects if any(str(ex) in str(t) for ex in exclude_list)]
            if to_drop:
                print(f"Excluding transects: {to_drop}")
                selected_ds = selected_ds.drop(index=to_drop, level="Transect")
    return selected_ds


def make_split(columns, train_frac=0.80, val_frac=0.10, random_seed=42):
    """Random timestep split. Saved to JSON by train_MAE so evaluation reuses the exact split."""
    all_timesteps = list(columns)
    train_cols, temp_cols = train_test_split(
        all_timesteps, train_size=train_frac, random_state=random_seed, shuffle=True
    )
    val_cols, test_cols = train_test_split(
        temp_cols, train_size=val_frac / (1.0 - train_frac), random_state=random_seed, shuffle=True
    )
    order = {c: i for i, c in enumerate(all_timesteps)}
    return (sorted(train_cols, key=order.get),
            sorted(val_cols, key=order.get),
            sorted(test_cols, key=order.get))


def _jsonable(cols):
    return [c.item() if hasattr(c, "item") else c for c in cols]


def load_split(path):
    with open(path) as f:
        s = json.load(f)
    return s["train_cols"], s["val_cols"], s["test_cols"]


# ---------------------------------------------------------------------------
# MATLAB-style per-iteration plot of one transect (added by add_matlab_style_iteration_plots.py)
# ---------------------------------------------------------------------------
SAMPLE_TRANSECT_Y = 7.3      # transect used for the per-iteration videos and MATLAB-style plots
MSTYLE_DXY = 0.2             # m per cross-shore index
MSTYLE_FRAME_DT = 0.5        # s per survey
MSTYLE_BEACH_WINDOW = 600    # frames in 5 min (moving min, then moving mean), as in MATLAB
MSTYLE_X_BEACH = (2.0, 44.0) # brown beach line drawn between these cross-shore positions (m)
MSTYLE_X_WATER = 14.0        # blue water line drawn from here seaward (m)
MSTYLE_XLIM = (0, 100)
MSTYLE_YLIM = (0, 4.5)       # set to None to fit the data
MSTYLE_RC = {
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "Nimbus Roman No9 L",
                   "Liberation Serif", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "stix",
}


def _transect_y(name):
    m = re.search(r"y([-+]?\d+\.?\d*)", str(name))
    return float(m.group(1)) if m else float("nan")


def pick_sample_transect(ids):
    """Transect closest to SAMPLE_TRANSECT_Y (falls back to the first one)."""
    ids = list(ids)
    ys = np.array([_transect_y(t) for t in ids], dtype=float)
    if np.all(np.isnan(ys)):
        return ids[0]
    return ids[int(np.nanargmin(np.abs(ys - SAMPLE_TRANSECT_Y)))]


def plot_iteration_matlab_style(ds_full, recon_m, transect_id, train_cols, iteration, window_size, savepath):
    """
    ds_full : full profiles in metres (all transects, all surveys)
    recon_m : reconstructed lower beach in metres after this iteration (training surveys)
    """
    import logging
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    out_dir = os.path.join(savepath, f"matlab_style_{transect_id}")
    os.makedirs(out_dir, exist_ok=True)

    full = ds_full.xs(transect_id)                       # rows 0..N-1, every survey, m
    n_rows = full.shape[0]
    x = np.arange(n_rows) * MSTYLE_DXY
    # beach surface from the full time series: moving min over time, then moving mean
    w = MSTYLE_BEACH_WINDOW
    zbeach = (full.T.rolling(w, center=True, min_periods=1).min()
                  .rolling(w, center=True, min_periods=1).mean().T)

    rec = recon_m.xs(transect_id)
    rows = rec.index.to_numpy().astype(int)
    order = {c: i for i, c in enumerate(full.columns)}
    cols = sorted([c for c in train_cols if c in rec.columns], key=lambda c: order.get(c, 0))
    if not cols:
        return

    ixon = int(np.argmin(np.abs(x - MSTYLE_X_BEACH[0])))
    ix = int(np.argmin(np.abs(x - MSTYLE_X_BEACH[1])))
    ixtran = int(np.argmin(np.abs(x - MSTYLE_X_WATER)))

    def frame(col):
        obs = full[col].to_numpy(dtype=float)
        rfull = obs.copy()
        rfull[rows] = rec[col].to_numpy(dtype=float)
        filled = np.isnan(obs) & ~np.isnan(rfull)
        edge = filled | np.r_[filled[1:], False] | np.r_[False, filled[:-1]]
        pink = np.where(edge & ~np.isnan(rfull), rfull, np.nan)
        beach = np.full(n_rows, np.nan)
        beach[ixon:ix + 1] = zbeach[col].to_numpy(dtype=float)[ixon:ix + 1]
        water = np.full(n_rows, np.nan)
        water[ixtran:] = obs[ixtran:]
        return beach, water, pink, int(filled.sum())

    def title(col):
        return rf"$yloc$ = {_transect_y(transect_id):g} m, $t$ = {int(order[col]) * MSTYLE_FRAME_DT:g} s"

    with plt.rc_context(MSTYLE_RC):
        fig, ax = plt.subplots(figsize=(10, 3))
        fig.patch.set_facecolor("w")
        lb, = ax.plot([], [], lw=3, color=(148 / 256, 116 / 256, 27 / 256), label="Beach")
        lw_, = ax.plot([], [], lw=3, color="b", label="Water (observed)")
        lp, = ax.plot([], [], lw=3, color="#FF1493", label="MAE fill")
        ax.set_xlim(*MSTYLE_XLIM)
        if MSTYLE_YLIM is not None:
            ax.set_ylim(*MSTYLE_YLIM)
        ax.set_xlabel("Cross-Shore (m)", fontsize=18)
        ax.set_ylabel("Elevation (m)", fontsize=18)
        ax.tick_params(direction="in", labelsize=14)
        ax.legend(loc="upper right", fontsize=11, frameon=False, ncol=3)
        ttl = ax.set_title("", fontsize=20)

        def update(k):
            b, wtr, p, _ = frame(cols[k])
            lb.set_data(x, b)
            lw_.set_data(x, wtr)
            lp.set_data(x, p)
            ttl.set_text(title(cols[k]))
            return lb, lw_, lp, ttl

        if MSTYLE_YLIM is None:
            allv = np.concatenate([np.concatenate(frame(c)[:3]) for c in cols])
            allv = allv[~np.isnan(allv)]
            if allv.size:
                ax.set_ylim(allv.min() - 0.1, allv.max() + 0.1)

        tag = f"iteration{iteration}_w{window_size}"
        anim = FuncAnimation(fig, update, frames=len(cols), interval=500, blit=False)
        anim.save(os.path.join(out_dir, f"{tag}.gif"), writer="pillow", fps=2)

        counts = [frame(c)[3] for c in cols]
        best = cols[int(np.argmax(counts))]
        update(cols.index(best))
        fig.savefig(os.path.join(out_dir, f"{tag}_t{int(order[best]) * MSTYLE_FRAME_DT:g}s.png"),
                    dpi=200, bbox_inches="tight")
        plt.close(fig)
    print(f"-> MATLAB-style plots for {transect_id} (iteration {iteration}) saved to {out_dir}")


def train_MAE(
    ds,
    ds_full,
    exclude_tran,
    num_training,
    iterations,
    window_size,
    savepath,
    modelsavepath,
    train_frac=0.80,
    val_frac=0.10,
    random_seed=42,
    epochs=30,
    score_filled_points=False,
    make_videos=True,
    dem_id="",
    initialmodel=None,
    start_iteration=1,
    initial_ds=None
):
    """
    ds      : lower-beach data (CrossShore >= LOWER_BEACH_START), raw elevation in m.
              It is normalized here with one global mean/std from the TRAINING surveys only.
    ds_full : full-profile data in metres, only used for the with-dune video.

    Each iteration trains on windows of the CURRENT training data, which includes the gaps
    filled by earlier iterations. With score_filled_points=False (default), those filled
    points are model input but the loss is computed only on originally observed points.
    """
    os.makedirs(savepath, exist_ok=True)
    os.makedirs(modelsavepath, exist_ok=True)

    selected_ds = select_transects(ds, num_training, exclude_tran)
    included_transects = selected_ds.index.get_level_values("Transect").unique().tolist()
    print("Included transects:", included_transects)

    all_available_transects = ds.index.get_level_values("Transect").unique().tolist()
    heldout_transects_list = [t for t in all_available_transects if t not in included_transects]
    print("Held-out transects (not used in training):", heldout_transects_list)

    train_cols, val_cols, test_cols = make_split(selected_ds.columns, train_frac, val_frac, random_seed)
    n_all = selected_ds.shape[1]
    print(f"Random timestep split (seed={random_seed}): {len(train_cols)} train ({len(train_cols)/n_all:.1%}), "
          f"{len(val_cols)} val ({len(val_cols)/n_all:.1%}), {len(test_cols)} test ({len(test_cols)/n_all:.1%})")

    split_record = {
        "train_cols": _jsonable(train_cols), "val_cols": _jsonable(val_cols), "test_cols": _jsonable(test_cols),
        "included_transects": [str(t) for t in included_transects],
        "random_seed": random_seed, "lower_beach_start": LOWER_BEACH_START,
    }
    for p in (savepath, modelsavepath):
        with open(os.path.join(p, "data_split.json"), "w") as f:
            json.dump(split_record, f, indent=1)

    norm_stats = compute_norm_stats(selected_ds[train_cols])
    save_norm_stats(norm_stats, savepath, modelsavepath)
    print(f"Global normalization (training surveys, CrossShore >= {LOWER_BEACH_START}): "
          f"mean={norm_stats['mean']:.4f} m, std={norm_stats['std']:.4f} m")
    selected_ds = normalize(selected_ds, norm_stats)

    plot_data_split_on_transects(selected_ds, train_cols, val_cols, test_cols, savepath)
    plot_dem_density(ds, savepath, dem_id=dem_id, train_cols=train_cols, val_cols=val_cols,
                     test_cols=test_cols, included_transects=included_transects)

    training_ds = selected_ds[train_cols].copy()
    val_ds_heldout = selected_ds[val_cols].copy()
    test_ds_heldout = selected_ds[test_cols].copy()

    train_orig_valid = training_ds.notna().astype(float)
    val_orig_valid = val_ds_heldout.notna().astype(float)

    current_dataset = initial_ds.copy() if initial_ds is not None else training_ds.copy()
    current_val_dataset = val_ds_heldout.copy()
    active_mask = current_dataset.notna().astype(float)
    val_active_mask = current_val_dataset.notna().astype(float)

    resume_model = None
    if initialmodel is not None:
        if isinstance(initialmodel, tf.keras.Model):
            print("using given model")
            resume_model = initialmodel
        else:
            raise ValueError("model given not valid")

    train_fill_stage = pd.DataFrame(
        np.where(active_mask.values == 1.0, 0.0, np.nan),
        index=current_dataset.index, columns=current_dataset.columns
    )

    n_pts = selected_ds.xs(included_transects[0]).shape[0]
    historical_stages_zoo = {}
    pipeline_history = {}
    current_window_size = int(window_size)

    for iteration in range(start_iteration, iterations + 1):
        stage_name = f"stage_{iteration}_size_{current_window_size}"
        iter_label = f"iteration{iteration}_{stage_name}"
        print(f"\n--- Iteration {iteration}/{iterations} | Window Size: {current_window_size} "
              f"| context/side: {context_for(current_window_size)} | max fillable gap: {max_gap_for(current_window_size)} ---")

        stride = max(1, current_window_size // 2)
        current_windows_idx = find_windows_of_data(current_dataset, current_window_size, stride)
        val_windows_idx = find_windows_of_data(current_val_dataset, current_window_size, stride)

        tf_train, tf_val, n_train_win, n_val_win = prep_training(
            train_source_df=current_dataset, train_orig_valid_df=train_orig_valid,
            split_windows_idx=current_windows_idx,
            val_source_df=current_val_dataset, val_orig_valid_df=val_orig_valid,
            val_windows_idx=val_windows_idx,
            window_size=current_window_size, batch_size=16,
            score_filled_points=score_filled_points
        )
        if n_train_win == 0 or n_val_win == 0:
            print(f"Stopping early at iteration {iteration}: n_train={n_train_win}, n_val={n_val_win} "
                  f"for window_size={current_window_size}.")
            break

        print("training model")
        trained_model, history = run_MAE(
            window_size=current_window_size, train_ds=tf_train, val_ds=tf_val, epochs=epochs,
            model=resume_model, stage_dir=savepath, plot_window_fn=plot_training_window_recon,
            plot_freq=5, stage_label=iter_label
        )
        resume_model = None

        modelpath = os.path.join(modelsavepath, f"it{iteration}_L2R_MAE.keras")
        trained_model.save(modelpath)
        print(f"trained model saved to: {modelpath}")

        print("reconstructing training timesteps")
        reconstructed_df = reconstruct_ds_with_MAE(
            model=trained_model, current_df=current_dataset, active_mask_df=active_mask,
            window_size=current_window_size, stride=5
        )
        reconstructed_df.index = current_dataset.index

        newly_filled = np.isnan(train_fill_stage.values) & ~np.isnan(reconstructed_df.values)
        stage_arg = train_fill_stage.to_numpy(copy=True)
        stage_arg[newly_filled] = float(iteration)
        train_fill_stage = pd.DataFrame(stage_arg, index=train_fill_stage.index, columns=train_fill_stage.columns)
        print(f"filled {int(newly_filled.sum())} training points this iteration")

        historical_stages_zoo[stage_name] = reconstructed_df.copy()

        save_stage_loss_plot(history, current_window_size, stage_dir=savepath, stage_label=iter_label)
        plt.close('all')

        pipeline_history[current_window_size] = {
            "model_path": modelpath,
            "history": history.history if hasattr(history, 'history') else history,
        }

        if make_videos:
            sample_transect_id = pick_sample_transect(reconstructed_df.index.get_level_values(0).unique())
            print(f"video of reconstruction at sample transect {sample_transect_id}")
            save_stage_video_animation(
                orig_df=ds_full[train_cols].xs(sample_transect_id),
                recon_df=denormalize(reconstructed_df, norm_stats).xs(sample_transect_id),
                window_size=current_window_size, stage_dir=savepath, interval=500, include_dune=True,
                filename_prefix=f'tran_{sample_transect_id}_full_profile_w_dune'
            )
            save_stage_video_animation(
                orig_df=training_ds.xs(sample_transect_id),
                recon_df=reconstructed_df.xs(sample_transect_id),
                window_size=current_window_size, stage_dir=savepath, interval=500, include_dune=False,
                filename_prefix=f'tran_{sample_transect_id}_lower_beach'
            )
            plot_iteration_matlab_style(
                ds_full=ds_full, recon_m=denormalize(reconstructed_df, norm_stats), transect_id=sample_transect_id,
                train_cols=train_cols, iteration=iteration,
                window_size=current_window_size, savepath=savepath
            )

        current_dataset = reconstructed_df
        active_mask = current_dataset.notna().astype(float)

        current_val_dataset = reconstruct_ds_with_MAE(
            model=trained_model, current_df=current_val_dataset, active_mask_df=val_active_mask,
            window_size=current_window_size, stride=5
        )
        current_val_dataset.index = val_ds_heldout.index
        val_active_mask = current_val_dataset.notna().astype(float)

        current_mode = reeval_and_hist(
            active_mask_df=active_mask, min_length=max_gap_for(current_window_size) + 1,
            plot_histogram=True, stage_label=iter_label, savepath=savepath
        )
        plt.close('all')

        del trained_model, tf_train, tf_val
        tf.keras.backend.clear_session()
        gc.collect()

        if len(bounded_gap_lengths(active_mask)) == 0:
            print("No bounded gaps left in the training data; stopping.")
            break
        if iteration < iterations:
            if current_window_size >= n_pts:
                print("Window already spans the whole lower beach; stopping.")
                break
            current_window_size = next_window_size(current_window_size, current_mode, n_pts)
        print(f"iteration {iteration} done, next window size: {current_window_size}")

    hov_dir = os.path.join(savepath, "hovmoller_plots")
    for t_id in included_transects:
        plot_hovmoller_comparison(
            orig_transect_df=training_ds.xs(t_id), recon_transect_df=current_dataset.xs(t_id),
            fill_stage_transect_df=train_fill_stage.xs(t_id), transect_id=t_id,
            savepath=hov_dir, tag="train_80pct", max_iterations=iterations
        )

    denormalize(current_dataset, norm_stats).to_pickle(
        os.path.join(savepath, "train_80pct_reconstructed_elev_m.pkl"))

    return (current_dataset, test_ds_heldout, heldout_transects_list,
            pipeline_history, historical_stages_zoo, current_window_size, norm_stats)


def reconstruct_with_model_chain(df, modelsavepath, iterations=10, stride=5, prefix="L2R", verbose=True):
    """Apply it1..itN models in order (each later model sees earlier fills).
    Returns (reconstructed_df, fill_stage_df)."""
    current = df.copy()
    mask = current.notna().astype(float)
    fill_stage = pd.DataFrame(np.where(mask.values == 1.0, 0.0, np.nan), index=df.index, columns=df.columns)

    for it in range(1, iterations + 1):
        mpath = os.path.join(modelsavepath, f"it{it}_{prefix}_MAE.keras")
        if not os.path.exists(mpath):
            if verbose:
                print(f"Stopping chain: {mpath} not found.")
            break
        model = tf.keras.models.load_model(mpath, custom_objects={"Denoise": Denoise}, compile=False)
        ws = int(model.window_size)
        current = reconstruct_ds_with_MAE(model=model, current_df=current, active_mask_df=mask,
                                          window_size=ws, stride=stride)
        current.index = df.index
        newly = np.isnan(fill_stage.values) & ~np.isnan(current.values)
        arr = fill_stage.to_numpy(copy=True)
        arr[newly] = float(it)
        fill_stage = pd.DataFrame(arr, index=df.index, columns=df.columns)
        mask = current.notna().astype(float)
        if verbose:
            print(f"  iteration {it} (window {ws}): filled {int(newly.sum())} points")
        del model
        tf.keras.backend.clear_session()
        gc.collect()
    return current, fill_stage


def evaluate_on_test_timesteps(test_df, modelsavepath, iterations=10, stride=5, savepath=None, norm_stats=None):
    """Apply the saved model chain to the held-out test timesteps, then plot Hovmollers
    and the cross-shore error & variance profile. test_df must already be normalized
    (train_MAE returns it that way); norm_stats converts results back to metres."""
    print("\n==========================================")
    print("EVALUATING ON HELD-OUT 10% TEST TIMESTEPS")
    print("==========================================")

    current_test_df, test_fill_stage = reconstruct_with_model_chain(
        test_df, modelsavepath, iterations=iterations, stride=stride
    )

    if savepath is not None:
        os.makedirs(savepath, exist_ok=True)
        current_test_df.to_pickle(os.path.join(savepath, "test_10pct_reconstructed.pkl"))
        current_test_df.to_csv(os.path.join(savepath, "test_10pct_reconstructed.csv"))
        test_fill_stage.to_pickle(os.path.join(savepath, "test_10pct_fill_stage.pkl"))
        if norm_stats is not None:
            denormalize(current_test_df, norm_stats).to_pickle(
                os.path.join(savepath, "test_10pct_reconstructed_elev_m.pkl"))
        print(f"Saved held-out test reconstructions to {savepath}")

        hov_dir = os.path.join(savepath, "hovmoller_plots_test")
        for t_id in test_df.index.get_level_values("Transect").unique():
            plot_hovmoller_comparison(
                orig_transect_df=test_df.xs(t_id), recon_transect_df=current_test_df.xs(t_id),
                fill_stage_transect_df=test_fill_stage.xs(t_id), transect_id=t_id,
                savepath=hov_dir, tag="test_10pct", max_iterations=iterations
            )

        plot_cross_shore_error_and_variance(
            orig_df=test_df, recon_df=current_test_df, modelsavepath=modelsavepath,
            reconstruct_fn=reconstruct_ds_with_MAE, Denoise_cls=Denoise,
            savepath=savepath, iterations=iterations, tag="test_10pct",
            unit_scale=(norm_stats["std"] if norm_stats is not None else 1.0)
        )

    return current_test_df


# ==========================================
# 6. MAIN EXECUTION
# ==========================================

if __name__ == "__main__":
    # --- Update base_dir to match your HPC cluster's mount point ---
    base_dir = "/rsstu/users/k/kanarde/MasonBEAST"
    run_name = "globalnorm_lowerbeach"   # separate folder from the other two runs

    modelsavepath = os.path.join(base_dir, f"data/trained_models/{run_name}/dense1820_L2R/")
    savepath = os.path.join(base_dir, f"data/testingtime1/{run_name}/dense1820_L2R/")

    # CONTEXT_FRACTION runs save into their own subfolder so the original outputs are kept
    modelsavepath = os.path.join(modelsavepath, RUN_SUBDIR)
    savepath = os.path.join(savepath, RUN_SUBDIR)
    transect_1702827001820_path = os.path.join(base_dir, "data/DEMs/1702827001820/Transects/alongshore_transects.mat")

    ds_full_1820, ds_lower_1820 = build_datasets(transect_1702827001820_path)

    recon_train_df, test_ds_heldout, heldout_transects_list, history, zoo, final_ws, norm_stats = train_MAE(
        ds=ds_lower_1820,
        ds_full=ds_full_1820,
        exclude_tran=[],          # Include transect 7.3
        num_training=[-12, 16.3],
        iterations=10,
        window_size=10,
        savepath=savepath,
        modelsavepath=modelsavepath,
        train_frac=0.80,
        val_frac=0.10,
        random_seed=42,
        epochs=30,
        dem_id="1702827001820",
        score_filled_points=False,
    )

    recon_train_df.to_pickle(os.path.join(savepath, "train_80pct_reconstructed.pkl"))

    evaluate_on_test_timesteps(
        test_df=test_ds_heldout,
        modelsavepath=modelsavepath,
        iterations=10,
        stride=5,
        savepath=savepath,
        norm_stats=norm_stats,
    )
