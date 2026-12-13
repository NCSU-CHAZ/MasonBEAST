# Script to run R2L MAE training on HPC
import os
import re
import glob
import gc
from collections import Counter

# Force non-interactive backend BEFORE importing pyplot (prevents crashes on HPC)
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
import matplotlib.colors as mcolors
import seaborn as sns

import numpy as np
import pandas as pd
import mat73
from scipy.io import loadmat
from scipy import signal
from PIL import Image

from sklearn.metrics import accuracy_score, precision_score, recall_score
from sklearn.model_selection import train_test_split

import tensorflow as tf
tf.config.threading.set_intra_op_parallelism_threads(8)
tf.config.threading.set_inter_op_parallelism_threads(2)
import keras
from tensorflow.keras import layers, losses
from tensorflow.keras.models import Model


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


def beach_elev(
    transect_data,
    region_start=100,
    region_end=200,
    window=120,
    quantile=0.1
):
    def _process_single(transect_matrix):
        beach_region = transect_matrix.iloc[region_start:region_end + 1, :].copy()
        beach_region = beach_region.apply(pd.to_numeric, errors="coerce")

        beachface = pd.DataFrame(
            index=beach_region.index,
            columns=transect_matrix.columns,
            dtype=float
        )

        for i, t in enumerate(transect_matrix.columns):
            start = max(0, i - window + 1)
            time_window = beach_region.iloc[:, start:i + 1]
            beachface[t] = time_window.quantile(quantile, axis=1)

        return beachface

    if isinstance(transect_data, pd.DataFrame):
        return _process_single(transect_data)
    elif isinstance(transect_data, dict):
        return {key: _process_single(df) for key, df in transect_data.items()}
    else:
        raise TypeError("transect_data must be a pandas DataFrame or a dictionary of DataFrames.")


def standardize_to_baseline(transect_data, start_x=200, target_baseline=0.0):
    def _process_single(df):
        df_num = df.apply(pd.to_numeric, errors="coerce")

        if start_x in df_num.index:
            row_idx = df_num.index.get_loc(start_x)
        elif isinstance(start_x, (int, np.integer)):
            row_idx = start_x
        else:
            row_idx = np.argmin(np.abs(df_num.index.astype(float) - float(start_x)))

        means_per_timestep = df_num.iloc[row_idx:, :].mean(axis=0)
        standardized_df = df_num.sub(means_per_timestep, axis=1) + target_baseline

        return standardized_df, means_per_timestep

    if isinstance(transect_data, pd.DataFrame):
        return _process_single(transect_data)
    elif isinstance(transect_data, dict):
        std_dict = {}
        means_dict = {}
        for key, df in transect_data.items():
            std_df, means = _process_single(df)
            std_dict[key] = std_df
            means_dict[key] = means
        return std_dict, means_dict
    else:
        raise TypeError("transect_data must be a pandas DataFrame or a dictionary of DataFrames.")


def add_mean(ds_demeaned, avg_mwl):
    if isinstance(avg_mwl, pd.DataFrame) and not isinstance(avg_mwl.index, pd.MultiIndex):
        mwl_by_tran = avg_mwl.T.reindex(ds_demeaned.index, level="Transect")
        return ds_demeaned + mwl_by_tran

    return ds_demeaned.add(avg_mwl, axis=0)


# ==========================================
# 2. MODEL & TRAINING FUNCTIONS
# ==========================================

def define_R2L_functions():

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
            self.build((None, window_size, 2))

        def call(self, x):
            x = self.enc_conv1(x)
            x = self.enc_conv2(x)
            encoded = self.enc_conv3(x)
            x = self.dec_tr1(encoded)
            x = self.dec_tr2(x)
            x = self.dec_tr3(x)
            x = self.dec_flat(x)
            x = self.dec_dense(x)
            decoded = self.dec_reshape(x)
            return decoded

        def get_config(self):
            config = super(Denoise, self).get_config()
            config.update({"window_size": self.window_size})
            return config

        @classmethod
        def from_config(cls, config):
            return cls(**config)

        def train_step(self, data):
            x_input, y, mask, start_idx, t_step = data

            with tf.GradientTape() as tape:
                y_pred = self(x_input, training=True)
                mse = tf.square(y_pred - y)
                masked_mse = mse * (1.0 - mask)
                loss = tf.reduce_sum(masked_mse) / (tf.reduce_sum(1.0 - mask) + 1e-6)

            trainable_vars = self.trainable_variables
            gradients = tape.gradient(loss, trainable_vars)
            self.optimizer.apply_gradients(zip(gradients, trainable_vars))

            return {"loss": loss}

        def test_step(self, data):
            x, y, mask, start_idx, t_step = data

            y_pred = self(x, training=False)
            mse = tf.square(y_pred - y)
            masked_mse = mse * (1.0 - mask)
            loss = tf.reduce_sum(masked_mse) / (tf.reduce_sum(1.0 - mask) + 1e-6)

            return {"loss": loss}

    class WindowReconCallback(keras.callbacks.Callback):
        """
        Saves a reconstruction snapshot of a fixed validation window
        during training at epoch 1, every `plot_freq` epochs, and the final epoch.
        """
        def __init__(self, sample_batch, window_size, stage_dir, plot_fn, plot_freq=5, total_epochs=30, stage_label=""):
            super().__init__()
            self.x_input, self.y_true, self.mask, _, _ = sample_batch
            self.window_size = window_size
            self.stage_dir = stage_dir
            self.plot_fn = plot_fn
            self.plot_freq = plot_freq
            self.total_epochs = total_epochs
            self.stage_label = stage_label

        def on_epoch_end(self, epoch, logs=None):
            current_epoch = epoch + 1
            if current_epoch == 1 or current_epoch % self.plot_freq == 0 or current_epoch == self.total_epochs:
                y_pred = self.model.predict(self.x_input, verbose=0)
                self.plot_fn(
                    x_input=self.x_input.numpy(),
                    y_true=self.y_true.numpy(),
                    mask=self.mask.numpy(),
                    y_pred=y_pred,
                    window_size=self.window_size,
                    epoch=current_epoch,
                    stage_dir=self.stage_dir,
                    stage_label=self.stage_label,
                    sample_idx=0
                )

    def gap_mask(x, mask_ratio):
        length = tf.shape(x)[0]
        gap_size = tf.cast(tf.cast(length, tf.float32) * mask_ratio, tf.int32)
        gap_size = tf.maximum(gap_size, 1)
        max_start = tf.maximum(length - gap_size, 0)

        start = tf.random.uniform([], minval=0, maxval=max_start + 1, dtype=tf.int32)
        range_idx = tf.range(length)
        if_in_gap = tf.logical_and(range_idx >= start, range_idx < (start + gap_size))

        gap_mask_tensor = tf.cast(if_in_gap, tf.float32)
        gap_mask_tensor = tf.expand_dims(gap_mask_tensor, -1)
        mask = 1 - gap_mask_tensor
        x_masked = x * mask
        return x_masked, mask

    def random_mask(x, mask_ratio):
        mask = tf.cast(tf.random.uniform(tf.shape(x)) > mask_ratio, tf.float32)
        x_masked = x * mask
        return x_masked, mask

    def masking_layer(x, start, t_step):
        window_size = tf.shape(x)[0]
        x = tf.reshape(tf.cast(x, tf.float32), [window_size, 1])
        mask_ratio = tf.random.uniform([], 0.1, 0.8)

        use_gaps = tf.random.uniform([]) < 0.7
        x_masked, mask = tf.cond(
            use_gaps,
            lambda: gap_mask(x, mask_ratio),
            lambda: random_mask(x, mask_ratio)
        )
        x_input = tf.concat([x_masked, mask], axis=-1)
        return x_input, x, mask, start, t_step

    def prep_training(train_source_df, split_windows_idx, val_source_df, val_windows_idx, batch_size=16, random_seed=42):
        """
        Extracts training windows from the 80% training split and validation windows
        from the dedicated held-out 10% validation split.
        """
        def grab_windows(source_df, win_dict):
            X, info = [], []
            for t, spans in win_dict.items():
                transect = source_df[t].values
                for (start, stop) in spans:
                    X.append(transect[start:stop])
                    info.append({'timestep': t, 'start': start, 'stop': stop})
            return np.array(X, dtype="float32"), info

        X_train, info_train = grab_windows(train_source_df, split_windows_idx)
        X_val, info_val = grab_windows(val_source_df, val_windows_idx)

        print(f"Window count (80% Train / 10% Held-out Val) --- Train: {len(X_train)}, Val: {len(X_val)}")

        def build_ds(X, info, shuffle=False):
            if len(X) == 0:
                print("0 windows found, non-nan segments are shorter than window size")

            starts = np.array([i['start'] for i in info])
            tsteps = np.array([i['timestep'] for i in info])
            ds = tf.data.Dataset.from_tensor_slices((X, starts, tsteps))

            if shuffle and len(X) > 0:
                ds = ds.shuffle(buffer_size=len(X), reshuffle_each_iteration=True)

            return (
                ds.map(masking_layer, num_parallel_calls=tf.data.AUTOTUNE)
                .batch(batch_size, drop_remainder=False)
                .prefetch(tf.data.AUTOTUNE)
            )

        train_ds = build_ds(X_train, info_train, shuffle=True)
        val_ds = build_ds(X_val, info_val, shuffle=False)

        return train_ds, val_ds, len(X_train), len(X_val)

    def window_split(start, stop, size, overlap):
        max_start = stop - size
        return [(i, i + size) for i in range(max_start, start - 1, -int(overlap))]

    def is_gap_too_big(mask, window_size):
        mask_str = "".join(mask.astype(int).astype(str))
        return "0" * window_size in mask_str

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
            model.compile(optimizer='adam')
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

    def reconstruct_ds_with_MAE(model, current_df, active_mask_df, window_size, stride=5):
        x_matrix = tf.convert_to_tensor(current_df.values, dtype=tf.float32)
        transect_pts, tsteps = x_matrix.shape
        mask_matrix = active_mask_df.values.astype(np.float32)

        reconstructed_all = []

        for i in range(tsteps):
            x_1dim = x_matrix[:, i].numpy()
            mask_1dim = mask_matrix[:, i]
            valid_indices = np.where(mask_1dim == 1.0)[0]
            last_valid_index = valid_indices[-1] if len(valid_indices) > 0 else -1

            full_recon = np.zeros_like(x_1dim)
            counts = np.zeros_like(x_1dim)

            batch_inputs = []
            batch_meta = []

            for start in range(transect_pts - window_size, -1, -stride):
                end = start + window_size
                window_data = np.nan_to_num(x_1dim[start:end])
                window_mask = mask_1dim[start:end]

                is_already_full = np.all(window_mask == 1.0)
                has_gap_inside = np.any(window_mask == 0.0)

                if is_already_full:
                    full_recon[start:end] = np.nansum([full_recon[start:end], window_data], axis=0)
                    counts[start:end] += 1
                    continue

                if has_gap_inside:
                    gap_indices = np.where(window_mask == 0.0)[0]
                    total_real_data_pts = np.sum(window_mask == 1.0)
                    has_any_local_context = total_real_data_pts >= 1

                    full_gap_idx = start + gap_indices[0]
                    g_start = full_gap_idx
                    if is_gap_too_big(window_mask, window_size=window_size):
                        while g_start > 0 and mask_1dim[g_start - 1] == 0.0:
                            g_start -= 1
                        g_end = start + gap_indices[-1]
                        while g_end < transect_pts - 1 and mask_1dim[g_end + 1] == 0.0:
                            g_end += 1
                        gap_size = g_end - g_start + 1
                        if gap_size > window_size:
                            continue

                    has_bounds = (window_mask[0] == 1.0) and (window_mask[-1] == 1.0)
                    left_bound = (window_mask[0] == 1.0) or (start > 0 and mask_1dim[start - 1] == 1.0)
                    right_bound = (window_mask[-1] == 1.0) or (end < transect_pts and mask_1dim[end] == 1)
                    both_sides_bounded = left_bound or right_bound
                    is_bounded = both_sides_bounded or has_bounds

                    if has_any_local_context and is_bounded:
                        batch_inputs.append(np.stack([window_data, window_mask], axis=-1))
                        batch_meta.append((start, end, window_data, window_mask))

            if batch_inputs:
                batch_arr = np.asarray(batch_inputs, dtype=np.float32)
                batch_preds = model(batch_arr, training=False).numpy().reshape(len(batch_inputs), window_size)
                for (start, end, window_data, window_mask), model_recon in zip(batch_meta, batch_preds):
                    recon_window = np.where(window_mask == 1.0, window_data, model_recon)
                    full_recon[start:end] = np.nansum([full_recon[start:end], recon_window], axis=0)
                    counts[start:end] += (window_mask == 0.0).astype(float)

            raw_prediction = np.divide(
                full_recon, counts, out=np.full_like(full_recon, np.nan), where=counts > 0
            )
            if last_valid_index != -1 and last_valid_index < len(raw_prediction) - 1:
                raw_prediction[last_valid_index + 1:] = np.nan

            final_transect = raw_prediction.copy()
            is_gap = (mask_1dim == 0)
            gap_changes = np.diff(is_gap.astype(int))

            gap_starts = np.where(gap_changes == 1)[0] + 1
            gap_ends = np.where(gap_changes == -1)[0]

            if is_gap[0]:
                gap_starts = np.insert(gap_starts, 0, 0)
            if is_gap[-1]:
                gap_ends = np.append(gap_ends, len(is_gap) - 1)

            blend_zone = min(4, int(window_size / 4))
            for g_start, g_end in zip(gap_starts, gap_ends):
                current_gap_size = g_end - g_start + 1
                if current_gap_size <= 6:
                    continue
                if g_start > blend_zone:
                    anchor_val = x_1dim[g_start - 1]
                    for b in range(blend_zone):
                        idx = g_start + b
                        if idx <= g_end and not np.isnan(raw_prediction[idx]):
                            alpha = (b + 1) / (blend_zone + 1)
                            final_transect[idx] = (1 - alpha) * anchor_val + alpha * raw_prediction[idx]
                if g_end < len(x_1dim) - 1:
                    right_anchor_idx = min(len(x_1dim) - 1, g_end + 1)
                    if mask_1dim[right_anchor_idx] == 1.0:
                        anchor_val = x_1dim[g_end + 1]
                        for b in range(blend_zone):
                            idx = g_end - b
                            if idx >= g_start and not np.isnan(raw_prediction[idx]):
                                alpha = (b + 1) / (blend_zone + 1)
                                final_transect[idx] = (1 - alpha) * anchor_val + alpha * raw_prediction[idx]

            final_transect = np.where(mask_1dim == 1.0, x_1dim, final_transect)
            reconstructed_all.append(final_transect)

        return pd.DataFrame(
            np.stack(reconstructed_all, axis=1),
            columns=current_df.columns,
            index=current_df.index
        )

    def find_windows_of_data(df, window_size, overlap_stride):
        window_idx = {}
        for timestep, transect in df.items():
            arg = transect.values
            masked = np.ma.masked_invalid(arg)
            clumps = np.ma.clump_unmasked(masked)
            window_idx[timestep] = [(s.start, s.stop) for s in clumps]

        split_windows_idx = {}
        for timestep in window_idx:
            new_windows = []
            for (start, stop) in window_idx[timestep]:
                length = stop - start
                if length >= window_size:
                    new_windows.extend(window_split(start, stop, window_size, overlap_stride))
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
# 3. PLOTTING FUNCTIONS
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

        plt.plot(x_idx, truth, color='black', linestyle='--', linewidth=1.8, label='Ground Truth')
        plt.plot(x_idx, pred, color='deeppink', linewidth=2.2, label='MAE Prediction')
        plt.scatter(x_idx, observed, color='#1f77b4', s=30, zorder=4, label='Unmasked Input')

        prefix = f"{stage_label} | " if stage_label else ""
        plt.title(f"{prefix}Window Recon (Size: {window_size}) | Epoch: {epoch}", fontsize=12, fontweight='bold')
        plt.xlabel("Window Index")
        plt.ylabel("Standardized Elevation")
        plt.grid(True, linestyle=':', alpha=0.6)
        plt.legend(loc='best')

        tag = f"{stage_label}_" if stage_label else ""
        filename = f"val_recon_{tag}w{window_size}_epoch_{epoch:03d}.png"
        filepath = os.path.join(stage_dir, filename)
        plt.savefig(filepath, dpi=200, bbox_inches='tight')
        plt.close()

    def reeval_and_hist(active_mask_df, min_length, target_val=0, plot_histogram=True, stage_label="", savepath=""):
        mask_matrix = active_mask_df.values
        spatial_pts, tsteps = mask_matrix.shape
        all_window_lengths = []

        for col in range(tsteps):
            column = mask_matrix[:, col]
            is_target = (column == target_val)
            bound = np.hstack(([False], is_target, [False]))
            diffs = np.diff(bound.astype(int))

            starts = np.where(diffs == 1)[0]
            ends = np.where(diffs == -1)[0]
            lengths = ends - starts

            all_window_lengths.extend(lengths)

        filtered_lengths = [l for l in all_window_lengths if l >= min_length]
        if not filtered_lengths:
            print(f"No segments >= {min_length} found for {stage_label}.")
            return None

        freq_map = Counter(filtered_lengths)
        mode_size = freq_map.most_common(1)[0][0]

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
            plt.title(f'Distribution of Gap Segments ({stage_label})')
            plt.xlabel('Segment Length')
            plt.ylabel('Frequency')
            plt.legend()
            plt.grid(axis='y', linestyle=':', alpha=0.6)
            filename = f"histogram_{stage_label}.png"
            filepath = os.path.join(savepath, filename)
            plt.savefig(filepath, bbox_inches='tight')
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
        os.makedirs(stage_dir, exist_ok=True)

        DUNE_OFFSET = 200
        TOTAL_POINTS = 551

        orig_data = orig_df.values
        recon_data = recon_df.values

        n_timesteps = orig_data.shape[1]
        x_coords = np.arange(TOTAL_POINTS)

        fig, ax = plt.subplots(figsize=(12, 5))

        all_valid = np.concatenate([
            orig_data[~np.isnan(orig_data)],
            recon_data[~np.isnan(recon_data)]
        ])
        y_min, y_max = (np.min(all_valid), np.max(all_valid)) if len(all_valid) > 0 else (-1.0, 1.0)

        ax.set_xlim(0, TOTAL_POINTS)
        ax.set_ylim(y_min - 0.1, y_max + 0.1)
        ax.set_xlabel("Full Cross-shore Index")
        ax.set_ylabel("Elevation (m)" if include_dune else "Demeaned Elevation (m)")

        label_recon = f'MAE-{window_size} Recon'
        label_orig = 'Original Survey' + (' (with Dune)' if include_dune else ' (Demeaned Lower Beach)')

        line_recon, = ax.plot([], [], color='deeppink', linewidth=2, label=label_recon)
        line_orig, = ax.plot([], [], color='blue', alpha=0.6, label=label_orig)

        ax.axvline(x=DUNE_OFFSET, color='black', linestyle=':', alpha=0.5, label='Dune Cutoff (index 200)')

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

            if orig_data.shape[0] == 351:
                y_orig_full[DUNE_OFFSET:] = orig_data[:, frame]
            else:
                y_orig_full[:] = orig_data[:, frame]
                if not include_dune:
                    y_orig_full[:DUNE_OFFSET] = np.nan

            recon_lower = recon_data[:, frame] if recon_data.shape[0] == 351 else recon_data[DUNE_OFFSET:, frame]

            if include_dune:
                y_recon_full[:DUNE_OFFSET] = y_orig_full[:DUNE_OFFSET]
                y_recon_full[DUNE_OFFSET:] = recon_lower
            else:
                y_recon_full[DUNE_OFFSET:] = recon_lower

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
                    span = ax.axvspan(start, end, color='gray', alpha=0.25, zorder=0)
                    gap_spans.append(span)

            line_recon.set_data(x_coords, y_recon_full)
            line_orig.set_data(x_coords, y_orig_full)

            mode_title = "With Dune (Mean Added)" if include_dune else "Demeaned (Dune Placeholder)"
            ax.set_title(f"Reconstruction [{mode_title}] | Stage: MAE-{window_size} | Timestep: {frame}")
            return [line_orig, line_recon] + gap_spans

        anim = FuncAnimation(fig, update, frames=n_timesteps, interval=interval, blit=True)

        video_path = os.path.join(stage_dir, f"{filename_prefix}_MAE{window_size}.gif")
        anim.save(video_path, writer="pillow")
        plt.close()

    def save_stage_loss_plot(history, window_size, stage_dir='stage_results', stage_label=""):
        os.makedirs(stage_dir, exist_ok=True)
        history_dict = history.history if hasattr(history, 'history') else history

        loss = history_dict.get('loss', [])
        val_loss = history_dict.get('val_loss', [])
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
        plt.ylabel('Loss', fontsize=12)
        plt.grid(True, linestyle='--', alpha=0.5)
        plt.legend(fontsize=11, loc='upper right')

        tag = f"{stage_label}_" if stage_label else ""
        filename = f"loss_{tag}window_{window_size}.png"
        filepath = os.path.join(stage_dir, filename)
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
        """
        Generates a 3-panel cross-shore space-time Hovmoller heatmap for a single transect:
          1. Original Survey (gaps shown in white/gray)
          2. Final Reconstructed Profile
          3. Iteration-Filled Map (0 = original data, 1..N = iteration that filled the gap, NaN = unfilled)
        """
        os.makedirs(savepath, exist_ok=True)

        orig_vals = orig_transect_df.values
        recon_vals = recon_transect_df.values
        stage_vals = fill_stage_transect_df.values

        cross_shore = orig_transect_df.index.values
        n_tsteps = orig_vals.shape[1]

        # Shared elevation color limits
        valid_elev = np.concatenate([
            orig_vals[~np.isnan(orig_vals)],
            recon_vals[~np.isnan(recon_vals)]
        ])
        vmin, vmax = (np.percentile(valid_elev, 2), np.percentile(valid_elev, 98)) if len(valid_elev) > 0 else (-1.0, 1.0)

        fig, axes = plt.subplots(3, 1, figsize=(13, 11), sharex=True, sharey=True)

        cmap_elev = plt.cm.viridis.copy()
        cmap_elev.set_bad(color='#e0e0e0')

        # Panel 1: Original Survey
        im0 = axes[0].imshow(
            orig_vals,
            aspect='auto',
            origin='upper',
            extent=[0, n_tsteps, cross_shore[-1], cross_shore[0]],
            cmap=cmap_elev,
            vmin=vmin,
            vmax=vmax
        )
        axes[0].set_title(f"Transect {transect_id} ({tag}) — Original Survey (Gray = Missing Data)", fontweight='bold')
        axes[0].set_ylabel("Cross-Shore Index")
        fig.colorbar(im0, ax=axes[0], pad=0.01, label="Elevation (m)")

        # Panel 2: Final Reconstructed Survey
        im1 = axes[1].imshow(
            recon_vals,
            aspect='auto',
            origin='upper',
            extent=[0, n_tsteps, cross_shore[-1], cross_shore[0]],
            cmap=cmap_elev,
            vmin=vmin,
            vmax=vmax
        )
        axes[1].set_title(f"Transect {transect_id} ({tag}) — Final Reconstructed Profile", fontweight='bold')
        axes[1].set_ylabel("Cross-Shore Index")
        fig.colorbar(im1, ax=axes[1], pad=0.01, label="Elevation (m)")

        # Panel 3: Iteration-Filled Map (0 = Original, 1..max_iterations = Iteration filled, NaN = Still Unfilled)
        cmap_iter = plt.cm.plasma.copy()
        cmap_iter.set_under(color='#d9d9d9')  # 0 = Original observed data
        cmap_iter.set_bad(color='#2b2b2b')    # NaN = Unfilled gap

        im2 = axes[2].imshow(
            stage_vals,
            aspect='auto',
            origin='upper',
            extent=[0, n_tsteps, cross_shore[-1], cross_shore[0]],
            cmap=cmap_iter,
            vmin=0.5,
            vmax=max_iterations + 0.5
        )
        axes[2].set_title(
            f"Transect {transect_id} ({tag}) — Gap-Fill Stage Map (Light Gray = Original, Dark = Unfilled)",
            fontweight='bold'
        )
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
        tag="test_10pct"
    ):
        """
        Plots a 3-panel cross-shore diagnostic profile (X-axis = Cross-Shore Index):
          1. Data Coverage (%): Original vs. Final Reconstructed valid point percentage
          2. Elevation Variance / Std Dev (m): Original vs. Reconstructed temporal std dev
          3. Cross-Shore Reconstruction RMSE (m): Evaluated by masking valid windows on the
             test profiles so spatial error across the beach face & surf zone is quantified.
        """
        os.makedirs(savepath, exist_ok=True)

        # Group by CrossShore index across all transects and timesteps
        orig_cs = orig_df.groupby(level="CrossShore")
        recon_cs = recon_df.groupby(level="CrossShore")

        cross_shore_idx = orig_cs.mean().index.values

        # 1. Coverage (%)
        orig_cov = orig_df.notna().groupby(level="CrossShore").mean().mean(axis=1).values * 100.0
        recon_cov = recon_df.notna().groupby(level="CrossShore").mean().mean(axis=1).values * 100.0

        # 2. Temporal Standard Deviation across cross-shore positions
        orig_std = orig_df.std(axis=1).groupby(level="CrossShore").mean().values
        recon_std = recon_df.std(axis=1).groupby(level="CrossShore").mean().values

        # 3. Cross-Shore RMSE profile using controlled gap-masking on valid test segments
        # (Does NOT alter recon_df; purely computes spatial RMSE along CrossShore)
        rng = np.random.default_rng(42)
        synth_masked_df = orig_df.copy()
        eval_mask = np.zeros(orig_df.shape, dtype=bool)

        vals = synth_masked_df.values
        n_rows, n_cols = vals.shape
        for c in range(n_cols):
            valid_rows = np.where(~np.isnan(vals[:, c]))[0]
            if len(valid_rows) > 30:
                # Mask a contiguous 15-point block inside valid observations
                start_pick = rng.choice(valid_rows[:-15])
                block = np.arange(start_pick, min(start_pick + 15, n_rows))
                actual_valid = block[~np.isnan(vals[block, c])]
                vals[actual_valid, c] = np.nan
                eval_mask[actual_valid, c] = True

        current_eval_df = synth_masked_df.copy()
        current_eval_mask = (~np.isnan(current_eval_df)).astype(float)

        for it in range(1, iterations + 1):
            mpath = os.path.join(modelsavepath, f"it{it}_R2L_MAE.keras")
            if not os.path.exists(mpath):
                break
            m = tf.keras.models.load_model(mpath, custom_objects={"Denoise": Denoise_cls})
            current_eval_df = reconstruct_fn(
                model=m,
                current_df=current_eval_df,
                active_mask_df=current_eval_mask,
                window_size=m.window_size,
                stride=5
            )
            current_eval_df.index = orig_df.index
            current_eval_mask = (~np.isnan(current_eval_df)).astype(float)
            del m
            tf.keras.backend.clear_session()
            gc.collect()

        sq_err = (current_eval_df.values - orig_df.values) ** 2
        sq_err[~eval_mask] = np.nan
        sq_err_df = pd.DataFrame(sq_err, index=orig_df.index, columns=orig_df.columns)
        cs_rmse = np.sqrt(sq_err_df.groupby(level="CrossShore").mean().mean(axis=1).values)

        # Plot 3-panel Cross-Shore Profile
        fig, axes = plt.subplots(3, 1, figsize=(12, 10), sharex=True)

        # Top: Coverage
        axes[0].plot(cross_shore_idx, orig_cov, color='#1f77b4', linewidth=2, label='Original Coverage (%)')
        axes[0].plot(cross_shore_idx, recon_cov, color='deeppink', linewidth=2, label='Reconstructed Coverage (%)')
        axes[0].set_ylabel("Valid Data (%)")
        axes[0].set_ylim(0, 105)
        axes[0].set_title(f"Cross-Shore Coverage, Variance & Error Profile ({tag})", fontsize=13, fontweight='bold')
        axes[0].grid(True, linestyle=':', alpha=0.6)
        axes[0].legend(loc='lower left')

        # Middle: Elevation Variance / Std Dev
        axes[1].plot(cross_shore_idx, orig_std, color='#1f77b4', linewidth=2, label='Original Elevation Std Dev (m)')
        axes[1].plot(cross_shore_idx, recon_std, color='deeppink', linestyle='--', linewidth=2, label='Reconstructed Elevation Std Dev (m)')
        axes[1].set_ylabel("Std Dev (m)")
        axes[1].grid(True, linestyle=':', alpha=0.6)
        axes[1].legend(loc='upper right')

        # Bottom: Cross-Shore RMSE
        axes[2].plot(cross_shore_idx, cs_rmse, color='#d62728', linewidth=2, label='Cross-Shore RMSE (m)')
        axes[2].fill_between(cross_shore_idx, 0, cs_rmse, color='#d62728', alpha=0.15)
        axes[2].set_ylabel("RMSE (m)")
        axes[2].set_xlabel("Cross-Shore Index")
        axes[2].grid(True, linestyle=':', alpha=0.6)
        axes[2].legend(loc='upper right')

        plt.tight_layout()
        out_file = os.path.join(savepath, f"cross_shore_error_variance_{tag}.png")
        plt.savefig(out_file, dpi=250, bbox_inches='tight')
        plt.close()
        print(f"-> Saved cross-shore error & variance profile to: {out_file}")

    def plot_heldout_transect_profiles(
        orig_full_transect_df,
        recon_full_transect_df,
        transect_id,
        savepath,
        n_snapshots=6
    ):
        """
        Plots multi-timestep profile snapshots for a transect that was completely held out
        of training, showing the real filled gaps (NO synthetic masking).
        """
        os.makedirs(savepath, exist_ok=True)

        n_tsteps = orig_full_transect_df.shape[1]
        # Pick timesteps that actually had gaps filled
        orig_vals = orig_full_transect_df.values
        recon_vals = recon_full_transect_df.values
        gap_counts_per_t = np.sum(np.isnan(orig_vals[200:, :]) & ~np.isnan(recon_vals[200:, :]), axis=0)
        candidate_t = np.where(gap_counts_per_t > 0)[0]

        if len(candidate_t) == 0:
            selected_t = np.linspace(0, n_tsteps - 1, min(n_snapshots, n_tsteps), dtype=int)
        else:
            idx_picks = np.linspace(0, len(candidate_t) - 1, min(n_snapshots, len(candidate_t)), dtype=int)
            selected_t = candidate_t[idx_picks]

        cols = 2
        rows = int(np.ceil(len(selected_t) / cols))
        fig, axes = plt.subplots(rows, cols, figsize=(14, 3.8 * rows), sharex=True)
        axes = np.array(axes).reshape(-1)
        x_coords = np.arange(orig_vals.shape[0])

        for ax_idx, t_idx in enumerate(selected_t):
            ax = axes[ax_idx]
            y_orig = orig_vals[:, t_idx]
            y_recon = recon_vals[:, t_idx]

            # Highlight real natural gaps on lower beach (index >= 200)
            is_gap = np.isnan(y_orig)
            is_gap[:200] = False
            if np.any(is_gap):
                diff = np.diff(is_gap.astype(int))
                g_starts = np.where(diff == 1)[0] + 1
                g_ends = np.where(diff == -1)[0] + 1
                if is_gap[0]:
                    g_starts = np.insert(g_starts, 0, 0)
                if is_gap[-1]:
                    g_ends = np.append(g_ends, len(is_gap) - 1)
                for g_i, (gs, ge) in enumerate(zip(g_starts, g_ends)):
                    ax.axvspan(gs, ge, color='gray', alpha=0.25, label='Natural Gap' if g_i == 0 else "")

            ax.plot(x_coords, y_recon, color='deeppink', linewidth=2.0, label='MAE Filled Profile')
            ax.plot(x_coords, y_orig, color='#1f77b4', linewidth=1.5, alpha=0.8, label='Original Survey')
            ax.axvline(x=200, color='black', linestyle=':', alpha=0.5)
            ax.set_title(f"Timestep {t_idx} (Filled {gap_counts_per_t[t_idx]} pts)")
            ax.set_ylabel("Elevation (m)")
            ax.grid(True, linestyle=':', alpha=0.5)
            if ax_idx == 0:
                ax.legend(loc='lower left', fontsize=9)

        for unused_ax in axes[len(selected_t):]:
            unused_ax.axis('off')

        fig.suptitle(f"Held-Out Transect {transect_id} — Natural Gap Reconstruction (No Synthetic Masking)", fontsize=14, fontweight='bold')
        plt.tight_layout()
        safe_id = str(transect_id).replace("/", "_")
        out_file = os.path.join(savepath, f"heldout_transect_{safe_id}_filled_profiles.png")
        plt.savefig(out_file, dpi=250, bbox_inches='tight')
        plt.close()
        print(f"-> Saved held-out transect profile snapshots to: {out_file}")

    return {
        "plot_training_window_recon": plot_training_window_recon,
        "reeval_and_hist": reeval_and_hist,
        "save_stage_video_animation": save_stage_video_animation,
        "save_stage_loss_plot": save_stage_loss_plot,
        "plot_hovmoller_comparison": plot_hovmoller_comparison,
        "plot_cross_shore_error_and_variance": plot_cross_shore_error_and_variance,
        "plot_heldout_transect_profiles": plot_heldout_transect_profiles,
    }


# ==========================================
# 4. UNPACK TOOLS, TRAINER & EVALUATORS
# ==========================================

R2L_tools = define_R2L_functions()
Denoise = R2L_tools["Denoise"]
prep_training = R2L_tools["prep_training"]
run_MAE = R2L_tools["run_MAE"]
reconstruct_ds_with_MAE = R2L_tools["reconstruct_ds_with_MAE"]
find_windows_of_data = R2L_tools["find_windows_of_data"]
window_split = R2L_tools["window_split"]

plot_tools = define_plotting_functions()
plot_training_window_recon = plot_tools["plot_training_window_recon"]
reeval_and_hist = plot_tools["reeval_and_hist"]
save_stage_video_animation = plot_tools["save_stage_video_animation"]
save_stage_loss_plot = plot_tools["save_stage_loss_plot"]
plot_hovmoller_comparison = plot_tools["plot_hovmoller_comparison"]
plot_cross_shore_error_and_variance = plot_tools["plot_cross_shore_error_and_variance"]
plot_heldout_transect_profiles = plot_tools["plot_heldout_transect_profiles"]



def plot_data_split_on_transects(selected_ds, train_cols, val_cols, test_cols, savepath):
    """
    Plots the 80% Train / 10% Validation / 10% Test split across all transects and survey timesteps,
    plus cross-shore valid-data coverage (%) for each split.
    """
    os.makedirs(savepath, exist_ok=True)
    transects = list(selected_ds.index.get_level_values("Transect").unique())
    timesteps = list(selected_ds.columns)
    n_tran = len(transects)
    n_time = len(timesteps)

    train_set = set(train_cols)
    val_set = set(val_cols)
    test_set = set(test_cols)

    # Code matrix: 0 = missing/all-NaN survey, 1 = Train (80%), 2 = Val (10%), 3 = Test (10%)
    grid = np.zeros((n_tran, n_time), dtype=float)
    for r_idx, tid in enumerate(transects):
        sub = selected_ds.xs(tid)
        has_data = (~np.isnan(sub.values)).any(axis=0)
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

    cmap = ListedColormap(["#EAEAEA", "#1f77b4", "#ff7f0e", "#2ca02c"])
    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(15, 8.5), gridspec_kw={"height_ratios": [2.2, 1.0]}
    )

    ax1.imshow(grid, aspect="auto", cmap=cmap, vmin=-0.5, vmax=3.5, interpolation="nearest")
    ax1.set_yticks(np.arange(n_tran))
    ax1.set_yticklabels([str(t) for t in transects], fontsize=8)
    ax1.set_ylabel("Transect ID", fontsize=11)
    ax1.set_xlabel("Survey Timestep Index", fontsize=11)
    ax1.set_title(
        f"Temporal Data Split Across Transects ? Train: {len(train_cols)} ({len(train_cols)/n_time:.1%}) | "
        f"Val: {len(val_cols)} ({len(val_cols)/n_time:.1%}) | Test: {len(test_cols)} ({len(test_cols)/n_time:.1%})",
        fontsize=12, fontweight="bold"
    )

    legend_handles = [
        Patch(facecolor="#1f77b4", label=f"Train ({len(train_cols)} surveys, {len(train_cols)/n_time:.1%})"),
        Patch(facecolor="#ff7f0e", label=f"Validation ({len(val_cols)} surveys, {len(val_cols)/n_time:.1%})"),
        Patch(facecolor="#2ca02c", label=f"Test ({len(test_cols)} surveys, {len(test_cols)/n_time:.1%})"),
        Patch(facecolor="#EAEAEA", edgecolor="#BBBBBB", label="No Survey Data (All NaN)"),
    ]
    ax1.legend(handles=legend_handles, loc="upper right", frameon=True, fontsize=9)

    # Bottom panel: cross-shore valid-data coverage (%) per split
    cross_shore_idx = selected_ds.index.get_level_values("CrossShore").unique().values
    for label, cols, color in [
        ("Train (80%)", train_cols, "#1f77b4"),
        ("Validation (10%)", val_cols, "#ff7f0e"),
        ("Test (10%)", test_cols, "#2ca02c"),
    ]:
        sub_df = selected_ds[cols]
        cov = (~np.isnan(sub_df.values)).reshape(n_tran, len(cross_shore_idx), len(cols)).mean(axis=(0, 2)) * 100.0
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
    print(f"Saved 80/10/10 transect data-split plot to: {out_path}")


def train_MAE(
    ds,
    ds_orig,
    exclude_tran,
    num_training,
    iterations,
    window_size,
    avg_mwl,
    savepath,
    modelsavepath,
    train_frac=0.80,
    val_frac=0.10,
    random_seed=42,
    initialmodel=None,
    start_iteration=1,
    initial_ds=None
):
    os.makedirs(savepath, exist_ok=True)
    os.makedirs(modelsavepath, exist_ok=True)

    # 1. Spatial selection: grab transects within [start_col, end_col]
    if isinstance(num_training, (list, tuple)) and len(num_training) == 2:
        start_col = float(num_training[0])
        end_col = float(num_training[1])

        def extract_transect_num(name):
            match = re.search(r'(-?\d+\.?\d*)', str(name))
            return float(match.group(1)) if match else np.nan

        t_names = ds.index.get_level_values(0)
        row_nums = np.array([extract_transect_num(t) for t in t_names])
        mask = (row_nums >= start_col) & (row_nums <= end_col)
        selected_ds = ds[mask].copy()
    else:
        selected_ds = ds.copy()

    if selected_ds.empty or selected_ds.shape[1] == 0:
        raise ValueError(f"No valid transects in range {num_training}")

    # Exclude any specified transect(s) (pass [] or None to include all, e.g., 7.3)
    if exclude_tran:
        exclude_list = exclude_tran if isinstance(exclude_tran, list) else [exclude_tran]
        exclude_list = [ex for ex in exclude_list if ex not in (None, "")]
        if exclude_list:
            all_transects = selected_ds.index.get_level_values("Transect").unique()
            to_drop = [
                t for t in all_transects
                if any(str(ex) in str(t) for ex in exclude_list)
            ]
            if to_drop:
                print(f"Excluding transects: {to_drop}")
                selected_ds = selected_ds.drop(index=to_drop, level="Transect")

    included_transects = selected_ds.index.get_level_values("Transect").unique().tolist()
    print("Included transects:", included_transects)

    # Identify transects completely held out of training (outside [-12, 16.3] or excluded)
    all_available_transects = ds.index.get_level_values("Transect").unique().tolist()
    heldout_transects_list = [t for t in all_available_transects if t not in included_transects]
    print("Held-out transects (not used in training):", heldout_transects_list)

    # 2. Random temporal split: 80% training, 10% held-out validation, 10% held-out testing
    all_timesteps = list(selected_ds.columns)
    train_cols, temp_cols = train_test_split(
        all_timesteps,
        train_size=train_frac,
        random_state=random_seed,
        shuffle=True
    )
    val_ratio_within_temp = val_frac / (1.0 - train_frac)
    val_cols, test_cols = train_test_split(
        temp_cols,
        train_size=val_ratio_within_temp,
        random_state=random_seed,
        shuffle=True
    )

    col_order = {col: idx for idx, col in enumerate(selected_ds.columns)}
    train_cols = sorted(train_cols, key=lambda c: col_order[c])
    val_cols = sorted(val_cols, key=lambda c: col_order[c])
    test_cols = sorted(test_cols, key=lambda c: col_order[c])

    print(
        f"Random timestep split (range {num_training}, seed={random_seed}): "
        f"{len(train_cols)} train ({len(train_cols)/len(all_timesteps):.1%}), "
        f"{len(val_cols)} val ({len(val_cols)/len(all_timesteps):.1%}), "
        f"{len(test_cols)} test ({len(test_cols)/len(all_timesteps):.1%})"
    )

    plot_data_split_on_transects(
        selected_ds=selected_ds,
        train_cols=train_cols,
        val_cols=val_cols,
        test_cols=test_cols,
        savepath=savepath
    )

    training_ds = selected_ds[train_cols].copy()
    val_ds_heldout = selected_ds[val_cols].copy()
    test_ds_heldout = selected_ds[test_cols].copy()

    if initial_ds is not None:
        current_dataset = initial_ds.copy()
    else:
        current_dataset = training_ds.copy()

    current_val_dataset = val_ds_heldout.copy()
    val_active_mask = (~np.isnan(current_val_dataset)).astype(float)

    resume_model = None
    if initialmodel is not None:
        if isinstance(initialmodel, tf.keras.Model):
            print("using given model")
            resume_model = initialmodel
        else:
            raise ValueError("model given not valid")

    active_mask = (~np.isnan(current_dataset)).astype(float)

    # Track which iteration filled each cell (0 = originally present, 1..N = iteration filled, NaN = unfilled)
    train_fill_stage = pd.DataFrame(
        np.where(active_mask.values == 1.0, 0.0, np.nan),
        index=current_dataset.index,
        columns=current_dataset.columns
    )

    historical_stages_zoo = {}
    pipeline_history = {}
    current_window_size = window_size

    # 3. Iterative training over the randomly selected 90% training timesteps
    for iteration in range(start_iteration, iterations + 1):
        current_mode = None
        stage_name = f"stage_{iteration}_size_{current_window_size}"
        iter_label = f"iteration{iteration}_{stage_name}"
        print(f"\n--- Iteration {iteration}/{iterations} | Window Size: {current_window_size} ---")

        current_windows_idx = find_windows_of_data(
            current_dataset,
            window_size=current_window_size,
            overlap_stride=int(current_window_size // 2)
        )
        if sum(len(v) for v in current_windows_idx.values()) == 0:
            print(f"No valid training windows left for window_size={current_window_size}; stopping iterations early.")
            break
        
        print("prepping training data")
        val_windows_idx = find_windows_of_data(
            current_val_dataset,
            window_size=current_window_size,
            overlap_stride=int(current_window_size // 2)
        )
        tf_train, tf_val, n_train_win, n_val_win = prep_training(
            train_source_df=current_dataset,
            split_windows_idx=current_windows_idx,
            val_source_df=current_val_dataset,
            val_windows_idx=val_windows_idx,
            batch_size=16,
            random_seed=random_seed
        )

        if n_train_win == 0 or n_val_win == 0:
            print(f"Stopping early at iteration {iteration}: empty split (n_train={n_train_win}, n_val={n_val_win}) for window_size={current_window_size}.")
            break

        print("training model")
        trained_model, history = run_MAE(
            window_size=current_window_size,
            train_ds=tf_train,
            val_ds=tf_val,
            epochs=30,
            model=resume_model,
            stage_dir=savepath,
            plot_window_fn=plot_training_window_recon,
            plot_freq=5,
            stage_label=iter_label
        )
        resume_model = None

        print("reconstructing training timesteps")
        reconstructed_df = reconstruct_ds_with_MAE(
            model=trained_model,
            current_df=current_dataset,
            active_mask_df=active_mask,
            window_size=current_window_size,
            stride=5
        )
        reconstructed_df.index = current_dataset.index

        # Record newly filled cells in train_fill_stage
        newly_filled = np.isnan(train_fill_stage.values) & (~np.isnan(reconstructed_df.values))
        #train_fill_stage.values[newly_filled] = float(iteration)
        stage_arg=train_fill_stage.to_numpy(copy=True)
        stage_arg[newly_filled]=float(iteration)
        train_fill_stage=pd.DataFrame(stage_arg,index=train_fill_stage.index,columns=train_fill_stage.columns)

        historical_stages_zoo[stage_name] = reconstructed_df.copy()

        print("plotting error and loss")
        save_stage_loss_plot(
            history=history,
            window_size=current_window_size,
            stage_dir=savepath,
            stage_label=iter_label
        )
        plt.close('all')

        pipeline_history[current_window_size] = {
            "model_path": modelsavepath,
            "history": history.history if hasattr(history, 'history') else history,
            "dataset_after_stage": reconstructed_df.copy()
        }

        all_id = reconstructed_df.index.get_level_values(0).unique()
        sample_transect_id = all_id[0]
        print(f"video of reconstruction at sample transect {sample_transect_id}")

        orig_full_mean_df = ds_orig[train_cols]
        recon_mean_df = add_mean(reconstructed_df, avg_mwl=avg_mwl.loc[train_cols])
        save_stage_video_animation(
            orig_df=orig_full_mean_df.xs(sample_transect_id),
            recon_df=recon_mean_df.xs(sample_transect_id),
            window_size=current_window_size,
            stage_dir=savepath,
            interval=500,
            include_dune=True,
            filename_prefix=f'tran_{sample_transect_id}_full_profile_w_dune'
        )
        save_stage_video_animation(
            orig_df=training_ds.xs(sample_transect_id),
            recon_df=reconstructed_df.xs(sample_transect_id),
            window_size=current_window_size,
            stage_dir=savepath,
            interval=500,
            include_dune=False,
            filename_prefix=f'tran_{sample_transect_id}_demeaned_profile_no_dune'
        )

        current_dataset = reconstructed_df
        active_mask = (~np.isnan(current_dataset)).astype(float)

        reconstructed_val_df = reconstruct_ds_with_MAE(
            model=trained_model,
            current_df=current_val_dataset,
            active_mask_df=val_active_mask,
            window_size=current_window_size,
            stride=5
        )
        reconstructed_val_df.index = current_val_dataset.index
        current_val_dataset = reconstructed_val_df
        val_active_mask = (~np.isnan(current_val_dataset)).astype(float)

        floor = current_window_size + 10
        current_mode = reeval_and_hist(
            active_mask_df=active_mask,
            min_length=floor,
            target_val=0,
            plot_histogram=True,
            stage_label=iter_label,
            savepath=savepath
        )
        plt.close('all')

        if iteration < iterations:
            if current_mode is not None:
                if current_mode <= current_window_size:
                    current_window_size = current_window_size + 15
                else:
                    current_window_size = int(current_mode)
            else:
                current_window_size = current_window_size + 15

        modelname = f"it{iteration}_R2L_MAE"
        modelpath = os.path.join(modelsavepath, f"{modelname}.keras")
        trained_model.save(modelpath)
        print(f"trained model saved to: {modelpath}")
        print(f"iteration {iteration} done, next window size: {current_window_size}")

        del trained_model
        del tf_train
        del tf_val
        tf.keras.backend.clear_session()
        gc.collect()

    # 4. Generate Space-Time Hovmoller Heatmaps for training transects
    hov_dir = os.path.join(savepath, "hovmoller_plots")
    for t_id in included_transects:
        plot_hovmoller_comparison(
            orig_transect_df=training_ds.xs(t_id),
            recon_transect_df=current_dataset.xs(t_id),
            fill_stage_transect_df=train_fill_stage.xs(t_id),
            transect_id=t_id,
            savepath=hov_dir,
            tag="train_90pct",
            max_iterations=iterations
        )

    return (
        current_dataset,
        test_ds_heldout,
        heldout_transects_list,
        pipeline_history,
        historical_stages_zoo,
        current_window_size
    )


def evaluate_on_test_timesteps(test_df, orig_test_df, modelsavepath, iterations=10, stride=5, savepath=None):
    """
    Applies the saved iterative R2L MAE models sequentially to the held-out 10% test timesteps,
    then generates Hovmoller heatmaps and the Cross-Shore Error & Variance profile.
    """
    print("\n==========================================")
    print("EVALUATING ON HELD-OUT 10% TEST TIMESTEPS")
    print("==========================================")

    current_test_df = test_df.copy()
    test_mask = (~np.isnan(current_test_df)).astype(float)
    test_fill_stage = pd.DataFrame(
        np.where(test_mask.values == 1.0, 0.0, np.nan),
        index=current_test_df.index,
        columns=current_test_df.columns
    )

    for iteration in range(1, iterations + 1):
        modelpath = os.path.join(modelsavepath, f"it{iteration}_R2L_MAE.keras")
        if not os.path.exists(modelpath):
            print(f"Stopping test evaluation: {modelpath} not found.")
            break

        model = tf.keras.models.load_model(modelpath, custom_objects={"Denoise": Denoise})
        ws = model.window_size
        print(f"Test Eval | Iteration {iteration}/{iterations} (window_size={ws})")

        current_test_df = reconstruct_ds_with_MAE(
            model=model,
            current_df=current_test_df,
            active_mask_df=test_mask,
            window_size=ws,
            stride=stride
        )
        current_test_df.index = test_df.index

        #newly_filled = np.isnan(test_fill_stage.values) & (~np.isnan(current_test_df.values))
        #stage_arg = test_fill_stage.to_numpy(copy=True)
        stage_arg[newly_filled] = float(iteration)
        test_fill_stage = pd.DataFrame(stage_arg, index=test_fill_stage.index, columns=test_fill_stage.columns)
        newly_filled = np.isnan(test_fill_stage.values) & (~np.isnan(current_test_df.values))
        stage_arg = test_fill_stage.to_numpy(copy=True)
        stage_arg[newly_filled] = float(iteration)
        test_fill_stage = pd.DataFrame(stage_arg, index=test_fill_stage.index, columns=test_fill_stage.columns)
        test_mask = (~np.isnan(current_test_df)).astype(float)

        del model
        tf.keras.backend.clear_session()
        gc.collect()

    if savepath is not None:
        os.makedirs(savepath, exist_ok=True)
        pkl_out = os.path.join(savepath, "test_10pct_reconstructed.pkl")
        csv_out = os.path.join(savepath, "test_10pct_reconstructed.csv")
        current_test_df.to_pickle(pkl_out)
        current_test_df.to_csv(csv_out)
        print(f"Saved held-out 10% test reconstructions to:\n  {pkl_out}\n  {csv_out}")

        # Generate Cross-Shore Error & Variance Profile on the 10% test timesteps
        plot_cross_shore_error_and_variance(
            orig_df=orig_test_df,
            recon_df=current_test_df,
            modelsavepath=modelsavepath,
            reconstruct_fn=reconstruct_ds_with_MAE,
            Denoise_cls=Denoise,
            savepath=savepath,
            iterations=iterations,
            tag="test_10pct"
        )

    return current_test_df



# ==========================================
# 5. MAIN EXECUTION
# ==========================================

if __name__ == "__main__":
    # --- Update base_dir to match your HPC cluster's mount point ---
    base_dir = "/rsstu/users/k/kanarde/MasonBEAST"

    modelsavepath = os.path.join(base_dir, "data/trained_models/testing_standardization/dense1820_R2L_linearactivation/")
    savepath = os.path.join(base_dir, "data/testingtime1/testing_standardization/dense1820_R2L_linearactivation/")
    transect_1702827001820_path = os.path.join(base_dir, "data/DEMs/1702827001820/Transects/alongshore_transects.mat")
    figpath1820 = os.path.join(savepath, "1702827001820/Figures/")

    # Load and sort transects
    tran1702827001820 = loadNprep(transect_1702827001820_path)
    sorted_1820_dict = sort_transects(tran1702827001820, descending=True)

    # Standardize to baseline
    disp_dict, mean_dict = standardize_to_baseline(
        sorted_1820_dict, start_x=200, target_baseline=0.0
    )
    sorted_1820 = pd.concat(sorted_1820_dict)
    sorted_1820.index.names = ["Transect", "CrossShore"]

    ds1820_demeaned = pd.concat(disp_dict)
    ds1820_demeaned.index.names = ["Transect", "CrossShore"]

    avg_mwl1820 = pd.DataFrame(mean_dict)

    # 1. Train on random 90% of timesteps across all transects in [-12, 16.3] (including 7.3)
    recon_train_df, test_ds_heldout, heldout_transects_list, history, zoo, fnal_ws = train_MAE(
        ds=ds1820_demeaned,
        ds_orig=sorted_1820,
        exclude_tran=[],          # Include transect 7.3
        num_training=[-12, 16.3],
        iterations=10,
        window_size=10,
        avg_mwl=avg_mwl1820,
        savepath=savepath,
        modelsavepath=modelsavepath,
        train_frac=0.80,
        val_frac=0.10,          # Random 90% timesteps train, 10% timesteps test
        random_seed=42,
    )

    # Save the 90% training reconstruction
    recon_train_df.to_pickle(os.path.join(savepath, "train_80pct_reconstructed.pkl"))

    # 2. Reconstruct the held-out 10% test timesteps + plot Cross-Shore Error & Variance profile
    recon_test_df = evaluate_on_test_timesteps(
        test_df=test_ds_heldout,
        orig_test_df=test_ds_heldout,
        modelsavepath=modelsavepath,
        iterations=10,
        stride=5,
        savepath=savepath
    )
