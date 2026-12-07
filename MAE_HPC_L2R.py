# Script to run L2R MAE training on HPC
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
    # If avg_mwl has columns=Transects and rows=Timesteps
    if isinstance(avg_mwl, pd.DataFrame) and not isinstance(avg_mwl.index, pd.MultiIndex):
        mwl_by_tran = avg_mwl.T
        return ds_demeaned.add(mwl_by_tran, level="Transect", axis=0)

    return ds_demeaned.add(avg_mwl, axis=0)


# ==========================================
# 2. MODEL & TRAINING FUNCTIONS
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
            self.dec_dense = layers.Dense(window_size, activation='sigmoid')
            self.dec_reshape = layers.Reshape((window_size, 1))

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

    def prep_training(train_source_df, split_windows_idx, batch_size=16):
        timesteps = sorted(split_windows_idx.keys())
        n = len(timesteps)

        train_end = int(n * 0.7)
        val_end = int(n * 0.85)

        train_time = timesteps[:train_end]
        val_time = timesteps[train_end:val_end]
        test_time = timesteps[val_end:]

        def grab_windows(time_list):
            X, info = [], []
            for t in time_list:
                transect = train_source_df[t].values
                for (start, stop) in split_windows_idx[t]:
                    X.append(transect[start:stop])
                    info.append({'timestep': t, 'start': start, 'stop': stop})
            return np.array(X, dtype="float32"), info

        X_train, info_train = grab_windows(train_time)
        X_val, info_val = grab_windows(val_time)
        X_test, info_test = grab_windows(test_time)

        print(f"Window count --- Train: {len(X_train)}, Val: {len(X_val)}, Test: {len(X_test)}")

        def build_ds(X, info):
            if len(X) == 0:
                print("0 windows found, non-nan segments are shorter than window size")

            starts = np.array([i['start'] for i in info])
            tsteps = np.array([i['timestep'] for i in info])
            ds = tf.data.Dataset.from_tensor_slices((X, starts, tsteps))
            return (
                ds.map(masking_layer, num_parallel_calls=tf.data.AUTOTUNE)
                .batch(batch_size, drop_remainder=False)
                .prefetch(tf.data.AUTOTUNE)
            )

        train_ds = build_ds(X_train, info_train)
        test_ds = build_ds(X_test, info_test)
        val_ds = build_ds(X_val, info_val)

        return train_ds, val_ds, test_ds

    def window_split(start, stop, size, overlap):
        return [(i, i + size) for i in range(start, stop - size + 1, int(overlap))]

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

        # verbose=2 prints one clean line per epoch for SLURM logs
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

            for start in range(0, transect_pts - window_size + 1, stride):
                end = start + window_size
                window_data = np.nan_to_num(x_1dim[start:end])
                window_mask = mask_1dim[start:end]
                combined_input = np.stack([window_data, window_mask], axis=-1).reshape(1, window_size, 2)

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
                        model_recon = model.predict(combined_input, verbose=0).flatten()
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
        """
        Plots a single validation window's ground truth, unmasked input points,
        and MAE prediction at a given epoch during training.
        """
        os.makedirs(stage_dir, exist_ok=True)

        truth = y_true[sample_idx].flatten()
        pred = y_pred[sample_idx].flatten()
        m = mask[sample_idx].flatten()
        observed = np.where(m == 1.0, truth, np.nan)
        x_idx = np.arange(window_size)

        plt.figure(figsize=(10, 4))

        # Shade masked gap regions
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

    return {
        "plot_training_window_recon": plot_training_window_recon,
        "reeval_and_hist": reeval_and_hist,
        "save_stage_video_animation": save_stage_video_animation,
        "save_stage_loss_plot": save_stage_loss_plot,
    }


# ==========================================
# 4. UNPACK TOOLS & DEFINE ITERATIVE TRAINER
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
    initialmodel=None,
    start_iteration=1,
    initial_ds=None
):
    os.makedirs(savepath, exist_ok=True)
    os.makedirs(modelsavepath, exist_ok=True)

    # Grab subset of training data from the transect ds
    if isinstance(num_training, (list, tuple)) and len(num_training) == 2:
        start_col = float(num_training[0])
        end_col = float(num_training[1])

        def extract_transect_num(name):
            match = re.search(r'(-?\d+\.?\d*)', str(name))
            return float(match.group(1)) if match else np.nan

        t_names = ds.index.get_level_values(0)
        row_nums = np.array([extract_transect_num(t) for t in t_names])
        mask = (row_nums >= start_col) & (row_nums <= end_col)
        training_ds = ds[mask].copy()
    else:
        training_ds = ds.copy()

    if training_ds.empty or training_ds.shape[1] == 0:
        raise ValueError(f"No valid transects in range {num_training}")

    # Exclude any specified transect(s) from the 'Transect' index level
    exclude_list = exclude_tran if isinstance(exclude_tran, list) else [exclude_tran]
    all_transects = training_ds.index.get_level_values("Transect").unique()
    to_drop = [
        t for t in all_transects
        if any(str(ex) in str(t) for ex in exclude_list)
    ]
    if to_drop:
        print(f"Excluding transects from training: {to_drop}")
        training_ds = training_ds.drop(index=to_drop, level="Transect")

    # If starting with a saved model previously trained
    if initial_ds is not None:
        current_dataset = initial_ds.copy()
    else:
        current_dataset = training_ds.copy()

    # Model loading if given
    resume_model = None
    if initialmodel is not None:
        if isinstance(initialmodel, tf.keras.Model):
            print("using given model")
            resume_model = initialmodel
        else:
            raise ValueError("model given not valid")

    active_mask = (~np.isnan(current_dataset)).astype(float)
    historical_stages_zoo = {}
    pipeline_history = {}
    current_window_size = window_size

    # Iterative training
    for iteration in range(start_iteration, iterations + 1):
        current_mode = None
        stage_name = f"stage_{iteration}_size_{current_window_size}"
        iter_label = f"iteration{iteration}_{stage_name}"
        print(f"\n--- Iteration {iteration}/{iterations} | Window Size: {current_window_size} ---")

        # Map of continuous segments in transect for training
        current_windows_idx = find_windows_of_data(
            training_ds,
            window_size=current_window_size,
            overlap_stride=int(current_window_size // 2)
        )

        # Prep alongshore transect windows of given size
        print("prepping training data")
        tf_train, tf_val, tf_test = prep_training(
            train_source_df=training_ds,
            split_windows_idx=current_windows_idx,
            batch_size=16
        )
        print("train shape:", tf_train.element_spec)
        print("val shape:", tf_val.element_spec)

        # Train model + save validation window reconstruction snapshots during training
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

        # Reconstruct transect
        print("reconstructing")
        reconstructed_df = reconstruct_ds_with_MAE(
            model=trained_model,
            current_df=current_dataset,
            active_mask_df=active_mask,
            window_size=current_window_size,
            stride=5
        )
        reconstructed_df.index = current_dataset.index
        print("shape (pts x tsteps):", reconstructed_df.shape)
        print("unique transects:", reconstructed_df.index.get_level_values(0).unique().tolist())

        # Store results
        historical_stages_zoo[stage_name] = reconstructed_df.copy()

        # 1. Plot learning curve for this iteration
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

        # 2. Save reconstruction animations for sample transect
        all_id = reconstructed_df.index.get_level_values(0).unique()
        sample_transect_id = all_id[0]
        print(f"video of reconstruction at sample transect {sample_transect_id}")

        orig_full_mean_df = ds_orig
        recon_mean_df = add_mean(reconstructed_df, avg_mwl=avg_mwl)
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
            orig_df=ds.xs(sample_transect_id),
            recon_df=reconstructed_df.xs(sample_transect_id),
            window_size=current_window_size,
            stage_dir=savepath,
            interval=500,
            include_dune=False,
            filename_prefix=f'tran_{sample_transect_id}_demeaned_profile_no_dune'
        )

        # Update dataset and mask for next iteration
        current_dataset = reconstructed_df
        active_mask = (~np.isnan(current_dataset)).astype(float)

        # 3. Plot gap histogram on EVERY reconstruction iteration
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

        # Update window size for next iteration
        if iteration < iterations:
            if current_mode is not None:
                if current_mode <= current_window_size:
                    current_window_size = current_window_size + 15
                else:
                    current_window_size = int(current_mode)
            else:
                current_window_size = current_window_size + 15

        # Save model checkpoint
        modelname = f"it{iteration}_L2R_MAE"
        modelpath = os.path.join(modelsavepath, f"{modelname}.keras")
        trained_model.save(modelpath)
        print(f"trained model saved to: {modelpath}")
        print(f"iteration {iteration} done, next window size: {current_window_size}")

        # Free memory before next iteration
        del trained_model
        del tf_train
        del tf_val
        del tf_test
        tf.keras.backend.clear_session()
        gc.collect()

    return current_dataset, pipeline_history, historical_stages_zoo, current_window_size


# ==========================================
# 5. MAIN EXECUTION
# ==========================================

if __name__ == "__main__":
    # --- Update base_dir to match your HPC cluster's mount point ---
    base_dir = "/projects/kanarde/MasonBEAST"

    modelsavepath = os.path.join(base_dir, "data/trained_models/testing_standardization/dense1820/")
    savepath = os.path.join(base_dir, "data/testingtime1/testing_standardization/dense1820/")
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

    # Run iterative L2R MAE training
    recon_df, history, zoo, fnal_ws = train_MAE(
        ds=ds1820_demeaned,
        ds_orig=sorted_1820,
        exclude_tran="7.3",
        num_training=[-12, 16.3],
        iterations=10,
        window_size=10,
        avg_mwl=avg_mwl1820,
        savepath=savepath,
        modelsavepath=modelsavepath,
    )