import os
import re
import math
import importlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # Safe for headless HPC execution
import matplotlib.pyplot as plt
import tensorflow as tf

# -------------------------------------------------------------------------
# 1. Configuration (Exact Paths from MAE_HPC_*.py)
# -------------------------------------------------------------------------
BASE_DIR = "/rsstu/users/k/kanarde/MasonBEAST"
MAT_PATH = os.path.join(
    BASE_DIR, "data/DEMs/1702827001820/Transects/alongshore_transects.mat"
)
FINAL_WINDOW_SIZE = 175  # Window size at iteration 10
STRIDE = 5
RANDOM_SEED = 42
TRAIN_FRAC = 0.80
VAL_FRAC = 0.10

PIPELINES = {
    "L2R": {
        "module": "MAE_HPC_L2R",
        "model_dir": os.path.join(
            BASE_DIR, "data/trained_models/testing_standardization/dense1820_linearactivation"
        ),
        "data_dir": os.path.join(
            BASE_DIR, "data/testingtime1/testing_standardization/dense1820_linearactivation"
        ),
        "model_file": "it10_L2R_MAE.keras",
    },
    "R2L": {
        "module": "MAE_HPC_R2L",
        "model_dir": os.path.join(
            BASE_DIR, "data/trained_models/testing_standardization/dense1820_R2L_linearactivation"
        ),
        "data_dir": os.path.join(
            BASE_DIR, "data/testingtime1/testing_standardization/dense1820_R2L_linearactivation"
        ),
        "model_file": "it10_R2L_MAE.keras",
    },
    "ALT": {
        "module": "MAE_HPC_ALT",
        "model_dir": os.path.join(
            BASE_DIR, "data/trained_models/testing_standardization/dense1820_ALT_linearactivation"
        ),
        "data_dir": os.path.join(
            BASE_DIR, "data/testingtime1/testing_standardization/dense1820_ALT_linearactivation"
        ),
        "model_file": "it10_ALT_MAE.keras",
    },
}


# -------------------------------------------------------------------------
# 2. Transect Prediction, Alongshore Sorting & Plotting Functions
# -------------------------------------------------------------------------
def predict_transect(mae_pipe, model, transect_df, window_size, stride=5):
    """Apply the pre-trained MAE model onto a single transect DataFrame to predict gaps."""
    current_dataset = transect_df.copy()
    active_mask = (~np.isnan(current_dataset)).astype(float)

    reconstructed_df = mae_pipe.reconstruct_ds_with_MAE(
        model=model,
        current_df=current_dataset,
        active_mask_df=active_mask,
        window_size=window_size,
        stride=stride,
    )
    reconstructed_df.index = current_dataset.index
    return reconstructed_df


def extract_y_loc(name):
    match = re.search(r"y(-?\d+\.?\d*)", str(name))
    if match:
        return float(match.group(1))
    return 0.0


def plot_transect_reconstructions(
    transect_name, orig_df, recon_df, save_dir, pipeline_label
):
    """Plot all held-out 10% test surveys for a single transect."""
    survey_cols = list(orig_df.columns)
    n_surveys = len(survey_cols)
    x_idx = orig_df.index.to_numpy()

    ncols = 4
    nrows = math.ceil(n_surveys / ncols)
    fig, axes = plt.subplots(
        nrows, ncols, figsize=(4.5 * ncols, 2.8 * nrows), sharex=True, sharey=True
    )
    axes = np.atleast_1d(axes).ravel()

    for idx, col in enumerate(survey_cols):
        ax = axes[idx]
        y_orig = orig_df[col].to_numpy(dtype=float)
        y_recon = recon_df[col].to_numpy(dtype=float)
        filled_mask = np.isnan(y_orig) & (~np.isnan(y_recon))

        ax.plot(x_idx, y_recon, color="#1f77b4", lw=1.2, alpha=0.85, label="Reconstructed")
        ax.plot(x_idx, y_orig, color="black", lw=1.4, label="Observed")

        if np.any(filled_mask):
            y_filled_only = np.where(filled_mask, y_recon, np.nan)
            ax.scatter(
                x_idx[filled_mask],
                y_recon[filled_mask],
                color="#d62728",
                s=10,
                zorder=4,
                label="Predicted Gap",
            )
            ax.plot(x_idx, y_filled_only, color="#d62728", lw=1.6, zorder=3)

        n_filled = int(np.sum(filled_mask))
        ax.set_title(f"{col}\n(filled: {n_filled} pts)", fontsize=8.5)
        ax.grid(True, linestyle=":", alpha=0.5)
        if idx == 0:
            ax.legend(loc="upper right", fontsize=7.5, framealpha=0.9)

    for empty_ax in axes[n_surveys:]:
        empty_ax.set_visible(False)

    fig.suptitle(
        f"{transect_name} — Held-Out 10% Test Cross-Shore Reconstructions ({pipeline_label} Iter 10)",
        fontsize=13,
        fontweight="bold",
        y=1.005,
    )
    fig.supxlabel("Cross-Shore Index", fontsize=11)
    fig.supylabel("Elevation (Demeaned, m)", fontsize=11)
    plt.tight_layout()

    out_png = os.path.join(save_dir, f"{transect_name}_test_cross_shore.png")
    plt.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_alongshore_survey_overview(
    sorted_orig, sorted_recon, survey_col, save_path, pipeline_label
):
    """Plot a single held-out test survey across every sorted transect from south to north."""
    transect_names = list(sorted_orig.keys())
    n_transects = len(transect_names)
    ncols = 4
    nrows = math.ceil(n_transects / ncols)

    fig, axes = plt.subplots(
        nrows, ncols, figsize=(4.5 * ncols, 2.6 * nrows), sharex=True, sharey=True
    )
    axes = np.atleast_1d(axes).ravel()

    for idx, t_name in enumerate(transect_names):
        ax = axes[idx]
        x_idx = sorted_orig[t_name].index.to_numpy()
        y_orig = sorted_orig[t_name][survey_col].to_numpy(dtype=float)
        y_recon = sorted_recon[t_name][survey_col].to_numpy(dtype=float)
        filled_mask = np.isnan(y_orig) & (~np.isnan(y_recon))

        ax.plot(x_idx, y_recon, color="#1f77b4", lw=1.2, label="Reconstructed")
        ax.plot(x_idx, y_orig, color="black", lw=1.3, label="Observed")
        if np.any(filled_mask):
            ax.scatter(
                x_idx[filled_mask],
                y_recon[filled_mask],
                color="#d62728",
                s=9,
                zorder=4,
                label="Predicted Gap",
            )

        ax.set_title(f"{t_name} (filled={int(np.sum(filled_mask))})", fontsize=8.5)
        ax.grid(True, linestyle=":", alpha=0.5)
        if idx == 0:
            ax.legend(loc="upper right", fontsize=7.5)

    for empty_ax in axes[n_transects:]:
        empty_ax.set_visible(False)

    fig.suptitle(
        f"Alongshore Test Survey Overview ({survey_col}) — {pipeline_label} Iter 10",
        fontsize=13,
        fontweight="bold",
        y=1.005,
    )
    fig.supxlabel("Cross-Shore Index", fontsize=11)
    fig.supylabel("Elevation (Demeaned, m)", fontsize=11)
    plt.tight_layout()
    plt.savefig(save_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


# -------------------------------------------------------------------------
# 3. Load Normalized Dataset & Deterministic 10% Held-Out Test Split
# -------------------------------------------------------------------------
base_pipe = importlib.import_module("MAE_HPC_L2R")
tran_raw = base_pipe.loadNprep(MAT_PATH)
sorted_dict = base_pipe.sort_transects(tran_raw, descending=True)
disp_dict, mean_dict = base_pipe.standardize_to_baseline(
    sorted_dict, start_x=200, target_baseline=0.0
)

ds_demeaned = pd.concat(disp_dict)
ds_demeaned.index.names = ["Transect", "CrossShore"]
avg_mwl = pd.DataFrame(mean_dict)

selected_transects = [
    t for t in ds_demeaned.index.get_level_values("Transect").unique()
    if -12.0 <= extract_y_loc(t) <= 16.3
]
selected_ds = ds_demeaned.loc[selected_transects].copy()

all_cols = list(selected_ds.columns)
rng = np.random.default_rng(RANDOM_SEED)
perm_cols = list(rng.permutation(all_cols))
n_total = len(perm_cols)
n_train = int(round(TRAIN_FRAC * n_total))
n_val = int(round(VAL_FRAC * n_total))
test_cols = perm_cols[n_train + n_val :]

test_df_norm = selected_ds[test_cols].copy()
print(f"Loaded held-out 10% test set: {test_df_norm.shape} ({len(test_cols)} surveys)")

alongshore_transects = {
    transect_name: group.droplevel("Transect")
    for transect_name, group in test_df_norm.groupby(level="Transect")
}
sorted_alongshore_keys = sorted(alongshore_transects.keys(), key=extract_y_loc)
sorted_alongshore = {k: alongshore_transects[k] for k in sorted_alongshore_keys}
print(f"Sorted {len(sorted_alongshore)} transects alongshore from {sorted_alongshore_keys[0]} to {sorted_alongshore_keys[-1]}")


# -------------------------------------------------------------------------
# 4. Run Inference & Cross-Shore Plotting for Each Available Iter 10 Model
# -------------------------------------------------------------------------
for pipe_name, cfg in PIPELINES.items():
    model_path = os.path.join(cfg["model_dir"], cfg["model_file"])
    if not os.path.exists(model_path):
        print(f"\n[{pipe_name}] Skipping — model not found yet at: {model_path}")
        continue

    print(f"\n[{pipe_name}] Loading Iteration 10 model: {model_path}")
    mae_pipe = importlib.import_module(cfg["module"])

    output_dir = os.path.join(cfg["data_dir"], "post_iter10_test_predictions")
    plot_dir = os.path.join(output_dir, "cross_shore_plots")
    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(plot_dir, exist_ok=True)

    custom_objects = {
        name: obj
        for name, obj in vars(mae_pipe).items()
        if isinstance(obj, type) and issubclass(obj, tf.keras.layers.Layer)
    }
    trained_model = tf.keras.models.load_model(
        model_path, custom_objects=custom_objects, compile=False
    )

    inferred_ws = trained_model.input_shape[1] if isinstance(trained_model.input_shape, tuple) and trained_model.input_shape[1] is not None else FINAL_WINDOW_SIZE
    print(f"  [{pipe_name}] Using model window_size={inferred_ws}")

    reconstructed_transects = {}
    for transect_name, transect_df in sorted_alongshore.items():
        print(f"  [{pipe_name}] Predicting & plotting {transect_name} ...")
        wrapped_df = pd.concat({transect_name: transect_df}, names=["Transect"])
        recon_wrapped = predict_transect(
            mae_pipe=mae_pipe,
            model=trained_model,
            transect_df=wrapped_df,
            window_size=inferred_ws,
            stride=STRIDE,
        )
        recon_transect = recon_wrapped.droplevel("Transect")
        reconstructed_transects[transect_name] = recon_transect

        recon_transect.to_csv(os.path.join(output_dir, f"{transect_name}_test_pred.csv"))
        plot_transect_reconstructions(
            transect_name=transect_name,
            orig_df=transect_df,
            recon_df=recon_transect,
            save_dir=plot_dir,
            pipeline_label=pipe_name,
        )

    full_test_reconstructed = pd.concat(reconstructed_transects, names=["Transect"])
    full_test_reconstructed.to_pickle(
        os.path.join(output_dir, f"test_10pct_iter10_{pipe_name}_reconstructed.pkl")
    )

    full_test_elev = mae_pipe.add_mean(
        full_test_reconstructed.copy(), avg_mwl=avg_mwl.loc[test_cols]
    )
    full_test_elev.to_pickle(
        os.path.join(output_dir, f"test_10pct_iter10_{pipe_name}_elev_m.pkl")
    )

    filled_counts = (
        np.isnan(test_df_norm.loc[sorted_alongshore_keys])
        & (~np.isnan(full_test_reconstructed))
    ).sum(axis=0)
    most_filled_survey = filled_counts.idxmax()
    overview_path = os.path.join(
        plot_dir, f"alongshore_overview_{pipe_name}_{most_filled_survey}.png"
    )
    plot_alongshore_survey_overview(
        sorted_orig=sorted_alongshore,
        sorted_recon=reconstructed_transects,
        survey_col=most_filled_survey,
        save_path=overview_path,
        pipeline_label=pipe_name,
    )
    print(f"[{pipe_name}] Finished! Plots saved to: {plot_dir}")