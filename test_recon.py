import os
import re
import glob
import math
import pickle
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # Safe for headless HPC execution
import matplotlib.pyplot as plt
import tensorflow as tf

# Import reconstruction & normalization helpers from your pipeline script
# Change to MAE_HPC_R2L or MAE_HPC_ALT depending on which model you are evaluating
import MAE_HPC_L2R as mae_pipe

# -------------------------------------------------------------------------
# 1. Configuration
# -------------------------------------------------------------------------
PIPELINE = "dense1820"  # Options: "L2R", "R2L", "ALT"
FINAL_WINDOW_SIZE = 175  # Window size at iteration 10 (10 -> 20 -> ... -> 100)
STRIDE = 5

MODEL_DIR = f"data/trained_models/testing_standardization/{PIPELINE}_linearactivation"
DATA_DIR = f"data/testingtime1/testing_standardization/{PIPELINE}_linearactivation"
OUTPUT_DIR = os.path.join(DATA_DIR, "post_iter10_test_predictions")
PLOT_DIR = os.path.join(OUTPUT_DIR, "cross_shore_plots")
os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(PLOT_DIR, exist_ok=True)


# -------------------------------------------------------------------------
# 2. Transect Prediction, Alongshore Sorting & Plotting Functions
# -------------------------------------------------------------------------
def predict_transect(model, transect_df, window_size, stride=5):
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
    transect_name, orig_df, recon_df, save_dir, pipeline_label="L2R"
):
    """
    Plot all held-out test surveys for a single transect, showing:
      - Original observed cross-shore profile (black line/markers)
      - Reconstructed profile (blue line)
      - Newly gap-filled segments highlighted in red
    """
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

        # Plot full reconstructed curve first, then overlay observed points and filled segments
        ax.plot(x_idx, y_recon, color="#1f77b4", lw=1.2, alpha=0.85, label="Reconstructed")
        ax.plot(x_idx, y_orig, color="black", lw=1.4, label="Observed")

        if np.any(filled_mask):
            # Isolate filled points (with 1-point neighbor padding for continuous line segments)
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

    # Hide unused trailing subplots
    for empty_ax in axes[n_surveys:]:
        empty_ax.set_visible(False)

    fig.suptitle(
        f"{transect_name} — Held-Out 10% Test Cross-Shore Reconstructions ({pipeline_label} Iter 10)",
        fontsize=13,
        fontweight="bold",
        y=1.005,
    )
    fig.supxlabel("Cross-Shore Index", fontsize=11)
    fig.supylabel("Elevation (Normalized / Demeaned)", fontsize=11)
    plt.tight_layout()

    out_png = os.path.join(save_dir, f"{transect_name}_test_cross_shore.png")
    plt.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_alongshore_survey_overview(
    sorted_orig, sorted_recon, survey_col, save_path, pipeline_label="L2R"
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
    fig.supylabel("Elevation (Normalized / Demeaned)", fontsize=11)
    plt.tight_layout()
    plt.savefig(save_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


# -------------------------------------------------------------------------
# 3. Load Iteration 10 Trained Model
# -------------------------------------------------------------------------
candidate_models = sorted(
    glob.glob(os.path.join(MODEL_DIR, "*iteration10*.keras"))
    + glob.glob(os.path.join(MODEL_DIR, "*iteration10*.h5"))
    + glob.glob(os.path.join(MODEL_DIR, f"*size_{FINAL_WINDOW_SIZE}*.keras"))
    + glob.glob(os.path.join(MODEL_DIR, f"*size_{FINAL_WINDOW_SIZE}*.h5"))
)
if not candidate_models:
    raise FileNotFoundError(
        f"No Iteration 10 model found in {MODEL_DIR}. Check saved filenames with `ls -lh {MODEL_DIR}`."
    )

model_path = candidate_models[-1]
print(f"Loading trained model: {model_path}")

custom_objects = {
    name: obj
    for name, obj in vars(mae_pipe).items()
    if isinstance(obj, type) and issubclass(obj, tf.keras.layers.Layer)
}
trained_model = tf.keras.models.load_model(
    model_path, custom_objects=custom_objects, compile=False
)


# -------------------------------------------------------------------------
# 4. Load Held-Out 10% Test Set & Sort Alongshore
# -------------------------------------------------------------------------
test_pkl_path = os.path.join(DATA_DIR, "test_10pct_reconstructed.pkl")
with open(test_pkl_path, "rb") as f:
    test_payload = pickle.load(f)

if isinstance(test_payload, dict) and "test_input_norm" in test_payload:
    test_df_norm = test_payload["test_input_norm"]
elif isinstance(test_payload, dict) and "orig_norm" in test_payload:
    test_df_norm = test_payload["orig_norm"]
else:
    raise KeyError(
        f"Inspect keys of {test_pkl_path} ({list(test_payload.keys()) if isinstance(test_payload, dict) else type(test_payload)}) "
        "to point `test_df_norm` to the un-filled normalized 10% test DataFrame."
    )

alongshore_transects = {
    transect_name: group.droplevel("transect_name")
    for transect_name, group in test_df_norm.groupby(level="transect_name")
}
print(f"{len(alongshore_transects)} transects in alongshore_transects")

sorted_alongshore_keys = sorted(alongshore_transects.keys(), key=extract_y_loc)
sorted_alongshore = {k: alongshore_transects[k] for k in sorted_alongshore_keys}


# -------------------------------------------------------------------------
# 5. Predict Gaps Per Transect & Generate Cross-Shore Plots
# -------------------------------------------------------------------------
reconstructed_transects = {}

for transect_name, transect_df in sorted_alongshore.items():
    print(f"Predicting & plotting {transect_name} (shape={transect_df.shape})...")
    if not isinstance(transect_df.index, pd.MultiIndex):
        wrapped_df = pd.concat({transect_name: transect_df}, names=["transect_name"])
        recon_wrapped = predict_transect(
            model=trained_model,
            transect_df=wrapped_df,
            window_size=FINAL_WINDOW_SIZE,
            stride=STRIDE,
        )
        recon_transect = recon_wrapped.droplevel("transect_name")
    else:
        recon_transect = predict_transect(
            model=trained_model,
            transect_df=transect_df,
            window_size=FINAL_WINDOW_SIZE,
            stride=STRIDE,
        )

    reconstructed_transects[transect_name] = recon_transect
    recon_transect.to_csv(os.path.join(OUTPUT_DIR, f"{transect_name}_test_pred.csv"))

    # Generate multi-survey cross-shore plot for this transect
    plot_transect_reconstructions(
        transect_name=transect_name,
        orig_df=transect_df,
        recon_df=recon_transect,
        save_dir=PLOT_DIR,
        pipeline_label=PIPELINE,
    )

# Reassemble full MultiIndex DataFrame in sorted alongshore order
full_test_reconstructed = pd.concat(reconstructed_transects, names=["transect_name"])
full_test_reconstructed.to_pickle(
    os.path.join(OUTPUT_DIR, "test_10pct_iter10_reconstructed.pkl")
)

# Generate alongshore overview for the test survey with the most newly filled points
filled_counts = (
    np.isnan(test_df_norm.loc[sorted_alongshore_keys])
    & (~np.isnan(full_test_reconstructed))
).sum(axis=0)
most_filled_survey = filled_counts.idxmax()
overview_path = os.path.join(
    PLOT_DIR, f"alongshore_overview_{most_filled_survey}.png"
)
plot_alongshore_survey_overview(
    sorted_orig=sorted_alongshore,
    sorted_recon=reconstructed_transects,
    survey_col=most_filled_survey,
    save_path=overview_path,
    pipeline_label=PIPELINE,
)

print(f"Done! Saved CSVs/PKL to {OUTPUT_DIR} and PNG plots to {PLOT_DIR}")