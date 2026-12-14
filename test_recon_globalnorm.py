"""
Reconstruct the held-out 10% test surveys with the saved model chain (it1 -> itN)
and plot every test survey per transect, lower beach only (CrossShore >= 200).
Version: all lower-beach data is normalized with the global mean/std saved by training
(norm_stats.json) before reconstruction; plots and the *_elev_m.pkl output are in metres.

Uses the exact split saved by train_MAE (data_split.json), so the "test" surveys
are truly the ones held out of training.
"""
import os
import re
import math
import importlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")  # Safe for headless HPC execution
import matplotlib.pyplot as plt

# -------------------------------------------------------------------------
# 1. Configuration
# -------------------------------------------------------------------------
BASE_DIR = "/rsstu/users/k/kanarde/MasonBEAST"
RUN_NAME = "globalnorm_lowerbeach"
MAT_PATH = os.path.join(BASE_DIR, "data/DEMs/1702827001820/Transects/alongshore_transects.mat")
ITERATIONS = 10
STRIDE = 5

# R2L and ALT need the same lower-beach / window-normalization changes before they
# can be added here; their old models expect demeaned full-transect input.
PIPELINES = {
    "L2R": {
        "module": "MAE_HPC_L2R_globalnorm",
        "prefix": "L2R",
        "model_dir": os.path.join(BASE_DIR, f"data/trained_models/{RUN_NAME}/dense1820_L2R"),
        "data_dir": os.path.join(BASE_DIR, f"data/testingtime1/{RUN_NAME}/dense1820_L2R"),
    },
}


def extract_y_loc(name):
    match = re.search(r"y(-?\d+\.?\d*)", str(name))
    return float(match.group(1)) if match else 0.0


# -------------------------------------------------------------------------
# 2. Plotting
# -------------------------------------------------------------------------
def _gap_spans(ax, x_idx, y_orig, y_recon):
    """Shade gaps: light = filled by the model, dark = left unfilled (not bounded / too long)."""
    gap = np.isnan(y_orig)
    if not gap.any():
        return
    d = np.diff(np.concatenate([[0], gap.astype(int), [0]]))
    for s, e in zip(np.where(d == 1)[0], np.where(d == -1)[0] - 1):
        filled = not np.isnan(y_recon[s:e + 1]).any()
        ax.axvspan(x_idx[s] - 0.5, x_idx[e] + 0.5, color="#d62728" if filled else "gray",
                   alpha=0.10 if filled else 0.25, lw=0, zorder=0)


def plot_transect_reconstructions(transect_name, orig_df, recon_df, save_dir, pipeline_label):
    survey_cols = list(orig_df.columns)
    n_surveys = len(survey_cols)
    x_idx = orig_df.index.to_numpy()

    ncols = 4
    nrows = math.ceil(n_surveys / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.5 * ncols, 2.8 * nrows), sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()

    for idx, col in enumerate(survey_cols):
        ax = axes[idx]
        y_orig = orig_df[col].to_numpy(dtype=float)
        y_recon = recon_df[col].to_numpy(dtype=float)
        filled_mask = np.isnan(y_orig) & ~np.isnan(y_recon)
        n_gap = int(np.isnan(y_orig).sum())

        _gap_spans(ax, x_idx, y_orig, y_recon)
        ax.plot(x_idx, y_orig, color="black", lw=1.4, label="Observed")
        if filled_mask.any():
            ax.plot(x_idx, np.where(filled_mask, y_recon, np.nan), color="#d62728", lw=1.8,
                    label="Predicted Gap", zorder=3)

        ax.set_title(f"{col}\n(filled {int(filled_mask.sum())} of {n_gap} missing)", fontsize=8.5)
        ax.grid(True, linestyle=":", alpha=0.5)
        if idx == 0:
            ax.legend(loc="upper right", fontsize=7.5, framealpha=0.9)

    for empty_ax in axes[n_surveys:]:
        empty_ax.set_visible(False)

    fig.suptitle(f"{transect_name} — Held-Out Test Reconstructions, Lower Beach ({pipeline_label} chain)",
                 fontsize=13, fontweight="bold", y=1.005)
    fig.supxlabel("Cross-Shore Index", fontsize=11)
    fig.supylabel("Elevation (m)", fontsize=11)
    plt.tight_layout()
    plt.savefig(os.path.join(save_dir, f"{transect_name}_test_cross_shore.png"), dpi=180, bbox_inches="tight")
    plt.close(fig)


def plot_alongshore_survey_overview(sorted_orig, sorted_recon, survey_col, save_path, pipeline_label):
    transect_names = list(sorted_orig.keys())
    ncols = 4
    nrows = math.ceil(len(transect_names) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(4.5 * ncols, 2.6 * nrows), sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()

    for idx, t_name in enumerate(transect_names):
        ax = axes[idx]
        x_idx = sorted_orig[t_name].index.to_numpy()
        y_orig = sorted_orig[t_name][survey_col].to_numpy(dtype=float)
        y_recon = sorted_recon[t_name][survey_col].to_numpy(dtype=float)
        filled_mask = np.isnan(y_orig) & ~np.isnan(y_recon)

        _gap_spans(ax, x_idx, y_orig, y_recon)
        ax.plot(x_idx, y_orig, color="black", lw=1.3, label="Observed")
        if filled_mask.any():
            ax.plot(x_idx, np.where(filled_mask, y_recon, np.nan), color="#d62728", lw=1.8,
                    label="Predicted Gap", zorder=3)
        ax.set_title(f"{t_name} (filled={int(filled_mask.sum())})", fontsize=8.5)
        ax.grid(True, linestyle=":", alpha=0.5)
        if idx == 0:
            ax.legend(loc="upper right", fontsize=7.5)

    for empty_ax in axes[len(transect_names):]:
        empty_ax.set_visible(False)

    fig.suptitle(f"Alongshore Test Survey Overview ({survey_col}) — {pipeline_label} chain",
                 fontsize=13, fontweight="bold", y=1.005)
    fig.supxlabel("Cross-Shore Index", fontsize=11)
    fig.supylabel("Elevation (m)", fontsize=11)
    plt.tight_layout()
    plt.savefig(save_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


# -------------------------------------------------------------------------
# 3. Run
# -------------------------------------------------------------------------
def main():
    for pipe_name, cfg in PIPELINES.items():
        split_path = os.path.join(cfg["model_dir"], "data_split.json")
        if not os.path.exists(split_path):
            print(f"\n[{pipe_name}] Skipping — no data_split.json at {split_path} (train first).")
            continue

        mae_pipe = importlib.import_module(cfg["module"])
        stats_path = os.path.join(cfg["model_dir"], "norm_stats.json")
        if not os.path.exists(stats_path):
            print(f"\n[{pipe_name}] Skipping — no norm_stats.json at {stats_path} (train first).")
            continue
        norm_stats = mae_pipe.load_norm_stats(stats_path)
        _, ds_lower = mae_pipe.build_datasets(MAT_PATH)
        ds_lower = mae_pipe.normalize(ds_lower, norm_stats)
        _, _, test_cols = mae_pipe.load_split(split_path)
        test_cols = [c for c in ds_lower.columns if c in set(test_cols)]

        selected_transects = [
            t for t in ds_lower.index.get_level_values("Transect").unique()
            if -12.0 <= extract_y_loc(t) <= 16.3
        ]
        test_df = ds_lower.loc[selected_transects, test_cols].copy()
        print(f"\n[{pipe_name}] Held-out test set: {test_df.shape} ({len(test_cols)} surveys)")

        output_dir = os.path.join(cfg["data_dir"], "test_predictions_model_chain")
        plot_dir = os.path.join(output_dir, "cross_shore_plots")
        os.makedirs(plot_dir, exist_ok=True)

        recon_df, fill_stage = mae_pipe.reconstruct_with_model_chain(
            test_df, cfg["model_dir"], iterations=ITERATIONS, stride=STRIDE, prefix=cfg["prefix"]
        )
        recon_df.to_pickle(os.path.join(output_dir, f"test_10pct_{pipe_name}_reconstructed.pkl"))
        fill_stage.to_pickle(os.path.join(output_dir, f"test_10pct_{pipe_name}_fill_stage.pkl"))
        recon_m = mae_pipe.denormalize(recon_df, norm_stats)
        recon_m.to_pickle(os.path.join(output_dir, f"test_10pct_{pipe_name}_reconstructed_elev_m.pkl"))
        test_m = mae_pipe.denormalize(test_df, norm_stats)

        sorted_keys = sorted(selected_transects, key=extract_y_loc)
        # plots in metres
        orig_by_t = {t: test_m.xs(t) for t in sorted_keys}
        recon_by_t = {t: recon_m.xs(t) for t in sorted_keys}

        for t in sorted_keys:
            recon_by_t[t].to_csv(os.path.join(output_dir, f"{t}_test_pred.csv"))
            plot_transect_reconstructions(t, orig_by_t[t], recon_by_t[t], plot_dir, pipe_name)

        filled_counts = (test_df.isna() & recon_df.notna()).sum(axis=0)
        most_filled_survey = filled_counts.idxmax()
        plot_alongshore_survey_overview(
            orig_by_t, recon_by_t, most_filled_survey,
            os.path.join(plot_dir, f"alongshore_overview_{pipe_name}_{most_filled_survey}.png"), pipe_name
        )
        total_missing = int(test_df.isna().sum().sum())
        print(f"[{pipe_name}] Filled {int(filled_counts.sum())} of {total_missing} missing points. "
              f"Plots saved to: {plot_dir}")


if __name__ == "__main__":
    main()
