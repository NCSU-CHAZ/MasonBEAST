"""
Plot the MAE test-set reconstructions in the same style as the MATLAB cross-shore
timestep plots: 10 x 3 in figure, thick lines, x in metres, Times New Roman text,
title "yloc = <y> m, t = <t> s".

  blue = observed survey (what the MAE was given)
  pink = points the MAE filled (gaps in the observed survey)

Reads the output of test_recon_demean.py (or test_recon.py / test_recon_globalnorm.py):
  <RESULTS_DIR>/test_predictions_model_chain/test_10pct_L2R_reconstructed_elev_m.pkl
and the original transects from the .mat file. Needs no TensorFlow, so it runs fine on a
login node or in a small CPU job.

Usage (defaults are set below):
  python plot_test_matlab_style.py
  python plot_test_matlab_style.py --transects transect_y7.3
  python plot_test_matlab_style.py --results-dir /path/to/.../dense1820_L2R/ctx25
"""
import argparse
import json
import logging
import os
import re

import numpy as np
import pandas as pd
from scipy.io import loadmat

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# -------------------------------------------------------------------------
# Defaults
# -------------------------------------------------------------------------
BASE_DIR = "/rsstu/users/k/kanarde/MasonBEAST"
MAT_PATH = os.path.join(BASE_DIR, "data/DEMs/1702827001820/Transects/alongshore_transects.mat")
RESULTS_DIR = os.path.join(BASE_DIR, "data/testingtime1/demean_lowerbeach/dense1820_L2R")

DXY = 0.2              # m per cross-shore index (MATLAB gridX = 0:0.2:110)
FRAME_DT = 0.5         # s per survey timestep
DUNE_CUTOFF_IDX = 200  # MAE works on cross-shore index >= 200 (x >= 40 m)
XLIM = (0, 100)        # as in the MATLAB timestep plots
YLIM = (1, 4.5)        # as in the MATLAB plots; use --ylim auto to let it fit the data
LW = 3
BLUE = "b"
PINK = "#FF1493"
FTSZ_TITLE = 20
FTSZ_LABEL = 18

# Times New Roman if installed; otherwise the closest Times-style serif available
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Aptos", "DejaVu Sans"], "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "Nimbus Roman No9 L",
                   "Liberation Serif", "STIXGeneral", "DejaVu Serif"],
    "mathtext.fontset": "custom", "mathtext.rm": "Aptos", "mathtext.it": "Aptos:italic", "mathtext.bf": "Aptos:bold",   # Times-like italics for $yloc$ and $t$
})
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR); [__import__("matplotlib.font_manager", fromlist=["fontManager"]).fontManager.addfont(os.path.join(_fd, _f)) for _fd in [os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")] if os.path.isdir(_fd) for _f in sorted(os.listdir(_fd)) if _f.lower().endswith((".ttf", ".otf"))]


def load_full_transects(mat_path):
    """All transects, all cross-shore rows (dune included), raw elevation in m."""
    raw = loadmat(mat_path)["tran_struct"]
    out = {}
    for elem in raw.ravel():
        name = str(elem["name"].item())
        df = pd.DataFrame(elem["data"]).apply(pd.to_numeric, errors="coerce").astype(float)
        out[name] = df
    return out


def y_of(name):
    m = re.search(r"y([-+]?\d+\.?\d*)", str(name))
    return float(m.group(1)) if m else np.nan


def find_recon_pickle(results_dir):
    d = os.path.join(results_dir, "test_predictions_model_chain")
    import glob
    for pattern in ("test_10pct_*_reconstructed_elev_m.pkl",   # demean / globalnorm: metres (L2R, R2L, ALT)
                    "test_10pct_*_reconstructed.pkl"):         # per-window run: already metres
        hits = sorted(glob.glob(os.path.join(d, pattern)))
        if hits:
            return hits[0]
    raise FileNotFoundError(
        f"No test reconstruction found in {d}.\n"
        "Run the matching test_recon script first (e.g. test_recon_demean.py).")


def plot_one(x, y_obs, y_rec, yloc, t_sec, out_png, xlim, ylim):
    filled = np.isnan(y_obs) & ~np.isnan(y_rec)
    # pink line: the filled points plus the observed point on each side, so it joins the blue line
    edge = filled | np.r_[filled[1:], False] | np.r_[False, filled[:-1]]
    y_pink = np.where(edge & ~np.isnan(y_rec), y_rec, np.nan)

    fig, ax = plt.subplots(figsize=(10, 3))
    fig.patch.set_facecolor("w")
    ax.plot(x, y_obs, color=BLUE, lw=LW, label="Observed (MAE input)", zorder=2)
    ax.plot(x, y_pink, color=PINK, lw=LW, label="MAE fill", zorder=3)
    ax.axvline(DUNE_CUTOFF_IDX * DXY, color="0.5", ls=":", lw=1.2, zorder=1)

    ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_title(rf"$yloc$ = {yloc:g} m, $t$ = {t_sec:g} s", fontsize=FTSZ_TITLE)
    ax.set_xlabel("Cross-Shore (m)", fontsize=FTSZ_LABEL)
    ax.set_ylabel("Elevation (m)", fontsize=FTSZ_LABEL)
    ax.tick_params(direction="in", labelsize=14)
    for s in ax.spines.values():
        s.set_linewidth(1.0)
    ax.legend(loc="upper right", fontsize=12, frameon=False)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return int(filled.sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results-dir", default=RESULTS_DIR,
                    help="run folder that contains test_predictions_model_chain/")
    ap.add_argument("--mat", default=MAT_PATH)
    ap.add_argument("--transects", nargs="*", default=None,
                    help="names like transect_y7.3 (default: every test transect)")
    ap.add_argument("--ylim", nargs="*", default=None,
                    help="two numbers, or 'auto' (default: 0 4.5 like MATLAB)")
    args = ap.parse_args()

    ylim = YLIM
    if args.ylim:
        ylim = None if args.ylim[0].lower() == "auto" else (float(args.ylim[0]), float(args.ylim[1]))

    recon_path = find_recon_pickle(args.results_dir)
    recon = pd.read_pickle(recon_path)          # index (Transect, CrossShore >= 200), columns = test surveys
    print(f"Reconstruction: {recon_path}  shape={recon.shape}")
    full = load_full_transects(args.mat)

    transects = list(recon.index.get_level_values("Transect").unique())
    if args.transects:
        wanted = set(args.transects)
        transects = [t for t in transects if str(t) in wanted]
        if not transects:
            raise SystemExit(f"None of {args.transects} are in the test reconstruction.")
    transects = sorted(transects, key=y_of)

    out_root = os.path.join(os.path.dirname(recon_path), "cross_shore_matlab_style")
    total = 0
    for t_name in transects:
        obs_full = full[str(t_name)]                 # rows 0..550, all surveys
        rec_lower = recon.xs(t_name)                 # rows 200..550, test surveys
        n_rows = obs_full.shape[0]
        x = np.arange(n_rows) * DXY
        out_dir = os.path.join(out_root, str(t_name))
        os.makedirs(out_dir, exist_ok=True)

        for col in rec_lower.columns:
            y_obs = obs_full[col].to_numpy(dtype=float) if col in obs_full.columns \
                else obs_full.iloc[:, int(col)].to_numpy(dtype=float)
            y_rec = y_obs.copy()
            rows = rec_lower.index.to_numpy().astype(int)
            y_rec[rows] = rec_lower[col].to_numpy(dtype=float)
            # gaps the MAE left unfilled stay NaN in both, so they show as breaks
            t_sec = int(col) * FRAME_DT
            n = plot_one(x, y_obs, y_rec, y_of(t_name), t_sec,
                         os.path.join(out_dir, f"tstep_{int(col)}.png"), XLIM, ylim)
            total += n
        print(f"{t_name}: {len(rec_lower.columns)} test surveys plotted -> {out_dir}")

    print(f"Done. {total} MAE-filled points drawn in pink. Figures in {out_root}")


if __name__ == "__main__":
    main()
