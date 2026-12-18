"""
Compare the final TRAINING reconstructions of the L2R, R2L and ALT demean runs.

Reads <run folder>/train_80pct_reconstructed_elev_m.pkl from each run (made with the
in-memory trained models at the end of training, in metres) and the original transects.
All three runs use the same seed, so they share the same training surveys.

Colours: original beach (index < 200) brown, original water (index >= 200) blue,
         L2R fill pink, R2L fill purple, ALT fill yellow.

Disagreement at a gap point = max - min of the three filled values (m), computed where
all three runs filled the point.

Outputs (in --out, default <base>/direction_comparison/):
  summary.txt                      fill counts, pairwise RMS differences, spread statistics
  disagreement_cross_shore.png     mean / 90th-percentile spread vs cross-shore position
  disagreement_by_transect.png     transect x cross-shore map of mean spread + per-transect bars
  disagreement_vs_gap_length.png   spread vs the length of the original gap
  surveys_ranked.csv               every transect/survey ranked by mean spread
  profiles_most_disagree/          MATLAB-style plots of the surveys where the runs differ most
  profiles_most_agree/             ... and where they agree most
  gifs/<transect>.gif              (with --gif) every training survey of a transect, in time order
No TensorFlow needed: runs on a login node.

Usage:
  python compare_directions.py
  python compare_directions.py --top 10 --ylim auto
  python compare_directions.py --runs L2R=/path/a R2L=/path/b ALT=/path/c
  python compare_directions.py --gif transect_y7.3          # GIF for one transect
  python compare_directions.py --gif                        # GIFs for every transect (slower)
"""
import argparse
import logging
import os
import re

import numpy as np
import pandas as pd
from scipy.io import loadmat

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

BASE_DIR = "/rsstu/users/k/kanarde/MasonBEAST"
MAT_PATH = os.path.join(BASE_DIR, "data/DEMs/1702827001820/Transects/alongshore_transects.mat")
RUN_ROOT = os.path.join(BASE_DIR, "data/testingtime1/demean_lowerbeach_dir")
RUN_DIRS = {d: os.path.join(RUN_ROOT, f"dense1820_{d}") for d in ("L2R", "R2L", "ALT")}
RECON_FILE = "train_80pct_reconstructed_elev_m.pkl"

SPLIT_IDX = 200          # beach / water split and start of the MAE region
DXY = 0.2                # m per cross-shore index
FRAME_DT = 0.5           # s per survey
MIN_POINTS = 10          # a survey needs this many gap points filled by all three to be ranked
COLORS = {"L2R": "#FF1493", "R2L": "#7B2CBF", "ALT": "#FFC20A"}
FILL_LW = {"L2R": 5.0, "R2L": 3.4, "ALT": 1.8}   # widest drawn first, so overlapping fills all stay visible
BEACH = (148 / 256, 116 / 256, 27 / 256)
WATER = "b"

# Aptos if available (fonts/ folder next to this script is loaded), otherwise DejaVu Sans
_fd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fonts")
if os.path.isdir(_fd):
    for _f in sorted(os.listdir(_fd)):
        if _f.lower().endswith((".ttf", ".otf")):
            fm.fontManager.addfont(os.path.join(_fd, _f))
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Aptos", "DejaVu Sans"],
                     "mathtext.fontset": "custom", "mathtext.rm": "Aptos", "mathtext.it": "Aptos:italic",
                     "mathtext.bf": "Aptos:bold"})
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)


def y_of(name):
    m = re.search(r"y([-+]?\d+\.?\d*)", str(name))
    return float(m.group(1)) if m else np.nan


def load_full(mat_path):
    raw = loadmat(mat_path)["tran_struct"]
    out = {}
    for elem in raw.ravel():
        out[str(elem["name"].item())] = pd.DataFrame(elem["data"]).apply(pd.to_numeric, errors="coerce").astype(float)
    return out


def gap_lengths(valid):
    """Length of the NaN run each point belongs to (0 for observed points)."""
    out = np.zeros(len(valid), dtype=int)
    d = np.diff(np.r_[0, (~valid).astype(int), 0])
    for s, e in zip(np.where(d == 1)[0], np.where(d == -1)[0]):
        out[s:e] = e - s
    return out


def plot_profile(full_t, recs, t_name, col, spread_val, out_png, ylim):
    obs = full_t[col].to_numpy(dtype=float)
    n = len(obs)
    x = np.arange(n) * DXY
    beach = np.full(n, np.nan); beach[:SPLIT_IDX + 1] = obs[:SPLIT_IDX + 1]
    water = np.full(n, np.nan); water[SPLIT_IDX:] = obs[SPLIT_IDX:]
    fig, ax = plt.subplots(figsize=(10, 3.4))
    ax.plot(x, beach, color=BEACH, lw=3, label="Beach (observed)")
    ax.plot(x, water, color=WATER, lw=3, label="Water (observed)")
    for d, (rows, vals) in recs.items():
        full_rec = obs.copy()
        full_rec[rows] = vals
        filled = np.isnan(obs) & ~np.isnan(full_rec)
        edge = filled | np.r_[filled[1:], False] | np.r_[False, filled[:-1]]
        ax.plot(x, np.where(edge & ~np.isnan(full_rec), full_rec, np.nan), color=COLORS[d],
                lw=FILL_LW.get(d, 2.2), label=f"{d} fill", zorder=3)
    ax.set_xlim(0, 100)
    if ylim is not None:
        ax.set_ylim(*ylim)
    ax.set_title(rf"$yloc$ = {y_of(t_name):g} m, $t$ = {int(col) * FRAME_DT:g} s  |  mean spread {spread_val * 100:.1f} cm",
                 fontsize=17)
    ax.set_xlabel("Cross-Shore (m)", fontsize=16)
    ax.set_ylabel("Elevation (m)", fontsize=16)
    ax.tick_params(direction="in", labelsize=13)
    ax.legend(loc="upper right", fontsize=10, frameon=False, ncol=5)
    fig.savefig(out_png, dpi=200, bbox_inches="tight")
    plt.close(fig)


def make_gif(full_t, rows_lower, recs, names, cols, t_name, out_gif, ylim, fps=2):
    """Animate one transect through the training surveys (time order), MATLAB style.
    recs: (n_runs, n_lower_rows, n_surveys) reconstructed values; rows_lower: their cross-shore rows."""
    from matplotlib.animation import FuncAnimation
    obs_all = full_t[cols].to_numpy(dtype=float)              # (n_rows, n_surveys)
    n = obs_all.shape[0]
    x = np.arange(n) * DXY

    def frame_data(k):
        obs = obs_all[:, k]
        beach = np.full(n, np.nan); beach[:SPLIT_IDX + 1] = obs[:SPLIT_IDX + 1]
        water = np.full(n, np.nan); water[SPLIT_IDX:] = obs[SPLIT_IDX:]
        fills, vals = [], []
        for r in range(len(names)):
            full_rec = obs.copy()
            full_rec[rows_lower] = recs[r, :, k]
            filled = np.isnan(obs) & ~np.isnan(full_rec)
            edge = filled | np.r_[filled[1:], False] | np.r_[False, filled[:-1]]
            fills.append(np.where(edge & ~np.isnan(full_rec), full_rec, np.nan))
            vals.append(np.where(filled, full_rec, np.nan))
        v = np.array(vals)
        common = ~np.isnan(v).any(0)
        spread = (np.nanmax(v[:, common], 0) - np.nanmin(v[:, common], 0)).mean() if common.any() else np.nan
        return beach, water, fills, spread

    fig, ax = plt.subplots(figsize=(10, 3.4))
    lb, = ax.plot([], [], color=BEACH, lw=3, label="Beach (observed)")
    lw_, = ax.plot([], [], color=WATER, lw=3, label="Water (observed)")
    lf = [ax.plot([], [], color=COLORS[d], lw=FILL_LW.get(d, 2.2), label=f"{d} fill", zorder=3)[0] for d in names]
    ax.set_xlim(0, 100)
    if ylim is not None:
        ax.set_ylim(*ylim)
    else:
        v = obs_all[~np.isnan(obs_all)]
        ax.set_ylim(v.min() - 0.1, v.max() + 0.1)
    ax.set_xlabel("Cross-Shore (m)", fontsize=16)
    ax.set_ylabel("Elevation (m)", fontsize=16)
    ax.tick_params(direction="in", labelsize=13)
    ax.legend(loc="upper right", fontsize=10, frameon=False, ncol=5)
    ttl = ax.set_title(rf"$yloc$ = 0 m, $t$ = 0 s  |  spread 0.0 cm", fontsize=17)
    fig.tight_layout()   # GIF frames are not cropped like PNGs, so make room for labels here

    def update(k):
        beach, water, fills, spread = frame_data(k)
        lb.set_data(x, beach); lw_.set_data(x, water)
        for line, f in zip(lf, fills):
            line.set_data(x, f)
        sp = f"spread {spread * 100:.1f} cm" if np.isfinite(spread) else "no common fills"
        ttl.set_text(rf"$yloc$ = {y_of(t_name):g} m, $t$ = {int(cols[k]) * FRAME_DT:g} s  |  {sp}")
        return [lb, lw_, ttl] + lf

    anim = FuncAnimation(fig, update, frames=len(cols), interval=1000 / fps, blit=False)
    anim.save(out_gif, writer="pillow", fps=fps, dpi=100)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", nargs="*", default=None, help="NAME=folder for each run (default: L2R/R2L/ALT run folders)")
    ap.add_argument("--mat", default=MAT_PATH)
    ap.add_argument("--out", default=None)
    ap.add_argument("--top", type=int, default=6, help="profiles to plot for most-disagree and most-agree")
    ap.add_argument("--ylim", nargs="*", default=["1", "4.5"], help="two numbers or 'auto'")
    ap.add_argument("--gif", nargs="*", default=None,
                    help="make a GIF per transect: give transect names, or no names for every transect")
    ap.add_argument("--fps", type=float, default=2.0, help="GIF frames per second (default 2, as in MATLAB)")
    args = ap.parse_args()
    runs = dict(r.split("=", 1) for r in args.runs) if args.runs else RUN_DIRS
    ylim = None if args.ylim[0].lower() == "auto" else (float(args.ylim[0]), float(args.ylim[1]))
    out = args.out or os.path.join(os.path.dirname(os.path.normpath(list(runs.values())[0])), "direction_comparison")
    os.makedirs(out, exist_ok=True)

    recon = {}
    for d, folder in runs.items():
        p = os.path.join(folder, RECON_FILE)
        if not os.path.exists(p):
            raise SystemExit(f"{d}: {p} not found (has that training run finished?)")
        recon[d] = pd.read_pickle(p)
        print(f"{d}: {p}  shape={recon[d].shape}")
    names = list(recon)
    idx = recon[names[0]].index
    cols = list(recon[names[0]].columns)
    for d in names[1:]:
        idx = idx.intersection(recon[d].index)
        cols = [c for c in cols if c in set(recon[d].columns)]
    recon = {d: r.loc[idx, cols] for d, r in recon.items()}
    print(f"Comparing {len(idx)} rows x {len(cols)} training surveys")

    full = load_full(args.mat)
    # original lower beach aligned with the reconstructions
    orig = np.full((len(idx), len(cols)), np.nan)
    tnames = idx.get_level_values(0).to_numpy()
    xs = idx.get_level_values(1).to_numpy().astype(int)
    for t in pd.unique(tnames):
        rows = np.where(tnames == t)[0]
        orig[rows] = full[str(t)].loc[xs[rows], cols].to_numpy(dtype=float)

    gap = np.isnan(orig)
    R = np.stack([recon[d].to_numpy(dtype=float) for d in names])          # (n_runs, rows, surveys)
    filled = gap[None] & ~np.isnan(R)
    all_filled = filled.all(0)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            spread = np.where(all_filled, np.nanmax(R, 0) - np.nanmin(R, 0), np.nan)
    glen = np.zeros_like(orig, dtype=int)
    for t in pd.unique(tnames):
        rows = np.where(tnames == t)[0]
        for c in range(len(cols)):
            glen[rows, c] = gap_lengths(~np.isnan(orig[rows, c]))

    # ---- summary
    lines = [f"Runs: {', '.join(names)} | rows {len(idx)} | training surveys {len(cols)}",
             f"Gap points in the original lower beach: {int(gap.sum())}"]
    for k, d in enumerate(names):
        lines.append(f"  filled by {d}: {int(filled[k].sum())}")
    lines.append(f"  filled by all three: {int(all_filled.sum())}")
    lines.append("Pairwise RMS difference at points filled by both (m):")
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            both = filled[i] & filled[j]
            rms = np.sqrt(np.mean((R[i][both] - R[j][both]) ** 2)) if both.any() else np.nan
            lines.append(f"  {names[i]} vs {names[j]}: {rms:.4f} m  ({int(both.sum())} points)")
    sv = spread[all_filled]
    if sv.size:
        lines.append(f"Spread (max - min of the three) at points filled by all three: mean {sv.mean():.4f} m, "
                     f"median {np.median(sv):.4f} m, 90th pct {np.percentile(sv, 90):.4f} m, max {sv.max():.4f} m")
    open(os.path.join(out, "summary.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    if not sv.size:
        raise SystemExit("No gap points were filled by all three runs; nothing to compare.")

    # ---- disagreement vs cross-shore position
    cs_vals = np.unique(xs)
    mean_cs = np.array([np.nanmean(spread[xs == c]) if all_filled[xs == c].any() else np.nan for c in cs_vals])
    p90_cs = np.array([np.nanpercentile(spread[xs == c], 90) if all_filled[xs == c].any() else np.nan for c in cs_vals])
    n_cs = np.array([all_filled[xs == c].sum() for c in cs_vals])
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 6), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    a1.plot(cs_vals * DXY, mean_cs * 100, color="k", lw=2, label="Mean spread")
    a1.plot(cs_vals * DXY, p90_cs * 100, color="0.5", lw=1.5, ls="--", label="90th percentile")
    a1.set_ylabel("Spread between runs (cm)", fontsize=13)
    a1.set_title("Where L2R, R2L and ALT disagree along the profile", fontsize=15)
    a1.legend(frameon=False); a1.grid(True, ls=":", alpha=0.6)
    a2.bar(cs_vals * DXY, n_cs, width=DXY, color="0.6")
    a2.set_ylabel("Points compared", fontsize=12); a2.set_xlabel("Cross-Shore (m)", fontsize=13)
    a2.grid(True, ls=":", alpha=0.6)
    fig.tight_layout(); fig.savefig(os.path.join(out, "disagreement_cross_shore.png"), dpi=200); plt.close(fig)

    # ---- transect x cross-shore map + per-transect ranking
    tlist = sorted(pd.unique(tnames), key=y_of, reverse=True)
    M = np.full((len(tlist), len(cs_vals)), np.nan)
    tmean = []
    for i, t in enumerate(tlist):
        rt = tnames == t
        for j, c in enumerate(cs_vals):
            m = rt & (xs == c)
            if all_filled[m].any():
                M[i, j] = np.nanmean(spread[m])
        tmean.append(np.nanmean(spread[rt]) if all_filled[rt].any() else np.nan)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(15, max(5, 0.22 * len(tlist) + 2)),
                                 gridspec_kw={"width_ratios": [4, 1]}, sharey=True)
    vmax = np.nanpercentile(M, 98) * 100 if np.isfinite(M).any() else 1
    im = a1.imshow(M * 100, aspect="auto", cmap="magma_r", vmin=0, vmax=vmax, interpolation="nearest",
                   extent=[cs_vals[0] * DXY, cs_vals[-1] * DXY, len(tlist) - 0.5, -0.5])
    a1.set_yticks(range(len(tlist))); a1.set_yticklabels(tlist, fontsize=8)
    a1.set_xlabel("Cross-Shore (m)", fontsize=13); a1.set_title("Mean spread between runs (cm); blank = no common fills", fontsize=13)
    fig.colorbar(im, ax=a1, pad=0.01, label="cm")
    a2.barh(range(len(tlist)), np.array(tmean) * 100, color="0.4")
    a2.set_xlabel("Mean spread (cm)", fontsize=12); a2.set_title("By transect", fontsize=13)
    a2.grid(True, axis="x", ls=":", alpha=0.6)
    fig.tight_layout(); fig.savefig(os.path.join(out, "disagreement_by_transect.png"), dpi=200); plt.close(fig)

    # ---- spread vs gap length
    gl = glen[all_filled]
    fig, ax = plt.subplots(figsize=(9, 4.5))
    bins = np.unique(np.r_[1, np.percentile(gl, np.linspace(0, 100, 11)).astype(int), gl.max() + 1])
    centers, means, p90 = [], [], []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (gl >= lo) & (gl < hi)
        if m.any():
            centers.append((lo + hi - 1) / 2 * DXY); means.append(sv[m].mean() * 100); p90.append(np.percentile(sv[m], 90) * 100)
    ax.plot(centers, means, "o-", color="k", label="Mean spread")
    ax.plot(centers, p90, "s--", color="0.5", label="90th percentile")
    ax.set_xlabel("Length of the original gap (m)", fontsize=13); ax.set_ylabel("Spread between runs (cm)", fontsize=13)
    ax.set_title("Disagreement vs gap length", fontsize=15); ax.grid(True, ls=":", alpha=0.6); ax.legend(frameon=False)
    fig.tight_layout(); fig.savefig(os.path.join(out, "disagreement_vs_gap_length.png"), dpi=200); plt.close(fig)

    # ---- rank surveys and plot the extremes
    rec_rows = []
    for t in pd.unique(tnames):
        rt = np.where(tnames == t)[0]
        for c_i, c in enumerate(cols):
            m = all_filled[rt, c_i]
            if m.sum() >= MIN_POINTS:
                s = spread[rt, c_i][m]
                rec_rows.append({"transect": t, "survey": c, "t_s": int(c) * FRAME_DT, "points": int(m.sum()),
                                 "mean_spread_m": s.mean(), "max_spread_m": s.max()})
    ranked = pd.DataFrame(rec_rows).sort_values("mean_spread_m", ascending=False)
    ranked.to_csv(os.path.join(out, "surveys_ranked.csv"), index=False)
    print(f"Ranked {len(ranked)} transect/surveys with >= {MIN_POINTS} common fills -> surveys_ranked.csv")
    for label, sel in (("most_disagree", ranked.head(args.top)), ("most_agree", ranked.tail(args.top)[::-1])):
        d_out = os.path.join(out, f"profiles_{label}")
        os.makedirs(d_out, exist_ok=True)
        for _, r in sel.iterrows():
            t, c = r["transect"], r["survey"]
            rt = np.where(tnames == t)[0]
            c_i = cols.index(c)
            recs = {d: (xs[rt], R[k][rt, c_i]) for k, d in enumerate(names)}
            plot_profile(full[str(t)], recs, t, c, r["mean_spread_m"],
                         os.path.join(d_out, f"{t}_t{int(c) * FRAME_DT:g}s.png"), ylim)
    if args.gif is not None:
        all_t = sorted(pd.unique(tnames), key=y_of, reverse=True)
        want = [t for t in all_t if (not args.gif) or str(t) in set(args.gif)]
        missing = set(args.gif or []) - {str(t) for t in want}
        if missing:
            print(f"Not in the comparison (skipped): {sorted(missing)}")
        g_out = os.path.join(out, "gifs")
        os.makedirs(g_out, exist_ok=True)
        for t in want:
            rt = np.where(tnames == t)[0]
            make_gif(full[str(t)], xs[rt], R[:, rt, :], names, cols, t,
                     os.path.join(g_out, f"{t}.gif"), ylim, fps=args.fps)
            print(f"  GIF: {os.path.join(g_out, str(t) + '.gif')} ({len(cols)} frames)")
    print(f"Done. Figures in {out}")


if __name__ == "__main__":
    main()