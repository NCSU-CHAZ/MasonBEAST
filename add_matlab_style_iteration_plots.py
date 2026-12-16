"""
Patch for the MAE training scripts (per-window, demean, globalnorm):

  1. The per-iteration reconstruction videos use transect y = 7.3 (instead of the first transect).
  2. After every training iteration, a MATLAB-style cross-shore plot of that transect is saved:
       brown = beach surface: 5-min moving minimum over time, then 5-min moving mean
               (same as the MATLAB script; computed from the full time series of the transect)
       blue  = observed water surface, cross-shore >= 14 m (as in MATLAB)
       pink  = points the MAE has filled (this or earlier iterations)
     10 x 3 in figure, line width 3, x in metres, Times New Roman, "yloc = 7.3 m, t = .. s" title.
     Output per iteration, in <savepath>/matlab_style_<transect>/ :
       iterationN_w<window>.gif        all training surveys, 2 frames/s (like the MATLAB video)
       iterationN_w<window>_t<s>s.png  the training survey with the most MAE-filled points

Only the files named are changed (default: every MAE_HPC_L2R*.py training script here).
Safe to run more than once. Each changed file is backed up first as <name>.bak_mstyle.

Usage:
  python add_matlab_style_iteration_plots.py
  python add_matlab_style_iteration_plots.py MAE_HPC_L2R_normperwindow.py
"""
import glob
import os
import re
import shutil
import sys

TARGETS = sys.argv[1:] or sorted(
    f for f in glob.glob("MAE_HPC_L2R*.py") if not f.endswith((".bak_ctx", ".bak_mstyle")))

FUNC = r'''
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

'''

OLD_PICK = "sample_transect_id = reconstructed_df.index.get_level_values(0).unique()[0]"
NEW_PICK = "sample_transect_id = pick_sample_transect(reconstructed_df.index.get_level_values(0).unique())"

changed = 0
for path in TARGETS:
    if not os.path.exists(path):
        print(f"{path}: not found, skipped")
        continue
    s = open(path).read()
    if "plot_iteration_matlab_style" in s:
        print(f"{path}: already patched, skipped")
        continue
    if s.count(OLD_PICK) != 1 or s.count("\ndef train_MAE(") != 1:
        print(f"{path}: video block or train_MAE not in the expected form, NOT changed")
        continue

    # the expression that puts this script's reconstruction in metres (from its with-dune video call)
    m = re.search(r"recon_df=(.+?)\.xs\(sample_transect_id\),", s)
    # the end of the second (lower-beach) video call
    m2 = re.search(r"filename_prefix=f'tran_\{sample_transect_id\}_[a-z_]+'\n\s*\)\n", s)
    m2b = None
    if m2:
        # second occurrence = lower-beach video; we insert after the last one in the block
        all_ends = list(re.finditer(r"filename_prefix=f'tran_\{sample_transect_id\}_[a-z_]+'\n\s*\)\n", s))
        m2b = all_ends[-1]
    if not m or not m2b:
        print(f"{path}: could not find the per-iteration video calls, NOT changed")
        continue
    recon_m_expr = m.group(1)
    call = (f"            plot_iteration_matlab_style(\n"
            f"                ds_full=ds_full, recon_m={recon_m_expr}, transect_id=sample_transect_id,\n"
            f"                train_cols=train_cols, iteration=iteration,\n"
            f"                window_size=current_window_size, savepath=savepath\n"
            f"            )\n")

    s = s[:m2b.end()] + call + s[m2b.end():]
    s = s.replace(OLD_PICK, NEW_PICK)
    s = s.replace("\ndef train_MAE(", FUNC + "\ndef train_MAE(", 1)

    shutil.copy2(path, path + ".bak_mstyle")
    open(path, "w").write(s)
    changed += 1
    print(f"{path}: transect 7.3 + MATLAB-style plots added (reconstruction in m: {recon_m_expr})")

if not TARGETS:
    print("No MAE_HPC_L2R*.py scripts found here. Run this from your scripts folder.")
elif changed:
    print("Done. Backups saved as *.bak_mstyle")