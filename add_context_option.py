"""
Adds a CONTEXT_FRACTION setting to the MAE training scripts you name, and saves that run's
results and models in a SUBFOLDER of the usual output folders, e.g.
    .../globalnorm_lowerbeach/dense1820_L2R/ctx25/
so the original outputs are not overwritten.

CONTEXT_FRACTION = visible context required on EACH side of a gap, as a fraction of the window.
  0.125 -> original behaviour (gaps up to ~75% of the window), saves to the original folders
  0.25  -> gaps up to ~50% of the window (easier task; more iterations to reach big gaps)

Only the files you name are changed (default: the per-window and global-norm scripts).
Matching test_recon*.py scripts are pointed at the same subfolder.
Works on unpatched scripts and on scripts patched by the earlier version of this tool.
Safe to run more than once. Each changed file is backed up first as <name>.bak_ctx.

Usage:
  python add_context_option.py                       # 0.25, default two scripts
  python add_context_option.py 0.25 MAE_HPC_L2R_globalnorm.py MAE_HPC_L2R_normperwindow.py
"""
import glob
import os
import re
import shutil
import sys

args = sys.argv[1:]
FRACTION = 0.25
if args and re.fullmatch(r"[0-9.]+", args[0]):
    FRACTION = float(args.pop(0))
if not 0.05 <= FRACTION <= 0.45:
    sys.exit("CONTEXT_FRACTION must be between 0.05 and 0.45")
TARGETS = args or ["MAE_HPC_L2R_normperwindow.py", "MAE_HPC_L2R_globalnorm.py"]

SETTING = f'''CONTEXT_FRACTION = {FRACTION}   # visible context required on EACH side of a gap, as a fraction
                          # of the window. 0.125 = original (gaps up to ~75% of the window);
                          # 0.25 = gaps up to ~50% of the window (easier task, more iterations).
# Runs with a non-default CONTEXT_FRACTION save into a subfolder (e.g. .../dense1820_L2R/ctx25/)
RUN_SUBDIR = "" if CONTEXT_FRACTION == 0.125 else f"ctx{{int(round(CONTEXT_FRACTION * 100))}}"'''

OLD_CONTEXT = '''def context_for(window_size):
    """Observed points required on EACH side of a gap inside a window.
    The largest gap a window can fill is window_size - 2 * context_for(window_size)."""
    return max(2, int(window_size) // 8)'''

NEW_CONTEXT = SETTING + '''


def context_for(window_size):
    """Observed points required on EACH side of a gap inside a window.
    The largest gap a window can fill is window_size - 2 * context_for(window_size)."""
    return max(2, int(int(window_size) * CONTEXT_FRACTION))'''

SUBDIR_LINES = '''
    # CONTEXT_FRACTION runs save into their own subfolder so the original outputs are kept
    modelsavepath = os.path.join(modelsavepath, RUN_SUBDIR)
    savepath = os.path.join(savepath, RUN_SUBDIR)
'''

RECON_BLOCK = '''

# Read from the CONTEXT_FRACTION subfolder the training script writes to (if any)
for _cfg in PIPELINES.values():
    _sub = getattr(importlib.import_module(_cfg["module"]), "RUN_SUBDIR", "")
    _cfg["model_dir"] = os.path.join(_cfg["model_dir"], _sub)
    _cfg["data_dir"] = os.path.join(_cfg["data_dir"], _sub)
'''


def save(path, text):
    shutil.copy2(path, path + ".bak_ctx")
    with open(path, "w") as f:
        f.write(text)


def patch_training(path):
    s = open(path).read()
    if "RUN_SUBDIR" in s:
        print(f"{path}: already saves to a subfolder, skipped "
              f"(edit CONTEXT_FRACTION near the top to change the value)")
        return "skipped"

    if "CONTEXT_FRACTION" in s:
        # patched by the earlier version: replace its setting block, keep context_for
        s, n = re.subn(r"CONTEXT_FRACTION = [0-9.]+ .*?\nRUN_SUFFIX = [^\n]*", SETTING, s, count=1, flags=re.S)
        if n != 1:
            print(f"{path}: could not find the earlier CONTEXT_FRACTION block, NOT changed")
            return "failed"
        s = s.replace(" + RUN_SUFFIX", "")
    else:
        if s.count(OLD_CONTEXT) != 1:
            print(f"{path}: context_for() not in the expected form, NOT changed")
            return "failed"
        s = s.replace(OLD_CONTEXT, NEW_CONTEXT)

    s, n = re.subn(r'(\n    savepath = os\.path\.join\(base_dir, f"data/testingtime1/\{run_name\}/[^"]*"\)\n)',
                   lambda m: m.group(1) + SUBDIR_LINES, s, count=1)
    if n != 1:
        print(f"{path}: savepath line in __main__ not found, NOT changed")
        return "failed"
    save(path, s)
    sub = "" if FRACTION == 0.125 else f"ctx{int(round(FRACTION * 100))}"
    print(f"{path}: CONTEXT_FRACTION = {FRACTION}; outputs go to the "
          f"{'original folders' if not sub else 'subfolder ' + sub + '/'}")
    return "patched"


def patch_recon(path, module, fix_module_from=None):
    r = open(path).read()
    if fix_module_from:
        r = r.replace(f'"module": "{fix_module_from}"', f'"module": "{module}"')
    r = re.sub(r'(\nRUN_NAME = "[A-Za-z0-9_]+") \+ importlib\.import_module\("[A-Za-z0-9_]+"\)\.RUN_SUFFIX', r"\1", r)
    if "RUN_SUBDIR" in r:
        print(f"  {path}: already reads the subfolder, skipped")
        return
    m = re.search(r"\nPIPELINES = \{.*?\n\}\n", r, flags=re.S)
    if not m:
        print(f"  {path}: PIPELINES block not found, NOT changed")
        return
    r = r[:m.end()] + RECON_BLOCK + r[m.end():]
    save(path, r)
    note = f" (and its import fixed from {fix_module_from} to {module})" if fix_module_from else ""
    print(f"  {path}: now reads the same subfolder{note}")


done_modules = []
for t in TARGETS:
    if not os.path.exists(t):
        print(f"{t}: not found in this folder, skipped")
        continue
    if patch_training(t) in ("patched", "skipped"):
        done_modules.append(t[:-3])

# Point the matching test_recon scripts at the same subfolder
for rf in sorted(glob.glob("test_recon*.py")):
    txt = open(rf).read()
    m = re.search(r'"module": "([A-Za-z0-9_]+)"', txt)
    if not m:
        continue
    mod = m.group(1)
    if mod in done_modules:
        patch_recon(rf, mod)
    elif mod == "MAE_HPC_L2R" and not os.path.exists("MAE_HPC_L2R.py") \
            and "MAE_HPC_L2R_normperwindow" in done_modules:
        # test_recon.py still imports the old name of the renamed per-window script
        patch_recon(rf, "MAE_HPC_L2R_normperwindow", fix_module_from="MAE_HPC_L2R")

if not done_modules:
    print("Nothing patched. Run this from the folder with your MAE scripts, or name them:\n"
          "  python add_context_option.py 0.25 MAE_HPC_L2R_globalnorm.py MAE_HPC_L2R_normperwindow.py")