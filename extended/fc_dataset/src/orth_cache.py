"""Cache spike counts for the orthogonality study (no analysis, no results).

For one Allen functional-connectivity session: drifting_gratings_75_repeats, contrast 0.8, 8 directions.
Saves trials x units spike counts for the windows 0-2 s (primary) and 0-1.11 s (secondary), the direction
labels and the unit areas to data/interim/orth_<session>.npz (git-ignored). Prints inclusion counts only.
Usage: python src/orth_cache.py data/raw/allen_fc/session_<id>.nwb
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session

ROOT = Path(__file__).resolve().parents[1]
WINDOWS = {"w0_2": (0.0, 2.0), "w0_111": (0.0, 1.11)}


def main(nwb):
    S = Session(nwb)
    sid = Path(nwb).stem.split("_")[-1]
    st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
    lab = st.orientation.to_numpy()
    rows = S.units.row.to_numpy()
    area = S.units.area.fillna("none").to_numpy().astype(str)
    out = {"lab": lab, "area": area, "unit_id": S.units.id.to_numpy()}
    for k, (t0, t1) in WINDOWS.items():
        out[k] = S.counts(rows, st.start.to_numpy(), t0, t1).astype(np.float32)
    (ROOT / "data" / "interim").mkdir(parents=True, exist_ok=True)
    np.savez_compressed(ROOT / "data" / "interim" / f"orth_{sid}.npz", **out)
    X = out["w0_2"]
    keep = X.mean(0) >= 0.5 * 2.0
    ctx = np.isin(area, CORTEX) & keep
    visp = (area == "VISp") & keep
    ref = ~np.isin(area, CORTEX + ["LGd", "LP"]) & keep
    dirs, cnt = np.unique(lab, return_counts=True)
    print(f"{sid}: trials/direction {dict(zip(dirs.astype(int), cnt))}; units >=0.5 Hz (0-2 s): "
          f"CTX {ctx.sum()}, VISp {visp.sum()}, non-visual reference {ref.sum()}")


if __name__ == "__main__":
    main(sys.argv[1])
