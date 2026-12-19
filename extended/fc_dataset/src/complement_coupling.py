"""Coupling heterogeneity relative to the decoded group's OWN gain (needed for the complement reference).

For each group: split its units into random halves H1, H2 (10 splits); g_hat from H2, coupling beta_i for i in H1
(split-trial corrected CV, attenuation-corrected mean), and vice versa.  Same estimator as the calcium analysis
(rumyantsev_reanalysis.py).  Same trial / unit selection as run_scaling.py (state, contrast, thinning).
Usage: python src/complement_coupling.py <session.nwb>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, VISUAL, Session, coupling_cv_split, gain_estimate, gain_variance_split
from run_scaling import RUN_CMS, STILL_CMS

ROOT = Path(__file__).resolve().parents[1]


def main():
    nwb = sys.argv[1]
    S = Session(nwb)
    sid = Path(nwb).stem.split("_")[-1]
    st0 = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    rows = []
    configs = [(c, s, 1.0) for c in (0.8, 0.1) for s in ("all", "still")] + [(0.8, "all", p) for p in (0.3, 0.1, 0.05)]
    for contrast, state, thin in configs:
        st = st0[np.isclose(st0.contrast, contrast)].reset_index(drop=True)
        spd = S.trial_speed(st.start.to_numpy(), st.stop.to_numpy())
        keep_t = spd < STILL_CMS if state == "still" else np.ones(len(st), bool)
        st = st[keep_t].reset_index(drop=True)
        lab = st.orientation.to_numpy()
        if min(int((lab == d).sum()) for d in np.unique(lab)) < 25:
            continue
        X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), 0.0, 2.0)
        keep = X.mean(0) >= 1.0
        U, X = S.units[keep].reset_index(drop=True), X[:, keep]
        if thin < 1.0:
            X = np.random.default_rng(1).binomial(X.astype(np.int64), thin).astype(float)
        U["area"] = U.area.fillna("none")
        groups = {a: (U.area == a).to_numpy() for a in VISUAL if (U.area == a).sum() >= 20}
        if U.area.isin(CORTEX).sum() >= 20:
            groups["CTX"] = U.area.isin(CORTEX).to_numpy()
        rng = np.random.default_rng(0)
        for gname, P in groups.items():
            idx = np.flatnonzero(P)
            bs, cvs = [], []
            for _ in range(10):
                p = rng.permutation(idx)
                h1, h2 = p[: len(p) // 2], p[len(p) // 2:]
                for dec, ref in ((h1, h2), (h2, h1)):
                    g = gain_estimate(X[:, ref], lab)
                    s2, vd = gain_variance_split(X[:, ref], lab, rng, nsplit=4)
                    mb, cvb, _ = coupling_cv_split(X[:, dec], g, lab)
                    bs.append(mb * (s2 + vd) / s2 if s2 > 0 else np.nan)
                    cvs.append(cvb)
            tag = "complement" + ("" if thin >= 1.0 else f"_thin{thin:g}")
            rows.append(dict(session=sid, state=state, contrast=contrast, ref=tag, group=gname, n_units=len(idx),
                             b_half=np.nanmean(bs), cv_half=np.nanmedian(cvs)))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT / "results" / "scaling" / f"{sid}_complement_coupling.csv", index=False)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
