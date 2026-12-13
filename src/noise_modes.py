"""Rumyantsev Fig. 4 analysis + identification of the largest noise mode.

d'^2 = sum_a (Delta . e_a)^2 / lambda_a          (signal-to-noise per noise eigenmode)
Gain loading vector c (from a gain estimated in OTHER areas only):  c_i = Cov(x_i, g_hat | s) / Var(g_hat | s)
Questions: is e_1 the gain mode (|cos(e_1, c)| ~ 1)?  How much of total noise variance does e_1 carry?
           How much of d'^2 does e_1 carry?  Is e_1 orthogonal to Delta?
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, gain_estimate

NWB = sys.argv[1] if len(sys.argv) > 1 else "data/raw/allen_fc/session_766640955.nwb"
T0, T1 = (0.0, 1.11) if len(sys.argv) < 3 else map(float, sys.argv[2].split(","))
S = Session(NWB)
st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
lab = st.orientation.to_numpy()
spd = S.trial_speed(st.start.to_numpy(), st.stop.to_numpy())
X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), T0, T1)
keep = X.mean(0) >= 0.5 * (T1 - T0)
U, X = S.units[keep].reset_index(drop=True), X[:, keep]
rng = np.random.default_rng(0)
rows = []
for gname in ["VISp", "CTX"]:
    P = U.area.isin(CORTEX).to_numpy() if gname == "CTX" else (U.area == gname).to_numpy()
    ref = ~(U.area.isin(CORTEX + ["LGd", "LP"]).to_numpy())       # gain from NON-visual areas only
    g = gain_estimate(X[:, ref], lab)
    for n in [40, 100]:
        if n > P.sum():
            continue
        for r in range(20):
            cols = rng.choice(np.flatnonzero(P), n, replace=False)
            for a, b in itertools.combinations(np.unique(lab), 2):
                iA, iB = lab == a, lab == b
                A, B = X[iA][:, cols], X[iB][:, cols]
                RA, RB = A - A.mean(0), B - B.mean(0)
                R = np.vstack([RA, RB])
                gr = np.r_[g[iA] - g[iA].mean(), g[iB] - g[iB].mean()]
                Sig = R.T @ R / (len(R) - 2)
                lam, E = np.linalg.eigh(Sig)
                lam, E = lam[::-1], E[:, ::-1]
                D = A.mean(0) - B.mean(0)
                c = R.T @ gr / (gr @ gr)                       # gain loading vector
                grn = np.r_[rng.permutation(gr[:iA.sum()]), rng.permutation(gr[iA.sum():])]   # null: break trial link
                c_null = R.T @ grn
                snr = (E.T @ D) ** 2 / lam
                gain_var_frac = (gr @ gr) * (c @ c) / np.trace(R.T @ R)   # noise variance explained by gain
                rows.append(dict(group=gname, n=n, sep=min(abs(b - a), 360 - abs(b - a)),
                                 lam1_frac=lam[0] / lam.sum(), lam1_over_lam2=lam[0] / lam[1],
                                 cos_e1_gain=abs(E[:, 0] @ c) / np.linalg.norm(c),
                                 cos_e1_gain_null=abs(E[:, 0] @ c_null) / np.linalg.norm(c_null),
                                 cos_e1_mean=abs(E[:, 0] @ (A.mean(0) + B.mean(0))) / np.linalg.norm(A.mean(0) + B.mean(0)),
                                 cos_e1_delta=abs(E[:, 0] @ D) / np.linalg.norm(D),
                                 snr1_frac=snr[0] / snr.sum(), top_snr_mode=int(np.argmax(snr[:10]) + 1),
                                 gain_var_frac=gain_var_frac,
                                 r_g_speed=np.corrcoef(g[iA | iB], np.log1p(np.clip(spd[iA | iB], 0, None)))[0, 1]))
df = pd.DataFrame(rows)
sid = Path(NWB).stem.split("_")[-1]
df.assign(session=sid).to_csv(Path(__file__).resolve().parents[1] / "results" / f"{sid}_noise_modes.csv", index=False)
print(f"window {T0}-{T1}s; gain reference = {ref.sum()} non-visual units (hippocampus, midbrain, other thalamus)")
print(df.groupby(["group", "n"]).agg(['mean']).round(3).T.to_string())
