"""Pilot on the course session (715093703): static gratings, 6 orientations x 5 SF x 4 phases x ~49 repeats.

For each sub-condition k = (SF, phase) and orientation pair (A,B): pair-specific unbiased d'^2 (nu ~ 96),
then averaged over k.  Variants: real, trial-shuffled, gain-normalized (g_hat from all units outside the area).
Separations 30/60/90 deg let us check the prediction that the gain term in 1/I is separation-independent.
"""
import itertools
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, dprime2, gain_estimate, gain_variance, shuffle_within

ROOT = Path(__file__).resolve().parents[1]
# lab-9 session; set LAB9_NWB to override (download: python scripts/download_data.py --lab9)
NWB = os.environ.get("LAB9_NWB", str(Path(__file__).resolve().parents[1] / "data/raw/lab9/ecephys_session_715093703.nwb"))
T0, T1 = 0.04, 0.29          # latency-shifted 250 ms window (stimuli are back-to-back)

S = Session(NWB)
sg = S.stim("static_gratings").dropna(subset=["orientation", "spatial_frequency", "phase"]).reset_index(drop=True)
sub = sg.groupby(["spatial_frequency", "phase"]).ngroup().to_numpy()
ori = sg.orientation.to_numpy()
cond = sg.groupby(["orientation", "spatial_frequency", "phase"]).ngroup().to_numpy()
X = S.counts(S.units.row.to_numpy(), sg.start.to_numpy(), T0, T1)
keep = X.mean(0) >= 0.25          # >= 1 Hz
U, X = S.units[keep].reset_index(drop=True), X[:, keep]
spd = S.trial_speed(sg.start.to_numpy(), sg.stop.to_numpy())
groups = {a: (U.area == a).to_numpy() for a in ["LGd", "VISp", "VISl", "VISrl", "VISpm", "VISam", "LP"]
          if (U.area == a).sum() >= 25}
groups["CTX"] = U.area.isin(CORTEX).to_numpy()
print("units:", {k: int(v.sum()) for k, v in groups.items()}, "trials:", len(X))

rng = np.random.default_rng(0)
oris = np.sort(np.unique(ori))
pairs = list(itertools.combinations(oris, 2))
rows, grows = [], []
for gname, P in groups.items():
    ref = ~(P | U.area.isin(["LGd", "LP"]).to_numpy()) if gname == "CTX" else ~P
    g = gain_estimate(X[:, ref], cond)
    sg2 = gain_variance(g, X[:, ref], cond)[0]
    still = spd < 0.5
    grows.append(dict(group=gname, n=int(P.sum()), sigma_g2=sg2,
                      sigma_g2_still=gain_variance(g[still], X[still][:, ref], cond[still])[0],
                      r_gain_speed=np.corrcoef(g, np.log1p(np.clip(spd, 0, None)))[0, 1]))
    XP, XN = X[:, P], X[:, P] / g[:, None]
    Np = P.sum()
    for n in [n for n in [5, 10, 20, 30, 40, 60, 80] if n <= min(Np, 80)]:
        for r in range(15 if n < Np else 1):
            cols = rng.choice(Np, n, replace=False)
            acc = {}
            for a, b in pairs:
                sep = min(abs(b - a), 180 - abs(b - a))
                for k in np.unique(sub):
                    iA, iB = (ori == a) & (sub == k), (ori == b) & (sub == k)
                    A, B, An, Bn = XP[iA][:, cols], XP[iB][:, cols], XN[iA][:, cols], XN[iB][:, cols]
                    v = (dprime2(A, B), dprime2(shuffle_within(A, rng), shuffle_within(B, rng)), dprime2(An, Bn))
                    acc.setdefault(sep, []).append(v)
            for sep, vals in acc.items():
                v = np.mean(vals, 0)
                rows.append(dict(group=gname, n=n, rep=r, sep=sep, real=v[0], shuf=v[1], gnorm=v[2]))
    print(f"  {gname} done  sigma_g2={sg2:.4f}")

out = ROOT / "results"
out.mkdir(exist_ok=True)
df = pd.DataFrame(rows)
df.to_csv(out / "715093703_static_pilot.csv", index=False)
pd.DataFrame(grows).to_csv(out / "715093703_static_pilot_gain.csv", index=False)
print(pd.DataFrame(grows).round(4).to_string(index=False))
print(df.groupby(["group", "sep", "n"])[["real", "shuf", "gnorm"]].mean().round(2).to_string())
