"""Linear Fisher information for adjacent orientations (45 deg apart), real vs correlation-shuffled.
I = dmu' Sigma^-1 dmu ; Sigma = pooled within-condition residual covariance (all 40 conds).
Ratio I_real / I_shuf > 1  => noise correlations are arranged so the optimal readout avoids the noise."""
import sys
import numpy as np
sys.path.insert(0, "src")
from nwb_io import load_units, load_spike_times, load_stim, count_matrix
from feasibility import AREAS, stim, cond, ori, units, shuffle_within, rng

def fisher(X):
    R = X.copy()
    for c in np.unique(cond):
        R[cond == c] -= R[cond == c].mean(0)
    S = np.cov(R.T) + 1e-6 * np.eye(X.shape[1])
    os_ = np.unique(ori); vals = []
    for i in range(len(os_)):
        d = X[ori == os_[(i + 1) % len(os_)]].mean(0) - X[ori == os_[i]].mean(0)
        vals.append(d @ np.linalg.solve(S, d))
    # readout-axis noise vs total noise (FTNet "output vs hidden" variability)
    return np.mean(vals)

print(f"{'area':6} {'I_real':>7} {'I_shuf':>7} {'ratio':>6}  (N=30, 20 subsamples)")
for a in AREAS:
    rows = units.loc[units.area == a, "row"].to_numpy()
    X = count_matrix(load_spike_times(rows), stim.start.to_numpy(), 0.05, 2.0)
    X = np.sqrt(X[:, X.mean(0) >= 1.0])
    r = []
    for _ in range(20):
        sub = rng.choice(X.shape[1], 30, replace=False)
        r.append((fisher(X[:, sub]), fisher(shuffle_within(X[:, sub], cond))))
    r = np.array(r)
    print(f"{a:6} {r[:,0].mean():7.2f} {r[:,1].mean():7.2f} {np.mean(r[:,0]/r[:,1]):6.2f}")
