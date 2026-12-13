"""Feasibility: is trial-to-trial noise kept out of the orientation-coding subspace, per visual area?

Noise fraction in coding subspace  f = tr(P Σ_noise P) / tr(Σ_noise), P = projector onto the
span of the 8 orientation-mean responses (7 dims after centering).
Null: shuffle trials independently per neuron within each condition (keeps each neuron's variance,
removes noise correlations). Ratio real/shuffled < 1  => correlated noise is steered away from the readout.
Areas are compared at matched N (random subsamples of neurons).
"""
import sys
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import cross_val_score
sys.path.insert(0, "src")
from nwb_io import load_units, load_spike_times, load_stim, count_matrix

AREAS = ["LGd", "VISp", "VISl", "VISrl", "LP", "VISpm", "VISam"]
N_SUB, N_REP = 30, 50
rng = np.random.default_rng(0)

stim = load_stim("drifting_gratings")
stim = stim[stim.orientation.notna() & stim.temporal_frequency.notna()].reset_index(drop=True)
stim["orientation"] = stim.orientation.astype(float)
cond = stim.groupby(["orientation", "temporal_frequency"]).ngroup().to_numpy()
ori = stim.orientation.to_numpy()
units = load_units()


def coding_fraction(X, ori, cond):
    R = X.copy()
    for c in np.unique(cond):
        R[cond == c] -= R[cond == c].mean(0)
    M = np.stack([X[ori == o].mean(0) for o in np.unique(ori)])
    M -= M.mean(0)
    U, s, _ = np.linalg.svd(M.T, full_matrices=False)
    U = U[:, s > 1e-9 * s.max()]
    return ((R @ U) ** 2).sum() / (R ** 2).sum()


def shuffle_within(X, cond):
    S = X.copy()
    for c in np.unique(cond):
        idx = np.where(cond == c)[0]
        for j in range(X.shape[1]):
            S[idx, j] = X[rng.permutation(idx), j]
    return S


if __name__ == "__main__":
    print(f"{"area":6} {'N':>4} {'FF':>5} {'f_real':>7} {'f_shuf':>7} {'ratio':>6} {'acc':>5} {'acc_sh':>6}")
    for a in AREAS:
        rows = units.loc[units.area == a, "row"].to_numpy()
        X = count_matrix(load_spike_times(rows), stim.start.to_numpy(), 0.05, 2.0)
        X = X[:, X.mean(0) >= 1.0]  # >= ~0.5 Hz during stimulus
        m = np.stack([X[cond == c].mean(0) for c in np.unique(cond)])
        v = np.stack([X[cond == c].var(0, ddof=1) for c in np.unique(cond)])
        ff = np.nanmedian(v.sum(0) / m.sum(0))
        fr, fs, ar, as_ = [], [], [], []
        for _ in range(N_REP):
            sub = rng.choice(X.shape[1], min(N_SUB, X.shape[1]), replace=False)
            Xs = np.sqrt(X[:, sub])
            Ss = shuffle_within(Xs, cond)
            fr.append(coding_fraction(Xs, ori, cond)); fs.append(coding_fraction(Ss, ori, cond))
        for _ in range(5):
            sub = rng.choice(X.shape[1], min(N_SUB, X.shape[1]), replace=False)
            Xs = np.sqrt(X[:, sub]); Ss = shuffle_within(Xs, cond)
            clf = LogisticRegression(max_iter=2000, C=0.1)
            ar.append(cross_val_score(clf, Xs, ori, cv=5).mean()); as_.append(cross_val_score(clf, Ss, ori, cv=5).mean())
        fr, fs = np.array(fr), np.array(fs)
        print(f"{a:6} {X.shape[1]:4d} {ff:5.2f} {fr.mean():7.3f} {fs.mean():7.3f} {np.mean(fr/fs):6.3f} {np.mean(ar):5.2f} {np.mean(as_):6.2f}")
