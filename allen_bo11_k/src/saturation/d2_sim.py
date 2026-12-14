"""D2: calibrate the saturation metric on synthetic data that copy the real data structure.

For every real area x session with N >= 30 (template = one BO1.1 session's dg_<sid>.npz):
  keep the real condition means mu(direction, TF), the real N and the real trial count per condition,
  replace the trial-to-trial noise by a KNOWN covariance, then run the same estimator as saturation.py
  (pooled residual covariance, prefix-Cholesky I(n), Kanitscheider correction, 1/I vs 1/N regression).
Scenarios (truth known):
  null_gauss   Gaussian, independent neurons (real per-neuron variances)        -> no saturation
  null_poiss   independent Poisson counts at the real rates (variance = mean)   -> no saturation
  sat250/500/1000  independent + information-limiting term eps * sum_p f'_p f'_p^T,
               eps = 1 / (c * n_half), c = mean per-neuron information        -> saturation, target n_half
  real_cov     Gaussian with the real pooled covariance (parametric bootstrap)
  null_half, sat500_half   as null_gauss / sat500 with half the trials per condition (like stationary)
Each rep draws new neuron orderings (as each real run does); its truth curve = the same orderings with the
exact f' and covariance and no trial noise, so est - truth isolates the error from finite trials, and
truth itself shows the ordering noise. Saves mean I(n) curves (est and truth, per rep) to out.npz.

Usage: python -I d2_sim.py <session_id> out.npz [reps=20] [weak]
  weak = only weaker saturation (targets 2000/4000/8000 -> realized n_half about 1000/2000/4000) + null_gauss
"""
import sys, numpy as np

sid, out = sys.argv[1], sys.argv[2]
REPS = int(sys.argv[3]) if len(sys.argv) > 3 else 20
WEAK = len(sys.argv) > 4 and sys.argv[4] == 'weak'
N_ORD, MIN_UNITS, WIN = 400, 30, 1.95
DTH = np.deg2rad(45.0)
AREAS = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
rng = np.random.default_rng(int(sid))
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X0, AREA, ORI, TF, VALID = d['X'].astype(float), d['area'], d['ori'], d['tf'], d['valid']
oris, tfs = np.unique(ORI), np.unique(TF)
NC = len(oris) * len(tfs)


def prep(a):  # as saturation.py (all trials)
    cols = AREA == a
    m = VALID[:, cols].all(1)
    Y = X0[np.ix_(m, cols)]
    Y = Y[:, Y.std(0) > 0]
    di = np.searchsorted(oris, ORI[m]); ti = np.searchsorted(tfs, TF[m])
    return Y, di, di * len(tfs) + ti


def stats(Y, di, cond):  # copied from saturation.py
    M = np.zeros((NC, Y.shape[1])); present = np.zeros(NC, bool)
    for c in range(NC):
        ix = cond == c
        if ix.any():
            M[c] = Y[ix].mean(0); present[c] = True
    R = Y - M[cond]
    nu = len(Y) - present.sum()
    S = R.T @ R / nu
    F, T = [], []
    for k in range(len(oris)):
        k2 = (k + 1) % len(oris)
        cs1 = [k * len(tfs) + t for t in range(len(tfs)) if present[k * len(tfs) + t] and present[k2 * len(tfs) + t]]
        cs2 = [k2 * len(tfs) + (c - k * len(tfs)) for c in cs1]
        F.append((M[cs2].mean(0) - M[cs1].mean(0)) / DTH)
        T.append(((di == k).sum(), (di == k2).sum()))
    return np.array(F), S, nu, np.array(T, float), M


def curves(F, S, nu, T, perms, correct=True):  # saturation.py curves() with fixed orderings
    Nmax = perms.shape[1]; n = np.arange(1, Nmax + 1)
    L = np.linalg.cholesky(S[perms[:, :, None], perms[:, None, :]] + 1e-9 * np.eye(Nmax))
    out = np.zeros((len(perms), Nmax))
    for p in range(F.shape[0]):
        z = np.linalg.solve(L, F[p][perms][..., None])[..., 0]
        In = np.cumsum(z ** 2, 1)
        if correct:
            In = In * (nu - n - 1) / nu - n * (1 / T[p, 0] + 1 / T[p, 1]) / DTH ** 2
        out += In
    return (out / F.shape[0]).mean(0)


def simulate(M, cond, Sig=None, poisson=False):
    if poisson:
        lam = np.clip(M[cond], 0, None) * WIN
        return rng.poisson(lam) / WIN
    Lc = np.linalg.cholesky(Sig + 1e-9 * np.eye(len(Sig)))
    return M[cond] + rng.standard_normal((len(cond), len(Sig))) @ Lc.T


res = {}
for a in AREAS:
    if (AREA == a).sum() < MIN_UNITS:
        continue
    Y, di, cond = prep(a)
    N = Y.shape[1]
    if N < MIN_UNITS:
        continue
    F, S, nu, T, M = stats(Y, di, cond)
    D = np.diag(np.diag(S))
    c = float(np.mean([np.mean(F[p] ** 2 / np.diag(S)) for p in range(len(F))]))   # mean per-neuron info
    FF = sum(np.outer(f, f) for f in F)
    # half-trial design: keep half of each condition's trials (like the stationary subset)
    half = np.concatenate([rng.choice(np.where(cond == k)[0], max(2, (cond == k).sum() // 2), replace=False)
                           for k in np.unique(cond)])
    pois_var = np.bincount(cond, minlength=NC) @ np.clip(M, 0, None) / WIN / len(cond)   # pooled Poisson variance, Hz^2
    scen = {'null_gauss': (D, False, None), 'null_poiss': (np.diag(pois_var), True, None),
            'real_cov': (S, False, None), 'null_half': (D, False, half)}
    for nh in (250, 500, 1000):
        scen[f'sat{nh}'] = (D + FF / (c * nh), False, None)
    scen['sat500_half'] = (scen['sat500'][0], False, half)
    if WEAK:
        scen = {'null_gauss': scen['null_gauss'], **{f'sat{nh}': (D + FF / (c * nh), False, None) for nh in (2000, 4000, 8000)}}
    r = dict(N=N, c=c, trials=len(cond))
    for name, (Sig, pois, sub) in scen.items():
        cnd, dd = (cond, di) if sub is None else (cond[sub], di[sub])
        est, truth = [], []
        for _ in range(REPS):
            perms = np.array([rng.permutation(N) for _ in range(N_ORD)])
            truth.append(curves(F, Sig, np.inf, T, perms, correct=False))
            Ys = simulate(M, cnd, Sig, pois)
            Fs, Ss, nus, Ts, _ = stats(Ys, dd, cnd)
            est.append(curves(Fs, Ss, nus, Ts, perms))
        r[name] = dict(truth=np.array(truth), est=np.array(est))
    res[a] = r
    print(sid, a, 'N', N, 'c %.3f' % c, flush=True)

np.savez(out, res=np.array(res, dtype=object))
print('saved', out)
