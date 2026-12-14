"""Shared pieces for the multi-factor decomposition of V1 saturation (agent C).

Estimator = src/saturation/saturation.py (pooled residual covariance over direction x TF conditions,
Kanitscheider correction, prefix-Cholesky I(n), 1/I vs 1/N regression for n >= 10), but with a FIXED set of
neuron orderings per session so that every version of the data (original, factor removed, null) is compared
on the same orderings.
"""
import numpy as np
from scipy.interpolate import BSpline

DTH = np.deg2rad(45.0)
VISUAL = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'VISpm', 'VISam', 'VISmma', 'LP']


def conditions(ori, tf):
    oris, tfs = np.unique(ori), np.unique(tf)
    di = np.searchsorted(oris, ori); ti = np.searchsorted(tfs, tf)
    return di, di * len(tfs) + ti, len(oris), len(tfs)


def stats(Y, di, cond, n_ori, n_tf):
    """copied from saturation.py: condition means, pooled residual covariance, f' for 8 adjacent pairs, trial counts"""
    nc = n_ori * n_tf
    M = np.zeros((nc, Y.shape[1])); present = np.zeros(nc, bool)
    for c in range(nc):
        ix = cond == c
        if ix.any():
            M[c] = Y[ix].mean(0); present[c] = True
    R = Y - M[cond]
    nu = len(Y) - present.sum()
    S = R.T @ R / nu
    F, T = [], []
    for k in range(n_ori):
        k2 = (k + 1) % n_ori
        cs1 = [k * n_tf + t for t in range(n_tf) if present[k * n_tf + t] and present[k2 * n_tf + t]]
        cs2 = [k2 * n_tf + (c - k * n_tf) for c in cs1]
        F.append((M[cs2].mean(0) - M[cs1].mean(0)) / DTH)
        T.append(((di == k).sum(), (di == k2).sum()))
    return np.array(F), S, nu, np.array(T, float)


def curves(F, S, nu, T, perms):
    """saturation.py curves() with given orderings; mean bias-corrected I(n) over orderings and pairs"""
    Nmax = perms.shape[1]; n = np.arange(1, Nmax + 1)
    L = np.linalg.cholesky(S[perms[:, :, None], perms[:, None, :]] + 1e-9 * np.eye(Nmax))
    out = np.zeros(Nmax)
    for p in range(F.shape[0]):
        z = np.linalg.solve(L, F[p][perms][..., None])[..., 0]
        In = np.cumsum(z ** 2, 1) * (nu - n - 1) / nu - n * (1 / T[p, 0] + 1 / T[p, 1]) / DTH ** 2
        out += In.mean(0)
    return out / F.shape[0]


def fit_q(Im):
    n = np.arange(1, len(Im) + 1); s = (n >= 10) & (Im > 0)
    if s.sum() < 3:
        return np.nan, np.nan, np.nan
    b = np.linalg.lstsq(np.c_[np.ones(s.sum()), 1 / n[s]], 1 / Im[s], rcond=None)[0]
    return float(b[0] / b[1]), float(b[0]), float(b[1])


def sig_par(F, S):
    """noise variance along the signal direction, mean over pairs: u'Su, u = f'/|f'|"""
    v = []
    for f in F:
        u = f / np.linalg.norm(f)
        v.append(float(u @ S @ u))
    return float(np.mean(v))


def measure(Y, di, cond, n_ori, n_tf, perms):
    F, S, nu, T = stats(Y, di, cond, n_ori, n_tf)
    Im = curves(F, S, nu, T, perms)
    q, a, b = fit_q(Im)
    return dict(q=q, intercept=a, slope=b, sigpar=sig_par(F, S), I_end=float(Im[-1]), nu=int(nu))


def residuals(Y, cond):
    M = np.zeros_like(Y)
    for c in np.unique(cond):
        ix = cond == c
        M[ix] = Y[ix].mean(0)
    return Y - M, M


def demean_within(Z, cond):
    Z = np.asarray(Z, float).copy()
    if Z.ndim == 1:
        Z = Z[:, None]
    for c in np.unique(cond):
        ix = cond == c
        Z[ix] -= Z[ix].mean(0)
    return Z


def shuffle_within(Y, cond, rng):
    Z = Y.copy()
    for c in np.unique(cond):
        ix = np.where(cond == c)[0]
        for j in range(Y.shape[1]):
            Z[ix, j] = Y[rng.permutation(ix), j]
    return Z


def halves(cond, rng):
    """stratified 2-fold split: within every condition, half the trials go to fold 0"""
    fold = np.zeros(len(cond), int)
    for c in np.unique(cond):
        ix = rng.permutation(np.where(cond == c)[0])
        fold[ix[len(ix) // 2:]] = 1
    return fold


def cv_ols_remove(R, Z, cond, fold, ridge=1e-6):
    """2-fold cross-validated removal of what the regressors Z (demeaned within condition) explain in R"""
    Zc = demean_within(Z, cond)
    out = R.copy()
    for k in (0, 1):
        tr, te = fold != k, fold == k
        A = Zc[tr]
        B = np.linalg.solve(A.T @ A + ridge * np.trace(A.T @ A) / A.shape[1] * np.eye(A.shape[1]), A.T @ R[tr])
        out[te] = R[te] - Zc[te] @ B
    return out


def _rrr_fit(X, Y, rank, ridge):
    G = X.T @ X
    B = np.linalg.solve(G + ridge * np.trace(G) / G.shape[0] * np.eye(G.shape[0]), X.T @ Y)
    Yh = X @ B
    _, _, Vt = np.linalg.svd(Yh, full_matrices=False)
    V = Vt[:rank].T
    return B @ V @ V.T


def cv_rrr_remove(R, Zl, cond, fold, rng, ranks=(1, 2, 3, 5, 8), ridge=1e-2):
    """2-fold CV reduced-rank regression of V1 residuals on LGd residuals; rank picked by an inner 2-fold CV
    inside the training half (held-out R^2)."""
    X = demean_within(Zl, cond)
    out = R.copy(); chosen = []
    for k in (0, 1):
        tr = np.where(fold != k)[0]; te = fold == k
        inner = halves(cond[tr], rng)
        best, best_r = -np.inf, ranks[0]
        for r in ranks:
            if r > min(X.shape[1], R.shape[1]):
                continue
            sc = 0.0
            for j in (0, 1):
                a, b = tr[inner != j], tr[inner == j]
                Br = _rrr_fit(X[a], R[a], r, ridge)
                sc += 1 - ((R[b] - X[b] @ Br) ** 2).sum() / (R[b] ** 2).sum()
            if sc > best:
                best, best_r = sc, r
        chosen.append(best_r)
        Br = _rrr_fit(X[tr], R[tr], best_r, ridge)
        out[te] = R[te] - X[te] @ Br
    return out, chosen


def spline_basis(t, n_knots=5, degree=3):
    """cubic B-spline basis in trial time with n_knots interior knots (columns minus one to avoid the constant)"""
    lo, hi = t.min(), t.max()
    inner = np.quantile(t, np.linspace(0, 1, n_knots + 2)[1:-1])
    knots = np.r_[[lo] * (degree + 1), inner, [hi] * (degree + 1)]
    Bm = BSpline.design_matrix(np.clip(t, lo, hi), knots, degree).toarray()
    return Bm[:, 1:]


def loo_means(X, labels):
    """Nellie infolimit.loo_means: leave-one-out condition means"""
    M = np.empty_like(X, dtype=float)
    for c in np.unique(labels):
        i = labels == c
        k = i.sum()
        M[i] = (X[i].sum(0) - X[i]) / max(k - 1, 1)
    return M


def gain_estimate(Xref, labels):
    """Nellie infolimit.gain_estimate: g_t = sum_j x_tj / sum_j mu_{c(t),j}, reference disjoint from V1"""
    M = loo_means(Xref, labels)
    return Xref.sum(1) / np.maximum(M.sum(1), 1e-9)


def circ_shift(v, t0, rng, lo=0.2, hi=0.8):
    """circularly shift a per-trial factor (rows) along trial time order by a random 20-80 % offset"""
    order = np.argsort(t0)
    k = int(rng.integers(int(lo * len(v)), int(hi * len(v))))
    out = np.empty_like(v)
    out[order] = np.roll(v[order], k, axis=0)
    return out
