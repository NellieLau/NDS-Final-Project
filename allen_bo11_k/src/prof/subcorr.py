"""Stimulus-dependent gain SUBTRACTION and a noise-gain scaling diagnostic.
sub_correct: cross-fitted on Plan C's 2-fold split. For test half h, from the other half only: condition means mu_tr(s),
  coefficients (kind='mult': b_i(s) = k_i mu_i(s); 'mix': beta_i + k_i mu_i(s); 'free': per-condition OLS slope).
  Regressor dg_t = g_t - mean(g | condition, test half)  (reference units + labels only; zero mean in every
  condition x half, so condition means / f' of the corrected data equal those of the original data exactly).
  r_corr = r - b_i(s_t) dg_t.  No denominators.
alpha_est: within-condition residual variance vs predicted gain factor G = 1 + k_i dg (k_i cross-fitted):
  slope of log E[r^2 / mean_c r^2] on log E[G] over 10 G-quantile bins (0 = additive noise, 1 = Poisson-like,
  2 = noise scales with the gain like the mean)."""
import numpy as np
from mkcorr import fit_k


def fit_coefs(Y, cond, g, NC, kind):
    mu = np.zeros((NC, Y.shape[1]))
    for c in np.unique(cond):
        mu[c] = Y[cond == c].mean(0)
    if kind == 'mult':
        return mu * fit_k(Y, cond, g)[None]
    if kind == 'free':
        b = np.zeros_like(mu)
        for c in np.unique(cond):
            ix = cond == c; gg = g[ix] - g[ix].mean()
            b[c] = (Y[ix] - mu[c]).T @ gg / max(gg @ gg, 1e-12)
        return b
    # mix: joint OLS of within-condition residuals on dg and mu(s) dg
    a11 = 0.0; a12 = np.zeros(Y.shape[1]); a22 = np.zeros(Y.shape[1]); b1 = np.zeros(Y.shape[1]); b2 = np.zeros(Y.shape[1])
    for c in np.unique(cond):
        ix = cond == c; gg = g[ix] - g[ix].mean(); R = Y[ix] - mu[c]; s2 = gg @ gg
        a11 += s2; a12 += mu[c] * s2; a22 += mu[c] ** 2 * s2; b1 += R.T @ gg; b2 += mu[c] * (R.T @ gg)
    det = np.maximum(a11 * a22 - a12 ** 2, 1e-12)
    beta, k = (a22 * b1 - a12 * b2) / det, (a11 * b2 - a12 * b1) / det
    return beta[None] + k[None] * mu


def center_within(g, cond, idx):
    dg = np.zeros(len(idx))
    for c in np.unique(cond[idx]):
        m = cond[idx] == c
        dg[m] = g[idx][m] - g[idx][m].mean()
    return dg


def sub_correct(Y, cond, g, fold, kind='mult', NC=None):
    NC = NC or int(cond.max()) + 1
    out = Y.copy()
    for h in (0, 1):
        tr, te = np.flatnonzero(fold != h), np.flatnonzero(fold == h)
        b = fit_coefs(Y[tr], cond[tr], g[tr], NC, kind)
        out[te] = Y[te] - center_within(g, cond, te)[:, None] * b[cond[te]]
    return out


def alpha_est(Y, cond, g, fold, nbin=10):
    a = []
    for h in (0, 1):
        tr, te = np.flatnonzero(fold != h), np.flatnonzero(fold == h)
        k = fit_k(Y[tr], cond[tr], g[tr])
        dg = center_within(g, cond, te)
        U, Gs = [], []
        for c in np.unique(cond[te]):
            m = cond[te] == c
            Yc = Y[te][m]; mu = Yc.mean(0)
            G = 1 + k[None] * dg[m][:, None]
            r2 = (Yc - mu[None] - (k * mu)[None] * dg[m][:, None]) ** 2
            v = r2.mean(0); ok = v > 0
            U.append((r2[:, ok] / v[ok]).ravel()); Gs.append(G[:, ok].ravel())
        U, Gs = np.concatenate(U), np.concatenate(Gs)
        keep = Gs > 0.2
        U, Gs = U[keep], Gs[keep]
        edges = np.quantile(Gs, np.linspace(0, 1, nbin + 1))
        bi = np.clip(np.searchsorted(edges, Gs, side='right') - 1, 0, nbin - 1)
        x = np.log([Gs[bi == j].mean() for j in range(nbin)]); y = np.log([U[bi == j].mean() for j in range(nbin)])
        a.append(np.polyfit(x, y, 1)[0])
    return float(np.mean(a))


# ---------------------------------------------------------------- v2: efficient coefficient estimation
def kfolds(cond, K, rng):
    """stratified K-fold labels (every condition spread over folds)"""
    f = np.zeros(len(cond), int)
    for c in np.unique(cond):
        ix = rng.permutation(np.flatnonzero(cond == c)); f[ix] = (np.arange(len(ix)) + rng.integers(K)) % K
    return f


def fit_k_eb(Y, cond, g, eb=True):
    """per-neuron k (OLS of within-condition residuals on mu(s) dg) + empirical-Bayes shrinkage toward the population
    mean: k_eb = kbar + tau2/(tau2 + s2_i) (k_i - kbar); s2_i = OLS sampling variance, tau2 by method of moments."""
    num = 0; den = 0; ss = 0; n = 0; C = 0
    parts = []
    for c in np.unique(cond):
        ix = cond == c; mu = Y[ix].mean(0); gg = g[ix] - g[ix].mean()
        R = Y[ix] - mu; z = mu[None] * gg[:, None]
        num = num + (R * z).sum(0); den = den + (z * z).sum(0); parts.append((R, z)); n += ix.sum(); C += 1
    k = num / np.maximum(den, 1e-12)
    if not eb:
        return k, mu
    for R, z in parts:
        ss = ss + ((R - k[None] * z) ** 2).sum(0)
    s2 = ss / max(n - C - 1, 1) / np.maximum(den, 1e-12)
    kbar, tau2 = np.median(k), np.var(k)
    for _ in range(20):
        w = 1 / (s2 + tau2)
        kbar = (w * k).sum() / w.sum()
        tau2 = max(np.mean((k - kbar) ** 2 - s2), 1e-6)
    return kbar + tau2 / (tau2 + s2) * (k - kbar), mu


def correct_v2(Y, cond, g, folds, method='sub', eb=True, NC=None, floor=0.5):
    """K-fold cross-fitted correction. method 'sub': r - k_i mu_tr,i(s) (g - gbar_s); 'div': r / max(1 + k_i (g - gbar_tr), floor).
    gbar_s = condition mean of g over all trials (reference units + labels only)."""
    NC = NC or int(cond.max()) + 1
    gs = np.zeros(NC)
    for c in np.unique(cond):
        gs[c] = g[cond == c].mean()
    out = Y.copy()
    for j in np.unique(folds):
        tr, te = np.flatnonzero(folds != j), np.flatnonzero(folds == j)
        k, _ = fit_k_eb(Y[tr], cond[tr], g[tr], eb)
        if method == 'sub':
            mu = np.zeros((NC, Y.shape[1]))
            for c in np.unique(cond[tr]):
                mu[c] = Y[tr][cond[tr] == c].mean(0)
            out[te] = Y[te] - (g[te] - gs[cond[te]])[:, None] * (k[None] * mu[cond[te]])
        else:
            out[te] = Y[te] / np.maximum(1 + k[None] * (g[te] - g[tr].mean())[:, None], floor)
    return out
