"""Saturation baseline (sub-question 1) on one Allen BO1.1 session, Kafashan-2021-style.

For each visual area:
  * linear Fisher information I(N) for adjacent 45-deg direction pairs (rad^-2),
    bias-corrected (Kanitscheider 2015), averaged over the 8 pairs,
    neurons added in random orders (prefix trick: I(n) = cumsum((L^-1 f')^2), L = chol(Sigma)).
  * real vs trial-shuffled (within direction x TF condition).
  * model comparison on information increments (Gaussian likelihood, as Kafashan):
        lin  I = cN ; lim  I = cN / (1 + cN/Iinf) ; pow  I = c N^b
  * 1/I vs 1/N regression: intercept = 1/Iinf = eps (Kafashan Fig 4b).
  * masked prediction: fit on N <= Nmax/2, predict the masked right half.
  * trial bootstrap for uncertainty of eps, Iinf, c, intercept.
Covariance: pooled over all direction x TF conditions (residuals), so N up to the full area size
is allowed (Kafashan used pair-specific covariance and T >= N; a pair-specific check is also run).

Usage: python -I saturation.py allen_dg.npz out.json
"""
import sys, json, numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(1)
d = np.load(sys.argv[1], allow_pickle=True)
X0, AREA, ORI, TF, RUN, VALID = d['X'].astype(float), d['area'], d['ori'], d['tf'], d['run'], d['valid']
oris, tfs = np.unique(ORI), np.unique(TF)
DTH = np.deg2rad(45.0)
AREAS = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
N_ORD, N_SHUF, N_BOOT = 400, 8, 60


def prep(a, trial_mask=None):
    cols = AREA == a
    m = VALID[:, cols].all(1)
    if trial_mask is not None:
        m &= trial_mask
    Y = X0[np.ix_(m, cols)]
    Y = Y[:, Y.std(0) > 0]
    di = np.searchsorted(oris, ORI[m]); ti = np.searchsorted(tfs, TF[m])
    cond = di * len(tfs) + ti
    return Y, di, cond


def stats(Y, di, cond):
    """condition means, pooled residual covariance, f' for 8 adjacent pairs, trial counts"""
    nc = len(oris) * len(tfs)
    M = np.zeros((nc, Y.shape[1])); present = np.zeros(nc, bool)
    for c in range(nc):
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
    return np.array(F), S, nu, np.array(T, float)


def shuffle(Y, cond):
    Z = Y.copy()
    for c in np.unique(cond):
        ix = np.where(cond == c)[0]
        for j in range(Y.shape[1]):
            Z[ix, j] = Y[rng.permutation(ix), j]
    return Z


def curves(F, S, nu, T, n_ord, Nmax=None):
    """I(n) per ordering, averaged over pairs; bias-corrected; shape (n_ord, Nmax)"""
    N = S.shape[0]; Nmax = Nmax or N
    perms = np.array([rng.permutation(N)[:Nmax] for _ in range(n_ord)])
    Sp = S[perms[:, :, None], perms[:, None, :]]                      # (o, n, n)
    L = np.linalg.cholesky(Sp + 1e-9 * np.eye(Nmax))
    n = np.arange(1, Nmax + 1)
    out = np.zeros((n_ord, Nmax))
    for p in range(F.shape[0]):
        fp = F[p][perms]                                               # (o, n)
        z = np.linalg.solve(L, fp[..., None])[..., 0]
        In = np.cumsum(z ** 2, 1)
        corr = In * (nu - n - 1) / nu - n * (1 / T[p, 0] + 1 / T[p, 1]) / DTH ** 2
        out += corr
    return out / F.shape[0]


MODELS = {
    'lin': (lambda p, n: np.exp(p[0]) * n, [np.log(1.0)]),
    'lim': (lambda p, n: np.exp(p[0]) * n / (1 + np.exp(np.clip(p[0] - p[1], -50, 50)) * n), [np.log(1.0), np.log(100.0)]),
    'pow': (lambda p, n: np.exp(p[0]) * n ** p[1], [np.log(1.0), 0.8]),
}


def fit(mu, var, n, name, p0=None):
    f, init = MODELS[name]
    init = np.array(p0 if p0 is not None else init, float)
    var = np.maximum(var, 1e-12)
    def nll(p):
        I = f(p, n); dI = np.diff(np.r_[0.0, I])
        return 0.5 * np.sum((mu - dI) ** 2 / var + np.log(2 * np.pi * var))
    best = None
    for s in range(6):
        x0 = init + (0 if s == 0 else rng.normal(0, 1, len(init)))
        r = minimize(nll, x0, method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-8, fatol=1e-8))
        if best is None or r.fun < best.fun:
            best = r
    k = len(init)
    return dict(p=best.x.tolist(), nll=float(best.fun), aic=float(2 * k + 2 * best.fun))


def describe(curv, n):
    inc = np.diff(np.c_[np.zeros(len(curv)), curv], axis=1)
    mu, var = inc.mean(0), inc.var(0)
    # scale c init with the data
    c0 = max(mu[:10].mean(), 1e-3)
    fits = {m: fit(mu, var, n, m, p0=[np.log(c0)] + ([np.log(max(curv.mean(0)[-1], 1e-3) * 2)] if m == 'lim' else [0.8] if m == 'pow' else [])) for m in MODELS}
    out = dict(I_mean=curv.mean(0).tolist(), I_lo=np.percentile(curv, 2.5, 0).tolist(), I_hi=np.percentile(curv, 97.5, 0).tolist(), fits=fits)
    pl = fits['lim']['p']; out['c'] = float(np.exp(pl[0])); out['Iinf'] = float(np.exp(pl[1]))
    out['eps'] = 1 / out['Iinf']; out['nhalf'] = out['Iinf'] / out['c']; out['N95'] = 19 * out['nhalf']
    out['pow_b'] = fits['pow']['p'][1]
    # 1/I vs 1/N regression (n >= 10, positive I only)
    Im = curv.mean(0); sel = (n >= 10) & (Im > 0)
    A = np.c_[np.ones(sel.sum()), 1 / n[sel]]
    b = np.linalg.lstsq(A, 1 / Im[sel], rcond=None)[0]
    out['intercept'] = float(b[0]); out['slope'] = float(b[1])
    # masked prediction: fit on first half, predict second half
    h = len(n) // 2
    pred = {}
    for m in MODELS:
        fm = fit(mu[:h], var[:h], n[:h], m, p0=fits[m]['p'])
        P = MODELS[m][0](np.array(fm['p']), n)
        pred[m] = dict(curve=P.tolist(), err_end=float((P[-1] - Im[-1]) / Im[-1]),
                       rmse_rel=float(np.sqrt(np.mean((P[h:] - Im[h:]) ** 2)) / Im[-1]))
    out['masked'] = pred
    return out


res = {'areas': {}, 'meta': dict(dtheta_deg=45, n_orderings=N_ORD, n_shuffles=N_SHUF, n_boot=N_BOOT,
                                 window='0.05-2.0 s', units='rad^-2', session=715093703)}
stat_thr = 1.0  # cm/s
for a in AREAS:
    if (AREA == a).sum() < 20:
        continue
    r = {}
    for tag, mask in [('all', None), ('stationary', RUN < stat_thr)]:
        Y, di, cond = prep(a, mask)
        F, S, nu, T = stats(Y, di, cond)
        N = Y.shape[1]; n = np.arange(1, N + 1)
        real = curves(F, S, nu, T, N_ORD)
        sh = []
        for s in range(N_SHUF):
            Fs, Ss, nus, Ts = stats(shuffle(Y, cond), di, cond)
            sh.append(curves(Fs, Ss, nus, Ts, N_ORD // N_SHUF))
        sh = np.vstack(sh)
        rr = dict(N=N, trials=int(len(Y)), nu=int(nu), real=describe(real, n), shuf=describe(sh, n))
        if tag == 'all':
            # trial subsampling (80% of trials per condition, without replacement)
            bs = []
            for b in range(N_BOOT):
                ix = np.concatenate([rng.choice(np.where(cond == c)[0], int(round(0.8 * (cond == c).sum())), replace=False) for c in np.unique(cond)])
                Fb, Sb, nub, Tb = stats(Y[ix], di[ix], cond[ix])
                cb = curves(Fb, Sb, nub, Tb, 60)
                Im = cb.mean(0); sel = (n >= 10) & (Im > 0)
                bb = np.linalg.lstsq(np.c_[np.ones(sel.sum()), 1 / n[sel]], 1 / Im[sel], rcond=None)[0]
                inc = np.diff(np.c_[np.zeros(len(cb)), cb], axis=1)
                fl = fit(inc.mean(0), inc.var(0), n, 'lim', p0=rr['real']['fits']['lim']['p'])
                fn = fit(inc.mean(0), inc.var(0), n, 'lin', p0=rr['real']['fits']['lin']['p'])
                bs.append(dict(intercept=float(bb[0]), eps=float(np.exp(-fl['p'][1])), c=float(np.exp(fl['p'][0])), nhalf=float(np.exp(fl['p'][1] - fl['p'][0])), slope=float(bb[1]),
                               dAIC=float(fn['aic'] - fl['aic']), I_end=float(Im[-1])))
            rr['boot'] = {k: [x[k] for x in bs] for k in bs[0]}
            # pair-specific covariance check (Kafashan): only up to N <= nu_pair/2
            Ip = []
            for k in range(len(oris)):
                k2 = (k + 1) % len(oris)
                sel = (di == k) | (di == k2)
                Fk, Sk, nuk, Tk = stats(Y[sel], di[sel], cond[sel])
                Nm = int(min(N, nuk // 2))
                Ip.append(curves(Fk[k:k + 1] if Fk.shape[0] > k else Fk[:1], Sk, nuk, Tk[k:k + 1], 100, Nm).mean(0))
            Nm = min(len(x) for x in Ip)
            rr['pairspecific'] = dict(Nmax=Nm, I_mean=np.mean([x[:Nm] for x in Ip], 0).tolist())
        r[tag] = rr
        print(a, tag, 'N', N, 'trials', len(Y), '| I_end real %.1f shuf %.1f' % (rr['real']['I_mean'][-1], rr['shuf']['I_mean'][-1]),
              '| dAIC(lin-lim) %.1f' % (rr['real']['fits']['lin']['aic'] - rr['real']['fits']['lim']['aic']),
              '| eps %.4f intercept %.4f' % (rr['real']['eps'], rr['real']['intercept']), flush=True)
    res['areas'][a] = r
json.dump(res, open(sys.argv[2], 'w'))
print('saved', sys.argv[2])
