"""Merged plan (artifact v8), one BO1.1 session: SQ1-SQ3 on V1, SQ3 controls on the other areas.
Estimator = src/saturation/saturation.py (pooled Sigma over 40 direction x TF conditions, prefix-Cholesky I(n),
Kanitscheider correction, 400 orderings, 1/I vs 1/N for n >= 10). Gain = Nellie's infolimit.gain_estimate (copied).
Usage: python -I merged.py <session_id> out.json
"""
import sys, json, numpy as np

sid, out = sys.argv[1], sys.argv[2]
rng = np.random.default_rng(int(sid))
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X0, AREA, ORI, TF, RUN, VALID = d['X'].astype(float), d['area'], d['ori'], d['tf'], d['run'], d['valid']
oris, tfs = np.unique(ORI), np.unique(TF)
NC = len(oris) * len(tfs)
DTH = np.deg2rad(45.0)
VISUAL = {'LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'VISpm', 'VISam', 'VISmma', 'LP'}
AREAS = ['VISp', 'LGd', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
N_ORD, N_SHUF, N_PERM, MIN_N, MIN_REF, MIN_STAT = 400, 8, 200, 30, 20, 150
COND = np.searchsorted(oris, ORI) * len(tfs) + np.searchsorted(tfs, TF)
DI = np.searchsorted(oris, ORI)


# ---------- copied from saturation.py ----------
def stats(Y, di, cond):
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
    return np.array(F), S, nu, np.array(T, float), M, R


def shuffle(Y, cond):
    Z = Y.copy()
    for c in np.unique(cond):
        ix = np.where(cond == c)[0]
        for j in range(Y.shape[1]):
            Z[ix, j] = Y[rng.permutation(ix), j]
    return Z


def curves(F, S, nu, T, n_ord):
    N = S.shape[0]
    perms = np.array([rng.permutation(N) for _ in range(n_ord)])
    L = np.linalg.cholesky(S[perms[:, :, None], perms[:, None, :]] + 1e-9 * np.eye(N))
    n = np.arange(1, N + 1); out = np.zeros((n_ord, N))
    for p in range(F.shape[0]):
        z = np.linalg.solve(L, F[p][perms][..., None])[..., 0]
        out += np.cumsum(z ** 2, 1) * (nu - n - 1) / nu - n * (1 / T[p, 0] + 1 / T[p, 1]) / DTH ** 2
    return (out / F.shape[0]).mean(0)


# ---------- copied from Nellie infolimit.py ----------
def loo_means(X, labels):
    M = np.empty_like(X, dtype=float)
    for c in np.unique(labels):
        i = labels == c
        k = i.sum()
        M[i] = (X[i].sum(0) - X[i]) / (k - 1)
    return M


def gain_estimate(Xref, labels):
    M = loo_means(Xref, labels)
    return Xref.sum(1) / np.maximum(M.sum(1), 1e-9)


# ---------- helpers ----------
def fit(I):
    n = np.arange(1, len(I) + 1); s = (n >= 10) & (I > 0)
    b = np.linalg.lstsq(np.c_[np.ones(s.sum()), 1 / n[s]], 1 / I[s], rcond=None)[0]
    return dict(intercept=float(b[0]), slope=float(b[1]), q=float(b[0] / b[1]),
                Iinf=float(1 / b[0]) if b[0] > 0 else None, c=float(1 / b[1]) if b[1] > 0 else None,
                I_end=float(I[-1]))


def saturation(Y, di, cond):
    F, S, nu, T, _, _ = stats(Y, di, cond)
    real = curves(F, S, nu, T, N_ORD)
    sh = np.mean([curves(*stats(shuffle(Y, cond), di, cond)[:4], N_ORD // N_SHUF) for _ in range(N_SHUF)], 0)
    return dict(real=fit(real), shuf=fit(sh), I_real=np.round(real, 3).tolist(), I_shuf=np.round(sh, 3).tolist())


def reference(trial_mask, exclude):
    """non-visual units valid on every trial in trial_mask; fall back to visual areas outside `exclude`."""
    for kind, cand in [('nonvisual', ~np.isin(AREA, list(VISUAL))), ('outside', np.isin(AREA, list(VISUAL)) & (AREA != exclude))]:
        cols = cand & VALID[trial_mask].all(0) & (X0[trial_mask].std(0) > 0)
        if cols.sum() >= MIN_REF:
            return kind, cols
    return 'none', None


def sigma_par(Y, di, cond, grid, n_sub=50):
    """sigma^2_par(N) = u' S u, u = f'/|f'|, random subsets, averaged over subsets and the 8 pairs; real and shuffle."""
    res = {}
    for tag, Z in [('real', Y), ('shuf', shuffle(Y, cond))]:
        F, S, *_ = stats(Z, di, cond)
        vals = []
        for n in grid:
            v = []
            for _ in range(n_sub):
                ix = rng.choice(Y.shape[1], n, replace=False)
                Fs, Ss = F[:, ix], S[np.ix_(ix, ix)]
                u = Fs / np.linalg.norm(Fs, axis=1, keepdims=True)
                v.append(np.mean(np.einsum('pi,ij,pj->p', u, Ss, u)))
            vals.append(float(np.mean(v)))
        res[tag] = vals
    return res


def area_data(a, extra_mask=None):
    cols = AREA == a
    m = VALID[:, cols].all(1)
    if extra_mask is not None:
        m &= extra_mask
    return cols, m


result = dict(session=sid, areas={})
for a in AREAS:
    cols, m = area_data(a)
    if cols.sum() < MIN_N:
        continue
    kind, ref = reference(m, a)
    if ref is None:
        result['areas'][a] = dict(skipped='no reference units'); continue
    m &= VALID[:, ref].all(1)                    # common trial set: area and reference both valid
    Y = X0[np.ix_(m, cols)]; keep = Y.std(0) > 0; Y = Y[:, keep]
    di, cond = DI[m], COND[m]
    g = gain_estimate(X0[np.ix_(m, ref)], cond)
    gk = g >= 0.2                                     # drop trials with tiny gain from the normalised version
    Yn, din, condn = Y[gk] / g[gk][:, None], di[gk], cond[gk]
    N = Y.shape[1]
    grid = [n for n in range(10, N + 1, 10)]
    r = dict(N=int(N), trials=int(m.sum()), ref=kind, n_ref=int(ref.sum()), g_dropped=int((~gk).sum()),
             g_mean=float(g.mean()), g_p01=float(np.percentile(g, 1)),
             sigma_par=dict(orig=sigma_par(Y, di, cond, grid), norm=sigma_par(Yn, din, condn, grid), grid=grid))
    if a == 'VISp':
        # ---- SQ1: identity of the largest noise mode
        _, S, _, _, M, R = stats(Y, di, cond)
        lam, E = np.linalg.eigh(S); lam, E = lam[::-1], E[:, ::-1]
        def beta_of(gg):
            gc = gg - np.array([gg[cond == c].mean() for c in cond])          # within-condition centred gain
            return R.T @ gc / (gc @ gc)
        b = beta_of(g)
        cos = float(abs(E[:, 0] @ b) / np.linalg.norm(b))
        null = []
        for _ in range(N_PERM):
            gp = g.copy()
            for c in np.unique(cond):
                ix = np.where(cond == c)[0]; gp[ix] = g[rng.permutation(ix)]
            bp = beta_of(gp); null.append(abs(E[:, 0] @ bp) / np.linalg.norm(bp))
        run = RUN[m]; ok = np.isfinite(run)
        r['sq1'] = dict(cos=cos, null_mean=float(np.mean(null)), null_p95=float(np.percentile(null, 95)),
                        p_perm=float((np.sum(np.array(null) >= cos) + 1) / (N_PERM + 1)),
                        lam1_share=float(lam[0] / lam.sum()), corr_g_run=float(np.corrcoef(g[ok], run[ok])[0, 1]),
                        cv_beta=float(np.std(b) / abs(np.mean(b))) if np.mean(b) != 0 else None)
        # ---- SQ2: saturation in three versions (+ V1-only trial mask for the sanity check)
        cv, mv = area_data('VISp')
        Yv = X0[np.ix_(mv, cv)]; Yv = Yv[:, Yv.std(0) > 0]
        r['sq2'] = dict(orig_v1mask=saturation(Yv, DI[mv], COND[mv]),
                        orig=saturation(Y, di, cond), norm=saturation(Yn, din, condn))
        st = RUN[m] < 1.0
        if st.sum() >= MIN_STAT:
            Ys = Y[st]; Ys = Ys[:, Ys.std(0) > 0]
            r['sq2']['stationary'] = saturation(Ys, di[st], cond[st]); r['sq2']['n_stationary'] = int(st.sum())
        else:
            r['sq2']['n_stationary'] = int(st.sum())
        # ---- SQ3: mode decomposition on gain-normalised V1 (plug-in, full N)
        F, S, *_ = stats(Yn, din, condn)
        lam, E = np.linalg.eigh(S); lam, E = lam[::-1], E[:, ::-1]
        proj = (F @ E) ** 2                                               # (pairs, modes)
        info_mode = proj / lam                                            # info carried by each mode
        u = F / np.linalg.norm(F, axis=1, keepdims=True)
        par_mode = (u @ E) ** 2 * lam                                     # noise along u from each mode
        def share(x, k): return float(np.mean(x[:, :k].sum(1) / x.sum(1)))
        r['sq3_modes'] = {f'top{k}': dict(noise_var=float(lam[:k].sum() / lam.sum()), info=share(info_mode, k),
                                          par_noise=share(par_mode, k)) for k in (1, 3, 5, 10) if k <= N}
    result['areas'][a] = r
    print(sid, a, 'N', N, 'ref', kind, r.get('sq1', {}).get('cos'), flush=True)

json.dump(result, open(out, 'w'))
print('saved', out)
