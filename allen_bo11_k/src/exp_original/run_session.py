"""Agent B: K's original proposal (plan v1) on one BO1.1 session.
SQ1 scaling: R(N) = I_real / I_ind, slope + intercept of 1/R vs N, N*, curve_fit I = N/(a + eps N), jackknife over repeats.
SQ2 geometry: pooled-residual noise PCA; angle(PC1, dmu), angle(PC1, gain axis = mean response), PC1 variance share,
              noise variance along dmu vs N (real vs diagonal), information share of the top PCs.
SQ3 running: 4 versions (raw / speed regressed / within-area leave-one-out gain removed / stationary vs running).
E5: 8-way CV LDA accuracy vs N, real vs within-condition shuffle (raw only).
Usage: python -I run_session.py results/saturation/dg_<sid>.npz out.json
"""
import sys, json, numpy as np
from scipy.optimize import curve_fit
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.model_selection import StratifiedKFold, cross_val_score

SEED, N_ORD, N_ORD_JK, NMAX_CAP, MIN_UNITS, STAT_THR = 0, 50, 20, 100, 30, 1.0
GRID = [5, 10, 15, 20, 30, 40, 50, 60, 80, 100]
AREAS = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
rng = np.random.default_rng(SEED)
d = np.load(sys.argv[1], allow_pickle=True)
X0, AREA, ORI, TF, RUN, VALID = d['X'].astype(float), d['area'], d['ori'], d['tf'], d['run'], d['valid']
oris, tfs = np.unique(ORI), np.unique(TF)
NT, ND = len(tfs), len(oris)


def labels(m):
    di = np.searchsorted(oris, ORI[m]); ti = np.searchsorted(tfs, TF[m])
    cond = di * NT + ti
    rep = np.zeros(m.sum(), int)                       # repeat index = order of occurrence within condition
    for c in np.unique(cond):
        ix = np.where(cond == c)[0]; rep[ix] = np.arange(len(ix))
    return di, cond, rep


def residuals(Y, cond):
    M = {c: Y[cond == c].mean(0) for c in np.unique(cond)}
    return Y - np.array([M[c] for c in cond]), M


def pair_stats(Y, di, cond):
    """pair-specific (v1): for each adjacent pair, dmu (TF-averaged), residual covariance of the pair's trials, nu, T1, T2"""
    R, M = residuals(Y, cond)
    out = []
    for k in range(ND):
        k2 = (k + 1) % ND
        both = [t for t in range(NT) if (k * NT + t) in M and (k2 * NT + t) in M]
        if not both:
            continue
        dmu = np.mean([M[k2 * NT + t] - M[k * NT + t] for t in both], 0)
        sel = (di == k) | (di == k2)
        nu = sel.sum() - len(np.unique(cond[sel]))
        S = R[sel].T @ R[sel] / nu
        out.append(dict(dmu=dmu, S=S, nu=nu, T1=(di == k).sum(), T2=(di == k2).sum()))
    return out


def curves(P, perms, Nmax):
    """mean over pairs and orderings of bias-corrected I_real(n) and I_ind(n) (d'^2 units), n = 1..Nmax"""
    n = np.arange(1, Nmax + 1)
    Ir, Ii = np.zeros(Nmax), np.zeros(Nmax)
    for p in P:
        Sp = p['S'][perms[:, :, None], perms[:, None, :]] + 1e-9 * np.eye(Nmax)
        L = np.linalg.cholesky(Sp)
        z = np.linalg.solve(L, p['dmu'][perms][..., None])[..., 0]
        corr = n * (1 / p['T1'] + 1 / p['T2'])
        Ir += (np.cumsum(z ** 2, 1) * (p['nu'] - n - 1) / p['nu'] - corr).mean(0)
        di2 = p['dmu'] ** 2 / np.maximum(np.diag(p['S']), 1e-12) * (p['nu'] - 2) / p['nu'] - (1 / p['T1'] + 1 / p['T2'])
        Ii += np.cumsum(di2[perms], 1).mean(0)
    return Ir / len(P), Ii / len(P)


def law(N, a, eps):
    return N / (a + eps * N)


def sq1_readout(Ir, Ii, Nmax):
    g = np.array([x for x in GRID if x <= Nmax] + ([Nmax] if Nmax not in GRID else []))
    g = g[g >= 10]
    Rr = Ir[g - 1] / Ii[g - 1]
    ok = (Ir[g - 1] > 0) & (Ii[g - 1] > 0)
    out = dict(grid=g.tolist(), R=Rr.tolist(), I_real=Ir[g - 1].tolist(), I_ind=Ii[g - 1].tolist())
    if ok.sum() >= 3:
        A = np.c_[np.ones(ok.sum()), g[ok]]
        b = np.linalg.lstsq(A, 1 / Rr[ok], rcond=None)[0]
        out.update(intercept=float(b[0]), slope=float(b[1]),
                   Nstar=float((1 - b[0]) / b[1]) if b[1] > 0 and b[0] < 1 else None)
    try:   # unweighted fit on every n >= 5 (no subset-SD weights: fixes the smoke-test bug)
        n = np.arange(5, Nmax + 1); y = Ir[n - 1]
        p, _ = curve_fit(law, n, y, p0=[n[0] / max(y[0], 1e-3), 1e-3], bounds=([0, -1], [np.inf, 10]), maxfev=20000)
        out.update(fit_a=float(p[0]), fit_eps=float(p[1]))
    except Exception as e:
        out.update(fit_error=str(e))
    return out


def geometry(Y, di, cond, Nmax_sub):
    """pooled residual covariance (40 conditions): PC1 angles, PC1 share, info share of top PCs; sigma_par(N) per pair"""
    R, M = residuals(Y, cond)
    S = R.T @ R / (len(Y) - len(M))
    w, V = np.linalg.eigh(S); w, V = w[::-1], V[:, ::-1]; pc1 = V[:, 0]
    g = np.mean(list(M.values()), 0); g /= np.linalg.norm(g)
    ang_dmu, info1, info5 = [], [], []
    P = pair_stats(Y, di, cond)
    for p in P:
        u = p['dmu'] / np.linalg.norm(p['dmu'])
        ang_dmu.append(np.degrees(np.arccos(min(1, abs(u @ pc1)))))
        contrib = (V.T @ p['dmu']) ** 2 / np.maximum(w, 1e-9)
        info1.append(contrib[0] / contrib.sum()); info5.append(contrib[:5].sum() / contrib.sum())
    # noise variance along dmu vs N: real u'Su vs independent u'diag(S)u, subsets of the pair covariance
    perms = np.array([rng.permutation(Y.shape[1])[:Nmax_sub] for _ in range(N_ORD)])
    g_n = [x for x in GRID if x <= Nmax_sub]
    sr, si = np.zeros(len(g_n)), np.zeros(len(g_n))
    for p in P:
        for j, n in enumerate(g_n):
            for pr in perms:
                s = pr[:n]; u = p['dmu'][s]; u = u / np.linalg.norm(u); Ss = p['S'][np.ix_(s, s)]
                sr[j] += u @ Ss @ u; si[j] += u @ (np.diag(Ss) * u)
    k = len(P) * len(perms)
    return dict(ang_pc1_dmu=float(np.mean(ang_dmu)), ang_pc1_gain=float(np.degrees(np.arccos(min(1, abs(g @ pc1))))),
                pc1_var_share=float(w[0] / w.sum()), info_share_pc1=float(np.mean(info1)), info_share_top5=float(np.mean(info5)),
                sigpar_grid=g_n, sigpar_real=(sr / k).tolist(), sigpar_ind=(si / k).tolist())


def regress_speed(Y, cond, run):
    R, _ = residuals(Y, cond)
    r = np.nan_to_num(run - np.nanmean(run))
    beta = (r @ R) / max(r @ r, 1e-12)
    return Y - np.outer(r, beta)


def remove_gain_loo(Y, cond):
    """multiplicative gain, leave-one-neuron-out within the same area: g_t^(-i) = sum_{j!=i} r_tj / sum_{j!=i} mu_c(t)j"""
    _, M = residuals(Y, cond)
    Mu = np.array([M[c] for c in cond])
    num = Y.sum(1, keepdims=True) - Y; den = Mu.sum(1, keepdims=True) - Mu
    G = num / np.maximum(den, 1e-9)
    return Y / np.maximum(G, 1e-3), float(np.std(Y.sum(1) / np.maximum(Mu.sum(1), 1e-9)))


def run_version(Y, di, cond, rep, Nmax, jackknife=False):
    N = Y.shape[1]
    P = pair_stats(Y, di, cond)
    Nmax = int(min(Nmax, min(p['nu'] for p in P) // 2))   # Kafashan rule: trials >= N  ->  N_max = floor(nu/2)
    perms = np.array([rng.permutation(N)[:Nmax] for _ in range(N_ORD)])
    Ir, Ii = curves(P, perms, Nmax)
    out = sq1_readout(Ir, Ii, Nmax); out['Nmax'] = Nmax; out['nu_min'] = int(min(p['nu'] for p in P))
    if jackknife:   # check: I_ind from a within-condition shuffle instead of the analytic sum
        Ps = pair_stats(shuffle_within(Y, cond), di, cond)
        Is, _ = curves(Ps, perms, Nmax)
        o = sq1_readout(Ir, Is, Nmax)
        out['shufcheck'] = {k: o.get(k) for k in ('slope', 'intercept', 'R')}
        out['shufcheck']['I_shuf'] = o['I_ind']
    if jackknife and 'slope' in out:
        pj = perms[:N_ORD_JK]; sl, ic = [], []
        for r in np.unique(rep):
            m = rep != r
            Pj = pair_stats(Y[m], di[m], cond[m])
            o = sq1_readout(*curves(Pj, pj, Nmax), Nmax)
            if 'slope' in o:
                sl.append(o['slope']); ic.append(o['intercept'])
        nj = len(sl)
        if nj >= 3:
            out['slope_se_jk'] = float(np.sqrt((nj - 1) / nj * np.sum((np.array(sl) - np.mean(sl)) ** 2)))
            out['intercept_se_jk'] = float(np.sqrt((nj - 1) / nj * np.sum((np.array(ic) - np.mean(ic)) ** 2)))
    out['geometry'] = geometry(Y, di, cond, min(Nmax, 60))
    return out


def shuffle_within(Y, cond):
    Z = Y.copy()
    for c in np.unique(cond):
        ix = np.where(cond == c)[0]
        for j in range(Y.shape[1]):
            Z[ix, j] = Y[rng.permutation(ix), j]
    return Z


def lda_curve(Y, di, cond):
    out = {}
    Ys = shuffle_within(Y, cond)
    for n in [10, 20, 40, 80]:
        if n > Y.shape[1]:
            break
        acc_r, acc_s = [], []
        for _ in range(10):
            s = rng.choice(Y.shape[1], n, replace=False)
            cv = StratifiedKFold(5, shuffle=True, random_state=int(rng.integers(1e9)))
            acc_r.append(cross_val_score(LDA(solver='lsqr', shrinkage='auto'), Y[:, s], di, cv=cv).mean())
            acc_s.append(cross_val_score(LDA(solver='lsqr', shrinkage='auto'), Ys[:, s], di, cv=cv).mean())
        out[n] = dict(real=float(np.mean(acc_r)), shuf=float(np.mean(acc_s)))
    return out


res = dict(npz=sys.argv[1], areas={})
for a in AREAS:
    cols = AREA == a
    if cols.sum() < MIN_UNITS:
        continue
    m = VALID[:, cols].all(1)
    Y = X0[np.ix_(m, cols)]; Y = Y[:, Y.std(0) > 0]
    if Y.shape[1] < MIN_UNITS:
        continue
    di, cond, rep = labels(m); run = RUN[m]
    Nmax = min(Y.shape[1], NMAX_CAP)
    r = dict(N=int(Y.shape[1]), trials=int(len(Y)), frac_stationary=float(np.mean(run < STAT_THR)))
    r['raw'] = run_version(Y, di, cond, rep, Nmax, jackknife=True)
    r['speed_regressed'] = run_version(regress_speed(Y, cond, run), di, cond, rep, Nmax)
    Yg, gsd = remove_gain_loo(Y, cond)
    r['gain_removed'] = run_version(Yg, di, cond, rep, Nmax); r['gain_sd'] = gsd
    r['gain_running_corr'] = float(np.corrcoef(np.nan_to_num(run), Y.sum(1) / np.maximum(
        np.array([residuals(Y, cond)[1][c] for c in cond]).sum(1), 1e-9))[0, 1])
    # stationary vs running, trial counts balanced per direction
    st = run < STAT_THR
    mk = min(min((st & (di == k)).sum(), (~st & (di == k)).sum()) for k in range(ND))
    r['state_trials_per_dir'] = int(mk)
    if mk >= 15:
        for name, mask in [('stationary', st), ('running', ~st)]:
            keep = np.concatenate([rng.choice(np.where(mask & (di == k))[0], mk, replace=False) for k in range(ND)])
            keep.sort()
            try:
                r[name] = run_version(Y[keep], di[keep], cond[keep], rep[keep], Nmax)
            except Exception as e:
                r[name] = dict(error=str(e))
    r['lda'] = lda_curve(Y, di, cond)
    res['areas'][a] = r
    print(a, 'N', r['N'], 'slope', r['raw'].get('slope'), '+-', r['raw'].get('slope_se_jk'), 'icpt', r['raw'].get('intercept'), flush=True)

json.dump(res, open(sys.argv[2], 'w'))
print('saved', sys.argv[2])
