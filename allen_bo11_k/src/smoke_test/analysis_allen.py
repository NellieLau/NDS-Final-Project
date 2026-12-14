"""Allen DG smoke test: Fano/Goris, bias-corrected Fisher real vs shuffle, I(N) + 1/I = a/N + eps fit,
noise-PC angle, CV decoding, running control.  Usage: python -I analysis_allen.py allen_dg.npz out.json
"""
import sys, json, numpy as np
from scipy.optimize import curve_fit
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
from sklearn.model_selection import StratifiedKFold, cross_val_score

rng = np.random.default_rng(0)
d = np.load(sys.argv[1], allow_pickle=True)
X, area, ori, tf, run = d['X'].astype(float), d['area'], d['ori'], d['tf'], d['run']
VALID = d['valid']
X_all, ori_all, tf_all, run_all = X, ori, tf, run
DUR = 1.95
oris = np.unique(ori); tfs = np.unique(tf)
ncond = len(oris) * len(tfs)
def set_trials(m):
    global cond, dir_i, run
    o, t = ori_all[m], tf_all[m]; run = run_all[m]
    cond = np.array([np.where(oris == a)[0][0] * len(tfs) + np.where(tfs == b)[0][0] for a, b in zip(o, t)])
    dir_i = np.array([np.where(oris == a)[0][0] for a in o])
def area_data(a):
    cols = area == a
    m = VALID[:, cols].all(1)
    set_trials(m)
    Ya = X_all[np.ix_(m, cols)]
    return Ya[:, Ya.std(0) > 0], int(m.sum())
AREAS_ORDER = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']

def cond_means(Y):
    M = np.zeros((ncond, Y.shape[1]))
    for c in range(ncond):
        M[c] = Y[cond == c].mean(0)
    return M

def shuffle_within(Y):
    Z = Y.copy()
    for c in range(ncond):
        ix = np.where(cond == c)[0]
        for j in range(Y.shape[1]):
            Z[ix, j] = Y[rng.permutation(ix), j]
    return Z

def fisher_pairs(Y):
    """mean over the 8 adjacent direction pairs of bias-corrected d'^2 (Kanitscheider 2015)"""
    N = Y.shape[1]
    M = cond_means(Y)
    R = Y - M[cond]
    out, naive = [], []
    nd = len(oris)
    for k in range(nd):
        k2 = (k + 1) % nd
        sel = (dir_i == k) | (dir_i == k2)
        mu1 = M[k*len(tfs):(k+1)*len(tfs)].mean(0); mu2 = M[k2*len(tfs):(k2+1)*len(tfs)].mean(0)
        dmu = mu2 - mu1
        Rs = R[sel]; n = Rs.shape[0]; nu = n - 2*len(tfs)
        S = Rs.T @ Rs / nu
        T1 = (dir_i == k).sum(); T2 = (dir_i == k2).sum()
        try:
            dn = float(dmu @ np.linalg.solve(S, dmu))
        except np.linalg.LinAlgError:
            dn = np.nan
        naive.append(dn)
        out.append(dn * (nu - N - 1) / nu - N * (1 / T1 + 1 / T2))
    return float(np.nanmean(out)), float(np.nanmean(naive))

def noise_angle(Y):
    """angle between noise PC1 and signal direction; noise var along dmu real/shuffle"""
    M = cond_means(Y); R = Y - M[cond]
    S = np.cov(R.T); w, V = np.linalg.eigh(S); pc1 = V[:, -1]
    angs, ratios = [], []
    Sd = np.diag(np.diag(S))
    for k in range(len(oris)):
        k2 = (k + 1) % len(oris)
        dmu = M[k2*len(tfs):(k2+1)*len(tfs)].mean(0) - M[k*len(tfs):(k+1)*len(tfs)].mean(0)
        u = dmu / np.linalg.norm(dmu)
        angs.append(np.degrees(np.arccos(abs(u @ pc1))))
        ratios.append((u @ S @ u) / (u @ Sd @ u))
    # PC1 vs overall-gain direction (mean response vector)
    g = M.mean(0); g /= np.linalg.norm(g)
    return float(np.mean(angs)), float(np.mean(ratios)), float(np.degrees(np.arccos(abs(g @ pc1)))), float(w[-1] / w.sum())

def decode(Y):
    clf = LDA(solver='lsqr', shrinkage='auto')
    return float(cross_val_score(clf, Y, dir_i, cv=StratifiedKFold(5, shuffle=True, random_state=0)).mean())

def fano_goris(Y):
    C = Y * DUR
    M = np.array([C[cond == c].mean(0) for c in range(ncond)]); V = np.array([C[cond == c].var(0, ddof=1) for c in range(ncond)])
    ok = M >= 1
    fano = float(np.nanmean(np.where(ok, V / np.where(M > 0, M, 1), np.nan)))
    sg = []
    for j in range(C.shape[1]):
        m, v = M[:, j], V[:, j]
        if (m >= 1).sum() >= 5:
            sg.append(np.sum((v - m) * m**2) / np.sum(m**4))
    return fano, float(np.median(sg)) if sg else None

def regress_running(Y):
    M = cond_means(Y); R = Y - M[cond]
    r = run - np.nanmean(run); r = np.nan_to_num(r)
    beta = (r @ R) / (r @ r)
    return Y - np.outer(r, beta), float(np.mean(np.abs(np.corrcoef(np.c_[r, R].T)[0, 1:])))

res = {'n_trials': int(len(ori)), 'per_area': {}, 'curves': {}}
areas = [a for a in AREAS_ORDER if (area == a).sum() >= 30] + \
        [a for a in np.unique(area) if a not in AREAS_ORDER and (area == a).sum() >= 30 and a.startswith(('VIS', 'LG', 'LP'))]
res['unit_counts'] = {a: int((area == a).sum()) for a in np.unique(area)}
print('areas used', areas)
for a in areas:
    Ya, ntr = area_data(a)
    na = Ya.shape[1]
    fano, sg = fano_goris(Ya)
    # N = 30 comparison with the friend's numbers (10 random subsets)
    rr, dr, ds, dec_r, dec_s, rr_run = [], [], [], [], [], []
    Yrun, runcorr = regress_running(Ya)
    for rep in range(10):
        sub = rng.choice(na, 30, replace=False)
        Y = Ya[:, sub]; Ysh = shuffle_within(Y)
        fr, fr_naive = fisher_pairs(Y); fs, fs_naive = fisher_pairs(Ysh)
        rr.append(fr / fs); dr.append([fr, fr_naive]); ds.append([fs, fs_naive])
        dec_r.append(decode(Y)); dec_s.append(decode(Ysh))
        Yq = Yrun[:, sub]; rr_run.append(fisher_pairs(Yq)[0] / fisher_pairs(shuffle_within(Yq))[0])
    dr = np.array(dr); ds = np.array(ds)
    ang, nratio, gang, pc1frac = noise_angle(Ya)
    res['per_area'][a] = dict(n_units=na, n_trials=ntr, fano=fano, sigma_G2=sg,
        fisher_ratio_bc=float(np.mean(rr)), fisher_ratio_bc_sd=float(np.std(rr)),
        fisher_ratio_naive=float(np.mean(dr[:, 1] / ds[:, 1])),
        d2_real_bc=float(dr[:, 0].mean()), d2_shuf_bc=float(ds[:, 0].mean()),
        dec_real=float(np.mean(dec_r)), dec_shuf=float(np.mean(dec_s)),
        fisher_ratio_bc_running_removed=float(np.mean(rr_run)), mean_abs_corr_running=runcorr,
        noisePC1_vs_signal_deg=ang, noise_along_signal_real_over_diag=nratio,
        noisePC1_vs_gain_deg=gang, noisePC1_var_frac=pc1frac)
    print(a, json.dumps(res['per_area'][a]))

# ---- I(N) curves for areas with enough units
def law(N, a, eps): return N / (a + eps * N)
for a in areas:
    Ya, ntr = area_data(a); na = Ya.shape[1]
    nmax = min(na, 100)
    if nmax < 50: continue
    grid = [n for n in [5, 10, 15, 20, 30, 40, 50, 60, 80, 100] if n <= nmax]
    if grid[-1] != nmax: grid.append(nmax)
    cur = {'N': grid, 'real': [], 'real_sd': [], 'shuf': [], 'shuf_sd': []}
    for n in grid:
        reps = 30 if n < nmax else 5
        vr, vs = [], []
        for rep in range(reps):
            sub = rng.choice(na, n, replace=False); Y = Ya[:, sub]
            vr.append(fisher_pairs(Y)[0]); vs.append(fisher_pairs(shuffle_within(Y))[0])
        cur['real'].append(float(np.mean(vr))); cur['real_sd'].append(float(np.std(vr)))
        cur['shuf'].append(float(np.mean(vs))); cur['shuf_sd'].append(float(np.std(vs)))
    Ng = np.array(grid, float)
    for key in ['real', 'shuf']:
        y = np.array(cur[key]); sd = np.maximum(np.array(cur[key + '_sd']), 1e-3)
        try:
            p, pc = curve_fit(law, Ng, y, p0=[Ng[0] / max(y[0], 1e-3), 0.01], sigma=sd, bounds=([0, -1], [np.inf, 10]))
            pe = np.sqrt(np.diag(pc))
            yhat = law(Ng, *p); r2 = 1 - np.sum((y - yhat)**2) / np.sum((y - y.mean())**2)
            # eps = 0 (linear) comparison
            a0 = np.sum(y * Ng / sd**2) / np.sum(Ng**2 / sd**2); y0 = Ng * a0
            chi1 = np.sum(((y - yhat) / sd)**2); chi0 = np.sum(((y - y0) / sd)**2)
            cur[key + '_fit'] = dict(a=float(p[0]), eps=float(p[1]), eps_se=float(pe[1]), r2=float(r2),
                                     I_inf=float(1 / p[1]) if p[1] > 0 else None,
                                     dAIC_linear_minus_sat=float((chi0 + 2) - (chi1 + 4)))
        except Exception as e:
            cur[key + '_fit'] = {'error': str(e)}
    res['curves'][a] = cur
    print('curve', a, json.dumps({k: v for k, v in cur.items() if k.endswith('fit')}))

json.dump(res, open(sys.argv[2], 'w'), indent=1)
