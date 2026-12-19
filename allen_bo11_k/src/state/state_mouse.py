"""EXPLORATORY. Does outside-V1 shared state change V1's sensory representation / readout beyond the fitted
heterogeneous gain model?  One mouse: real data + matched simulations.  Usage: python -I src/state/state_mouse.py <sid> [pilot]

State (never from V1 or decoding): outside-V1 reference units (Plan C choice: non-visual, else visual outside V1).
  encoding: Plan C g_hat (training trials only, as in gain_models.py), within-condition centred -> continuous state dg
  decoding: label-free s_t = sum_j x_tj / sum_j mean_j (global means, no stimulus label); high/low = median split of s
1 ENCODING (continuous state). Within-condition residual r - mu_i(s) on dg x design, per neuron:
    MIX (existing model)  b_i(s) = beta_i + k_i mu_i(s)
    INT (extension)       b_i(s) = beta_i + k_i mu_i(s) + sum_m c_im phi_m(s); phi = 4 direction harmonics + 4 TF contrasts
    ridge on c only, lambda chosen by inner 4-fold CV inside each training set (lambda = inf -> MIX).
    Outer: 5-fold condition-stratified CV x 3 (12 training trials / condition). Score: held-out R2 of within-condition
    variance (vs condition mean), pooled over neurons; statistic dR2 = R2_INT - R2_MIX.
2/3 DECODING raw responses. Binary adjacent-pair tasks: 8 direction pairs (balanced over TF), 4 TF pairs (balanced over
    direction); counts matched per (class x balancing level) across classes AND states; per cell half train / half test.
    Decoders (shrinkage LDA, features z-scored with training statistics only), identical training size, identical tests:
      Wh / Wl  trained in high / low state;  P pooled (same n, half each state);  SA pooled, weights depend on state
      (features [z, z*s~]);  G gain-only ([s~]).  Metric d' = sqrt(2) Phi^-1(AUC) on held-out trials.
    Splits: state (primary), session time early/late (drift control), state residualised on running + time (confound control).
FROZEN after the 2-mouse pilot (2026-12-19). Primary per-mouse statistics, each compared with the matched gain-only
simulation (base) across mice: (1) dR2 = R2_INT - R2_MIX; (2) blocked-split dv-d': generalisation gap, SA - P, W - P per task,
gain-only G; (3) log(d'_high / d'_low) per task (own-state decoders) and its TF - direction difference.  Pilot changes made
before freezing (estimability, not significance): AUC-d' hit its ceiling for direction -> decision-value d' primary;
random within-state splits share temporal neighbours (state lag-1 autocorrelation 0.7-0.9) -> blocked splits primary;
added MIX+mu^2 (rate-nonlinear gain) control, per-condition gain-measurement noise in the simulation, residual-state
(running + time removed) and time-as-state checks, and a drift-controlled comparison INTD - MIXD (both models include
neuron-specific and stimulus-specific linear session-time terms; the time-as-state comparator showed stimulus x time
effects as large as stimulus x state effects in the pilot).
SIMULATIONS (same pipeline): fitted MIX gain (disattenuated by R_full) on the real mu and real g_hat time course,
    real residual covariance (non-gain shared noise kept), Poisson-like state-dependent noise scaling, measured gain with
    the real reliability (corr_g; cross-area rho_x as sensitivity); decoding state = measured gain x real stimulus-locked
    factor of s.  Positive control: + a * kbar * D_i(s) * dg, D = TF-tuning component of mu (known feature-specific retuning).
"""
import sys, json, time
import numpy as np
from scipy.stats import norm, rankdata, spearmanr
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis as LDA
sys.path.insert(0, 'src/exp_factors')
from common import conditions, gain_estimate, VISUAL, spline_basis

sid = sys.argv[1]
MODE = sys.argv[2] if len(sys.argv) > 2 else 'main'          # main | pilot | posthoc
PILOT = MODE == 'pilot'
rng = np.random.default_rng([77, int(sid)])
T0 = time.time()

# ---------------------------------------------------------------- data
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
v1 = AREA == 'VISp'; m = VALID[:, v1].all(1)
Y = X[np.ix_(m, v1)]; Y = Y[:, Y.std(0) > 0]
di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
ti = cond % n_tf
NC = n_ori * n_tf; T, N = Y.shape
ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
if ref.sum() < 20:
    ref = np.isin(AREA, VISUAL) & ~v1 & VALID[m].all(0)
Xref = X[np.ix_(m, ref)]
t0 = d['t0'][m].astype(float)
run = d['run'][m].astype(float); run = np.where(np.isfinite(run), run, np.nanmedian(run))
assert np.array_equal(cond, di * n_tf + ti)

# stimulus basis for the INT model (conditions x 8), centred and scaled
th = 2 * np.pi * np.arange(n_ori) / n_ori
Fd = np.c_[np.cos(th), np.sin(th), np.cos(2 * th), np.sin(2 * th)]
Ft = np.eye(n_tf)[:, 1:] - 1 / n_tf
PHI = np.array([np.r_[Fd[c // n_tf], Ft[c % n_tf]] for c in range(NC)])
PHI = (PHI - PHI.mean(0)) / PHI.std(0)


def cmeans(Z, idx, cc=None):
    cc = cond if cc is None else cc
    M = np.zeros((NC,) + Z.shape[1:])
    for c in np.unique(cc[idx]):
        M[c] = Z[idx][cc[idx] == c].mean(0)
    return M


def strat_folds(k, rr, blocked=False):
    f = np.zeros(T, int)
    if blocked:                                   # contiguous blocks in session time
        return np.minimum((rankdata(t0) - 1) * k // T, k - 1).astype(int)
    for c in np.unique(cond):
        ix = rr.permutation(np.flatnonzero(cond == c)); f[ix] = (np.arange(len(ix)) + rr.integers(k)) % k
    return f


# ---------------------------------------------------------------- 1 encoding
LAMS = [0.01, 0.1, 1.0, 10.0, 100.0, np.inf]


def enc_fit(Yt, ct, gt, lam, quad=False, zt=None, lam_d=np.inf):
    """per-neuron within-condition regression on the condition-centred state dg (and optionally session time dz):
    r - mu_i(s) = [beta_i + k_i mu_i(s) (+ k2_i mu_i(s)^2/scale if quad) (+ sum_m c_im phi_m(s), ridge lam)] dg
                  [+ (d_i + sum_m e_im phi_m(s), ridge lam_d) dz   if zt is given]          (lam = inf: term omitted)"""
    mu = np.zeros((NC, Yt.shape[1])); gb = np.zeros(NC); zb = np.zeros(NC)
    for c in np.unique(ct):
        mu[c] = Yt[ct == c].mean(0); gb[c] = gt[ct == c].mean()
        if zt is not None:
            zb[c] = zt[ct == c].mean()
    sc = np.maximum(np.abs(mu).max(0), 1e-9)
    dg = gt - gb[ct]; R = Yt - mu[ct]
    cols = [np.broadcast_to(dg[:, None], R.shape), dg[:, None] * mu[ct]]
    if quad:
        cols.append(dg[:, None] * mu[ct] ** 2 / sc)
    if zt is not None:
        dz = zt - zb[ct]; cols.append(np.broadcast_to(dz[:, None], R.shape))
    Z = np.stack(cols, -1)
    G = np.einsum('tnp,tnq->npq', Z, Z); r = np.einsum('tnp,tn->np', Z, R)
    blocks = []
    if not np.isinf(lam):
        blocks.append((dg[:, None] * PHI[ct], lam))
    if zt is not None and not np.isinf(lam_d):
        blocks.append((dz[:, None] * PHI[ct], lam_d))
    if blocks:
        A = np.hstack([x for x, _ in blocks]); AA = A.T @ A
        pen = np.concatenate([np.full(x.shape[1], l_ * np.mean((x * x).sum(0))) for x, l_ in blocks])
        ZA = np.einsum('tnp,tm->npm', Z, A)
        G = np.concatenate([np.concatenate([G, ZA], 2),
                            np.concatenate([ZA.transpose(0, 2, 1), np.broadcast_to(AA + np.diag(pen), (len(G),) + AA.shape)], 2)], 1)
        r = np.concatenate([r, (A.T @ R).T], 1)
    G = G + 1e-9 * np.eye(G.shape[1])[None]
    return dict(mu=mu, gb=gb, zb=zb, sc=sc, quad=quad, drift=zt is not None, int=not np.isinf(lam),
                dint=zt is not None and not np.isinf(lam_d), w=np.linalg.solve(G, r[..., None])[..., 0])


def enc_pred(P, ct, g, z=None):
    mu = P['mu'][ct]; dg = (g - P['gb'][ct])[:, None]; w = P['w']
    b = w[:, 0][None] + w[:, 1][None] * mu; j = 2
    if P['quad']:
        b = b + w[:, 2][None] * mu ** 2 / P['sc'][None]; j = 3
    out_ = mu.copy()
    if P['drift']:
        dz = (z - P['zb'][ct])[:, None]; out_ = out_ + w[:, j][None] * dz; j += 1
    if P['int']:
        b = b + PHI[ct] @ w[:, j:j + PHI.shape[1]].T; j += PHI.shape[1]
    if P['dint']:
        out_ = out_ + (PHI[ct] @ w[:, j:j + PHI.shape[1]].T) * dz
    return out_ + b * dg


ENC = dict(MIX=False, MIXQ=True)          # unpenalised models; INT / INTQ add the ridge stimulus basis to them


def inner_folds(tr):
    fi = np.zeros(len(tr), int)
    for c in np.unique(cond[tr]):
        ix = rng.permutation(np.flatnonzero(cond[tr] == c)); fi[ix] = np.arange(len(ix)) % 4
    return fi


def encoding(Yd, gfun, reps=3, k=5, blocked=False, z=None):
    """z is None: MIX, MIXQ, INT, INTQ.  z given (session time): drift-controlled MIXD (= MIX + drift terms, lam_d by inner
    CV) and INTD (= MIXD + stimulus x state basis, lam by inner CV with lam_d fixed)."""
    names = ('MIX', 'MIXQ', 'INT', 'INTQ') if z is None else ('MIX', 'MIXD', 'INTD')
    sse = dict(M0=0.0, **{n_: 0.0 for n_ in names}); lam_sel = {'INT': [], 'INTQ': [], 'INTD': [], 'D': []}
    for rep in range(1 if blocked else reps):
        f = strat_folds(k, rng, blocked)
        for j in range(k):
            tr, te = np.flatnonzero(f != j), np.flatnonzero(f == j)
            g_tr, g_te = gfun(tr, te)
            fi = inner_folds(tr)
            sse['M0'] += ((Yd[te] - cmeans(Yd, tr)[cond[te]]) ** 2).sum()
            sse['MIX'] += ((Yd[te] - enc_pred(enc_fit(Yd[tr], cond[tr], g_tr, np.inf), cond[te], g_te)) ** 2).sum()

            def inner_cv(fitkw_fn):
                sc_ = np.zeros(len(LAMS))
                for jj in range(4):
                    a, b = np.flatnonzero(fi != jj), np.flatnonzero(fi == jj)
                    for li, lam in enumerate(LAMS):
                        kw = fitkw_fn(lam)
                        P = enc_fit(Yd[tr][a], cond[tr][a], g_tr[a], zt=None if z is None else z[tr][a], **kw)
                        sc_[li] += ((Yd[tr][b] - enc_pred(P, cond[tr][b], g_tr[b], None if z is None else z[tr][b])) ** 2).sum()
                return LAMS[int(np.argmin(sc_))]
            if z is None:
                sse['MIXQ'] += ((Yd[te] - enc_pred(enc_fit(Yd[tr], cond[tr], g_tr, np.inf, True), cond[te], g_te)) ** 2).sum()
                for name, q in (('INT', False), ('INTQ', True)):
                    lam = inner_cv(lambda l_: dict(lam=l_, quad=q)); lam_sel[name].append(lam)
                    sse[name] += ((Yd[te] - enc_pred(enc_fit(Yd[tr], cond[tr], g_tr, lam, q), cond[te], g_te)) ** 2).sum()
            else:
                lam_d = inner_cv(lambda l_: dict(lam=np.inf, lam_d=l_)); lam_sel['D'].append(lam_d)
                lam = inner_cv(lambda l_: dict(lam=l_, lam_d=lam_d)); lam_sel['INTD'].append(lam)
                for name, l_ in (('MIXD', np.inf), ('INTD', lam)):
                    P = enc_fit(Yd[tr], cond[tr], g_tr, l_, zt=z[tr], lam_d=lam_d)
                    sse[name] += ((Yd[te] - enc_pred(P, cond[te], g_te, z[te])) ** 2).sum()
    r2 = {mm: 1 - sse[mm] / sse['M0'] for mm in names}
    res = {f'R2_{mm}': v for mm, v in r2.items()}
    if z is None:
        res.update(dR2=r2['INT'] - r2['MIX'], dR2_Q=r2['MIXQ'] - r2['MIX'], dR2_IQ=r2['INTQ'] - r2['MIXQ'],
                   frac_lam_inf=float(np.mean(np.isinf(lam_sel['INT']))), frac_lam_inf_Q=float(np.mean(np.isinf(lam_sel['INTQ']))))
    else:
        res.update(dR2_D=r2['INTD'] - r2['MIXD'], drift_gain=r2['MIXD'] - r2['MIX'],
                   frac_lam_inf=float(np.mean(np.isinf(lam_sel['INTD']))), frac_lamd_inf=float(np.mean(np.isinf(lam_sel['D']))))
    return res


def g_real(tr, te):
    g_tr = np.clip(gain_estimate(Xref[tr], cond[tr]), 0.1, None)
    Mr = cmeans(Xref, tr)
    return g_tr, np.clip(Xref[te].sum(1) / np.maximum(Mr[cond[te]].sum(1), 1e-9), 0.1, None)


# ---------------------------------------------------------------- 2/3 decoding
TASKS = [('dir', a, (a + 1) % n_ori) for a in range(n_ori)] + [('tf', a, a + 1) for a in range(n_tf - 1)]


def dprime(dv, y):
    """(decision-value d' = mean difference / pooled SD of held-out decision values  [primary, no ceiling],
        AUC d' = sqrt(2) Phi^-1(AUC), AUC clipped to [0.01, 0.99]  [secondary, ceiling 3.29])"""
    r = rankdata(dv); n1 = y.sum(); n0 = len(y) - n1
    auc = (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    sp = np.sqrt((dv[y == 1].var(ddof=1) + dv[y == 0].var(ddof=1)) / 2)
    return float((dv[y == 1].mean() - dv[y == 0].mean()) / max(sp, 1e-12)), float(np.sqrt(2) * norm.ppf(np.clip(auc, 0.01, 0.99)))


def lda_dv(Xtr, ytr, Xte):
    mu, sd = Xtr.mean(0), Xtr.std(0); sd = np.where(sd > 1e-9, sd, 1.0)
    clf = LDA(solver='lsqr', shrinkage='auto').fit((Xtr - mu) / sd, ytr)
    return clf.decision_function((Xte - mu) / sd)


DECS = ['Wh', 'Wl', 'P', 'SA', 'G']


def decoding(Yd, s, grp, nres, blocked=False):
    """grp: 0/1 per trial (label-free). Returns {task: {dec@teststate: mean dv-d', auc_dec@teststate: mean AUC-d'}, n_pairs, n_train}"""
    out = {}
    blk = np.minimum((rankdata(t0) - 1) * 8 // T, 7).astype(int)
    for task in ('dir', 'tf'):
        acc = {f'{dd}@{h}': [] for dd in DECS for h in (0, 1)}; ntr = []; npair = 0
        for (tk, a, b) in [x for x in TASKS if x[0] == task]:
            cls = di if task == 'dir' else ti; bal = ti if task == 'dir' else di
            sel = np.flatnonzero((cls == a) | (cls == b))
            ok_pair = False
            for r_ in range(nres):
                par = r_ % 2
                tr = {0: [], 1: []}; te = {0: [], 1: []}; ptr = []
                for lv in np.unique(bal[sel]):
                    cells = {(c_, h): sel[(cls[sel] == c_) & (bal[sel] == lv) & (grp[sel] == h)] for c_ in (a, b) for h in (0, 1)}
                    if blocked:
                        trp = {kk: v[blk[v] % 2 == par] for kk, v in cells.items()}
                        tep = {kk: v[blk[v] % 2 != par] for kk, v in cells.items()}
                        n1, n2 = min(len(v) for v in trp.values()), min(len(v) for v in tep.values())
                        if n1 < 1 or n2 < 1:
                            continue
                        pick = {kk: (rng.permutation(trp[kk])[:n1], rng.permutation(tep[kk])[:n2]) for kk in cells}
                    else:
                        n = min(len(v) for v in cells.values())
                        if n < 2:
                            continue
                        n1 = n - n // 2
                        pick = {}
                        for kk, v in cells.items():
                            pv = rng.permutation(v)[:n]; pick[kk] = (pv[:n1], pv[n1:])
                    for (c_, h), (x1, x2) in pick.items():
                        tr[h] += list(x1); te[h] += list(x2)
                    for c_ in (a, b):                    # pooled training: same count per cell, drawn from both states
                        both = np.r_[pick[(c_, 0)][0], pick[(c_, 1)][0]]
                        ptr += list(rng.permutation(both)[:len(pick[(c_, 0)][0])])
                tr = {h: np.array(v, int) for h, v in tr.items()}; te = {h: np.array(v, int) for h, v in te.items()}
                ptr = np.array(ptr, int)
                if min(len(tr[0]), len(tr[1]), len(te[0]), len(te[1])) < 6 or \
                        len(np.unique(cls[te[0]])) < 2 or len(np.unique(cls[te[1]])) < 2:
                    continue
                ok_pair = True; ntr.append(len(tr[1]))
                y = lambda ix: (cls[ix] == b).astype(int)
                ss = (s - s[ptr].mean()) / s[ptr].std()
                feats = dict(Wh=(Yd, tr[1]), Wl=(Yd, tr[0]), P=(Yd, ptr), SA=(np.c_[Yd, Yd * ss[:, None]], ptr), G=(ss[:, None], ptr))
                for dd, (F, itr) in feats.items():
                    for h in (0, 1):
                        acc[f'{dd}@{h}'].append(dprime(lda_dv(F[itr], y(itr), F[te[h]]), y(te[h])))
            npair += ok_pair
        out[task] = {k_: float(np.mean([x[0] for x in v])) if v else np.nan for k_, v in acc.items()}
        out[task].update({'auc_' + k_: float(np.mean([x[1] for x in v])) if v else np.nan for k_, v in acc.items()})
        out[task].update(n_pairs=npair, n_train=float(np.mean(ntr)) if ntr else 0.0)
    return out


def label_free_state(Xr):
    return Xr.sum(1) / Xr.mean(0).sum()


# ---------------------------------------------------------------- real data
s_real = label_free_state(Xref)
g_full = np.clip(gain_estimate(Xref, cond), 0.1, None)
grp_state = (s_real >= np.median(s_real)).astype(int)
grp_time = (t0 >= np.median(t0)).astype(int)
B = np.c_[np.ones(T), run, run ** 2, spline_basis(t0)]
s_res = s_real - B @ np.linalg.lstsq(B, s_real, rcond=None)[0]
grp_res = (s_res >= np.median(s_res)).astype(int)
cm_s = np.array([s_real[cond == c].mean() for c in range(NC)])
tz = (t0 - t0.mean()) / t0.std()


def g_resid(tr, te):          # state with running (linear + quadratic) and session-time spline removed (fit on training trials)
    g_tr, g_te = g_real(tr, te)
    cf = np.linalg.lstsq(B[tr], g_tr, rcond=None)[0]
    return g_tr - B[tr] @ cf + g_tr.mean(), g_te - B[te] @ cf + g_tr.mean()


def g_time(tr, te):           # drift comparator: session time in place of state
    return 1 + 0.2 * tz[tr], 1 + 0.2 * tz[te]


out = dict(session=sid, N=int(N), T=int(T), pilot=PILOT,
           confounds=dict(s_run=float(spearmanr(s_real, run).correlation), s_t0=float(spearmanr(s_real, t0).correlation),
                          s_ghat_within=float(np.corrcoef(s_real - cm_s[cond], g_full - np.array([g_full[cond == c].mean() for c in range(NC)])[cond])[0, 1]),
                          s_stim_share=float(np.var(cm_s[cond]) / np.var(s_real)),
                          s_autocorr1=float(np.corrcoef(s_real[np.argsort(t0)][:-1], s_real[np.argsort(t0)][1:])[0, 1]),
                          state_time_overlap=float(np.mean(grp_state == grp_time)), run_high_vs_low=float(run[grp_state == 1].mean() - run[grp_state == 0].mean())))
NRES = 20
if MODE != 'posthoc':
  out['real'] = dict(enc=encoding(Y, g_real), dec_state=decoding(Y, s_real, grp_state, NRES),
                   dec_time=decoding(Y, s_real, grp_time, NRES), dec_resid=decoding(Y, s_res, grp_res, NRES),
                   enc_blocked=encoding(Y, g_real, blocked=True), enc_resid=encoding(Y, g_resid), enc_time=encoding(Y, g_time), enc_drift=encoding(Y, g_real, z=tz),
                   dec_state_blocked=decoding(Y, s_real, grp_state, NRES, blocked=True))
  print(sid, 'real done %.0fs' % (time.time() - T0), flush=True)

# ---------------------------------------------------------------- simulations
rel = json.load(open('results/calib/ghat_reliability.json'))[sid]
rho_x = json.load(open(f'results/prof/sim/sim_{sid}.json'))['rho_x']
mu = cmeans(Y, np.arange(T)); gb = np.array([g_full[cond == c].mean() for c in range(NC)])
Pf = enc_fit(Y, cond, g_full, np.inf); beta, kk = Pf['w'][:, 0], Pf['w'][:, 1]
resid = Y - enc_pred(Pf, cond, g_full)
resid -= cmeans(resid, np.arange(T))[cond]
Sig = resid.T @ resid / (T - NC)
Lc = np.linalg.cholesky(Sig + 1e-6 * np.trace(Sig) / N * np.eye(N))
gbar = g_full.mean(); g_true = gbar + np.sqrt(rel['R_full']) * (g_full - gbar)
dg_true = g_true - np.array([g_true[cond == c].mean() for c in range(NC)])[cond]
bcoef = (beta[None] + kk[None] * mu) / rel['R_full']                # disattenuated
kbar = float(np.median(kk)) / rel['R_full']
Dtf = mu - np.repeat(mu.reshape(n_ori, n_tf, N).mean(1), n_tf, axis=0)   # TF-tuning component
mu_t = np.maximum(mu, 0.05 * mu.max(0, keepdims=True) + 1e-6)
c_s = cm_s / gb                                                    # stimulus-locked factor of the label-free state
sd_g = g_true.std()
nv = np.zeros(NC)                                                  # per-condition measurement-noise variance of g_hat
for _ in range(20):
    pa = rng.permutation(Xref.shape[1]); A_, B_ = pa[:len(pa) // 2], pa[len(pa) // 2:]
    dAB = gain_estimate(Xref[:, A_], cond) - gain_estimate(Xref[:, B_], cond)
    nv += np.array([dAB[cond == c].var() for c in range(NC)]) / 4 / 20
w_c = nv / nv.mean()
if MODE == 'posthoc':
    # POST HOC, after the frozen 30-mouse run. (a) time-balanced state split (median split of s within each of 8 session-time
    # blocks, so both states have the same time composition; real + matched simulations); (b) which stimulus features carry
    # the extra encoding terms (direction harmonics only / TF contrasts only); (c) does subtracting the extra terms change the
    # Plan C information estimate (cross-fitted MIX- vs INT-based subtraction, same 10 folds as sub10, shuffled-g control).
    sys.path.insert(0, 'src/prof')
    from repro_c import plan_c_inputs
    from common import stats, curves, fit_q
    from subcorr import correct_v2, kfolds
    BLK = np.minimum((rankdata(t0) - 1) * 8 // T, 7).astype(int)

    def tb_split(v):
        gg = np.zeros(T, int)
        for b_ in range(8):
            ix = BLK == b_; gg[ix] = v[ix] >= np.median(v[ix])
        return gg
    ph = dict(session=sid)
    g_tb = tb_split(s_real)
    ph['tb_overlap_time'] = float(np.mean(g_tb == grp_time)); ph['tb_overlap_state'] = float(np.mean(g_tb == grp_state))
    ph['real_tb'] = decoding(Y, s_real, g_tb, NRES, blocked=True)
    print(sid, 'tb done %.0fs' % (time.time() - T0), flush=True)
    PHI_full = PHI.copy()
    for nm_, cols_ in (('dir', slice(0, 4)), ('tf', slice(4, None))):
        PHI = PHI_full[:, cols_]
        ph[f'enc_{nm_}'] = encoding(Y, g_real)
    PHI = PHI_full
    print(sid, 'enc split done %.0fs' % (time.time() - T0), flush=True)

    Pc = plan_c_inputs(sid)
    assert np.allclose(Pc['Y'], Y) and np.array_equal(Pc['cond'], cond) and np.allclose(Pc['g'], g_full)
    F10 = kfolds(cond, 10, np.random.default_rng([int(sid), 21]))

    def sub_model(gg, use_int):
        out_ = Y.copy(); lams = []
        gsa = np.array([gg[cond == c].mean() for c in range(NC)])
        for j in np.unique(F10):
            tr, te = np.flatnonzero(F10 != j), np.flatnonzero(F10 == j)
            lam = np.inf
            if use_int:
                fi = inner_folds(tr); sc_ = np.zeros(len(LAMS))
                for jj in range(4):
                    a, b = np.flatnonzero(fi != jj), np.flatnonzero(fi == jj)
                    for li, l_ in enumerate(LAMS):
                        P_ = enc_fit(Y[tr][a], cond[tr][a], gg[tr][a], l_)
                        sc_[li] += ((Y[tr][b] - enc_pred(P_, cond[tr][b], gg[tr][b])) ** 2).sum()
                lam = LAMS[int(np.argmin(sc_))]; lams.append(lam)
            P_ = enc_fit(Y[tr], cond[tr], gg[tr], lam)
            ct = cond[te]; w = P_['w']
            bb = w[:, 0][None] + w[:, 1][None] * P_['mu'][ct]
            if P_['int']:
                bb = bb + PHI[ct] @ w[:, 2:].T
            out_[te] = Y[te] - bb * (gg[te] - gsa[ct])[:, None]        # g centred on all-trial condition means, as correct_v2
        return out_, lams
    gsh = g_full.copy()
    for c in range(NC):
        ix = np.flatnonzero(cond == c); gsh[ix] = g_full[rng.permutation(ix)]
    MS = dict(orig=Y, sub10=correct_v2(Y, cond, g_full, F10, 'sub', False, NC), subMIX=sub_model(g_full, False)[0])
    MS['subINT'], lams_int = sub_model(g_full, True)
    MS['subMIX_sh'] = sub_model(gsh, False)[0]; MS['subINT_sh'] = sub_model(gsh, True)[0]
    F0 = stats(Y, di, cond, n_ori, n_tf)[0]
    ph['corr'] = {}
    for nm_, Z in MS.items():
        Fz, S, nu, Tz = stats(Z, di, cond, n_ori, n_tf); Im = curves(Fz, S, nu, Tz, Pc['perms'])
        ph['corr'][nm_] = dict(q=float(fit_q(Im)[0]), I_end=float(Im[-1]), I10=float(Im[9]),
                               signal_err=float(np.linalg.norm(Fz - F0) / np.linalg.norm(F0)))
    ph['corr_lam_inf_frac'] = float(np.mean(np.isinf(lams_int)))
    print(sid, 'correction done %.0fs' % (time.time() - T0), flush=True)
    ph['sim_tb'] = {}
    for sc, (rho, a) in dict(base=(rel['corr_g'], 0.0), pc10=(rel['corr_g'], 1.0)).items():
        reps = []
        for rep in range(3):
            mean = mu[cond] + bcoef[cond] * dg_true[:, None] + a * kbar * Dtf[cond] * dg_true[:, None]
            scale = np.sqrt(np.clip(mean / mu_t[cond], 0.1, 3.0))
            Ys = mean + (rng.standard_normal((T, N)) @ Lc.T) * scale
            gm = np.clip(g_true + rng.standard_normal(T) * sd_g * np.sqrt((1 / rho ** 2 - 1) * w_c[cond]), 0.1, None)
            ss = gm * c_s[cond]
            reps.append(decoding(Ys, ss, tb_split(ss), 10, blocked=True))
        ph['sim_tb'][sc] = reps
    ph['seconds'] = time.time() - T0
    json.dump(ph, open(f'results/state/posthoc_{sid}.json', 'w'))
    print('saved posthoc', sid, '%.0fs' % ph['seconds'])
    sys.exit(0)
SCEN = dict(base=(rel['corr_g'], 0.0), base_x=(rho_x, 0.0), pc05=(rel['corr_g'], 0.5), pc10=(rel['corr_g'], 1.0))
out['sim'] = {}; out['sim_params'] = dict(kbar=kbar, R_full=rel['R_full'], corr_g=rel['corr_g'], rho_x=rho_x,
                                         noise_cv_across_cond=float(np.std(w_c)))
for sc, (rho, a) in SCEN.items():
    reps = []
    for rep in range(1 if PILOT else 3):
        mean = mu[cond] + bcoef[cond] * dg_true[:, None] + a * kbar * Dtf[cond] * dg_true[:, None]
        scale = np.sqrt(np.clip(mean / mu_t[cond], 0.1, 3.0))
        Ys = mean + (rng.standard_normal((T, N)) @ Lc.T) * scale
        gm = np.clip(g_true + rng.standard_normal(T) * sd_g * np.sqrt((1 / rho ** 2 - 1) * w_c[cond]), 0.1, None)
        ss = gm * c_s[cond]
        gs = (ss >= np.median(ss)).astype(int)
        gf = lambda tr, te, gm=gm: (gm[tr], gm[te])
        reps.append(dict(enc=encoding(Ys, gf), enc_drift=encoding(Ys, gf, z=tz),
                         dec_state=decoding(Ys, ss, gs, 10), dec_time=decoding(Ys, ss, grp_time, 10),
                         dec_state_blocked=decoding(Ys, ss, gs, 10, blocked=True)))
    out['sim'][sc] = reps
    print(sid, sc, 'done %.0fs' % (time.time() - T0), flush=True)
out['seconds'] = time.time() - T0
json.dump(out, open(f'results/state/{"pilot_" if PILOT else ""}state_{sid}.json', 'w'))
print('saved', sid, '%.0fs' % out['seconds'])
