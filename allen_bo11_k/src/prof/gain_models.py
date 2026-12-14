"""Additive vs multiplicative vs mixed shared-gain modulation of V1 responses (Plan C data, outside-V1 g_hat).

Models (per neuron i; g~ = g - mean_train(g | condition)):
  M0    r = mu_s
  ADD   r = mu_s + beta_i g~                      (= Plan C fixed-coefficient regression)
  MULT  r = mu_s + k_i mu_s g~
  KC    r = mu_s + k mu_s g~       (one k per mouse)
  K1    r = mu_s * g / gbar_s      (k_i = 1: the assumption behind uniform division)
  MIX   r = mu_s + (beta_i + k_i mu_s) g~
CV: 10-fold stratified by condition x 3 repeats, identical folds for all models. In every fold, condition means,
gbar_s and coefficients come from training trials; g_hat for training trials = K's gain_estimate on training trials
(LOO means), for test trials = sum_j x_tj / sum_j mu_train,c(t),j (reference units, training means only).
Score: out-of-sample R2 of the trial-to-trial residual variance vs M0, pooled over neurons (per mouse).
Also: split-half reliability of k_i / beta_i; within-neuron gain sensitivity b_i(s) (half B) vs mu_i(s) (half A);
matched simulations (NULL, ADD, MULT, MIX, K1 generated with the fitted parameters, real mu, real per-condition noise
SD, true gain g = gbar + sqrt(R_full)(g_hat - gbar), measured gain with corr rho) run through the same CV.
Usage: python -I src/prof/gain_models.py <sid>
"""
import sys, json
import numpy as np
from scipy.stats import spearmanr, rankdata
sys.path.insert(0, 'src/exp_factors')
from common import conditions, halves, gain_estimate, VISUAL

sid = sys.argv[1]
rng = np.random.default_rng([31, int(sid)])
MODELS = ['ADD', 'MULT', 'KC', 'K1', 'MIX']

d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
v1 = AREA == 'VISp'
m = VALID[:, v1].all(1)
Y = X[np.ix_(m, v1)]
Y = Y[:, Y.std(0) > 0]
di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
if ref.sum() < 20:
    ref = np.isin(AREA, VISUAL) & ~v1 & VALID[m].all(0)
Xref = X[np.ix_(m, ref)]
T, N = Y.shape
NC = n_ori * n_tf


def cmeans(Z, idx):
    M = np.zeros((NC,) + Z.shape[1:])
    for c in np.unique(cond[idx]):
        M[c] = Z[idx][cond[idx] == c].mean(0)
    return M


def g_real(tr, te):
    g_tr = np.clip(gain_estimate(Xref[tr], cond[tr]), 0.1, None)
    Mr = cmeans(Xref, tr)
    g_te = np.clip(Xref[te].sum(1) / np.maximum(Mr[cond[te]].sum(1), 1e-9), 0.1, None)
    return g_tr, g_te


def strat_folds(k, rng):
    f = np.zeros(T, int)
    for c in np.unique(cond):
        ix = rng.permutation(np.flatnonzero(cond == c))
        f[ix] = np.arange(len(ix)) % k
    return f


def fit(Yt, ct, gt):
    """fit all models on training data; returns params and condition stats"""
    M = np.zeros((NC, Yt.shape[1])); gb = np.zeros(NC)
    for c in np.unique(ct):
        M[c] = Yt[ct == c].mean(0); gb[c] = gt[ct == c].mean()
    mu = M[ct]; gg = gt - gb[ct]
    R = Yt - mu
    z = mu * gg[:, None]
    a11 = gg @ gg; a12 = (z * gg[:, None]).sum(0); a22 = (z * z).sum(0)
    b1 = R.T @ gg; b2 = (R * z).sum(0)
    det = np.maximum(a11 * a22 - a12 ** 2, 1e-12)
    return dict(M=M, gb=gb, beta=b1 / a11, k=b2 / np.maximum(a22, 1e-12), kc=b2.sum() / a22.sum(),
                beta_m=(a22 * b1 - a12 * b2) / det, k_m=(a11 * b2 - a12 * b1) / det)


def predict(p, ct, g):
    mu = p['M'][ct]; gg = (g - p['gb'][ct])[:, None]
    return dict(M0=mu, ADD=mu + p['beta'] * gg, MULT=mu + p['k'] * mu * gg, KC=mu + p['kc'] * mu * gg,
                K1=mu * (g / np.maximum(p['gb'][ct], 1e-9))[:, None], MIX=mu + (p['beta_m'] + p['k_m'] * mu) * gg)


def cv(Yd, gfun, reps=3, k=10):
    sse = {mm: np.zeros(Yd.shape[1]) for mm in ['M0'] + MODELS}
    for _ in range(reps):
        f = strat_folds(k, rng)
        for j in range(k):
            tr, te = np.flatnonzero(f != j), np.flatnonzero(f == j)
            g_tr, g_te = gfun(tr, te)
            pr = predict(fit(Yd[tr], cond[tr], g_tr), cond[te], g_te)
            for mm, P in pr.items():
                sse[mm] += ((Yd[te] - P) ** 2).sum(0)
    tot = {mm: 1 - sse[mm].sum() / sse['M0'].sum() for mm in MODELS}
    pn = {mm: 1 - sse[mm] / sse['M0'] for mm in MODELS}
    return tot, pn


out = dict(session=sid, N=int(N), T=int(T))
# ---------------------------------------------------------------- real data
tot, pn = cv(Y, g_real)
out['R2'] = tot
out['R2_neuron_median'] = {mm: float(np.median(v)) for mm, v in pn.items()}
out['frac_neurons_MIX_gt_ADD'] = float(np.mean(pn['MIX'] > pn['ADD']))
out['frac_neurons_MIX_gt_MULT'] = float(np.mean(pn['MIX'] > pn['MULT']))
out['frac_neurons_MULT_gt_ADD'] = float(np.mean(pn['MULT'] > pn['ADD']))

# full-data fit (descriptive + simulation parameters), Plan C g_hat (LOO, all trials)
g_full = np.clip(gain_estimate(Xref, cond), 0.1, None)
pf = fit(Y, cond, g_full)
out['kc_full'] = float(pf['kc'])
out['k_median'], out['k_cv'] = float(np.median(pf['k'])), float(pf['k'].std() / abs(pf['k'].mean()))
out['frac_k_pos'] = float(np.mean(pf['k'] > 0))
out['sd_g_within'] = float((g_full - pf['gb'][cond]).std())

# split-half reliability of k_i and beta_i (gain re-estimated inside each half)
rk, rb, cvk = [], [], []
for _ in range(5):
    h = halves(cond, rng)
    P = []
    for hh in (0, 1):
        idx = np.flatnonzero(h == hh)
        g = np.clip(gain_estimate(Xref[idx], cond[idx]), 0.1, None)
        P.append(fit(Y[idx], cond[idx], g))
    rk.append(spearmanr(P[0]['k'], P[1]['k']).correlation)
    rb.append(spearmanr(P[0]['beta'], P[1]['beta']).correlation)
    cov = np.cov(P[0]['k'], P[1]['k'])[0, 1]
    mk = 0.5 * (P[0]['k'].mean() + P[1]['k'].mean())
    cvk.append(np.sqrt(max(cov, 0)) / abs(mk))
out['rel_k'], out['rel_beta'], out['cv_k_true'] = float(np.mean(rk)), float(np.mean(rb)), float(np.mean(cvk))

# gain sensitivity vs stimulus-dependent rate, within neuron: b_i(s) from half B, mu_i(s) from half A
def b_vs_mu(Yd, ghalf, nrep=5):
    """median within-neuron Spearman(mu_A(s), b_B(s)); pooled slope db/dmu; quintile curve (Hz vs Hz/unit gain)"""
    rho, slope, cur = [], [], []
    for _ in range(nrep):
        h = halves(cond, rng)
        A_, B_ = np.flatnonzero(h == 0), np.flatnonzero(h == 1)
        muA = cmeans(Yd, A_)
        gB = ghalf(B_)
        bs = np.full((NC, Yd.shape[1]), np.nan)
        for c in range(NC):
            ix = cond[B_] == c
            if ix.sum() < 3:
                continue
            gg = gB[ix] - gB[ix].mean()
            bs[c] = (Yd[B_][ix] - Yd[B_][ix].mean(0)).T @ gg / max(gg @ gg, 1e-12)
        ok = np.isfinite(bs[:, 0])
        mu_, b_ = muA[ok], bs[ok]
        good = mu_.std(0) > 0
        ra, rb_ = rankdata(mu_[:, good], axis=0), rankdata(b_[:, good], axis=0)
        ra -= ra.mean(0); rb_ -= rb_.mean(0)
        rho.append(np.median((ra * rb_).sum(0) / np.sqrt((ra ** 2).sum(0) * (rb_ ** 2).sum(0))))
        mu_c, b_c = mu_ - mu_.mean(0), b_ - b_.mean(0)
        slope.append(float((mu_c * b_c).sum() / (mu_c ** 2).sum()))
        o = np.argsort(mu_, axis=0)                      # quintiles of conditions within each neuron
        q = np.array_split(np.arange(ok.sum()), 5)
        ms, bq = np.take_along_axis(mu_, o, 0), np.take_along_axis(b_, o, 0)
        cur.append([[ms[qq].mean(), bq[qq].mean()] for qq in q])
    return float(np.mean(rho)), float(np.mean(slope)), np.mean(cur, 0).tolist()


out['rho_b_mu'], out['pooled_dbdmu'], out['curve_b_mu'] = b_vs_mu(
    Y, lambda idx: np.clip(gain_estimate(Xref[idx], cond[idx]), 0.1, None))

# leakage / null control on real data: reference trials shuffled within condition (breaks V1-gain link only)
perm = np.arange(T)
for c in np.unique(cond):
    ix = np.flatnonzero(cond == c); perm[ix] = rng.permutation(ix)
Xref_real = Xref; Xref = Xref_real[perm]
out['R2_shuffled_gain'] = cv(Y, g_real, reps=1)[0]
Xref = Xref_real

# ---------------------------------------------------------------- matched simulations
rel = json.load(open('results/calib/ghat_reliability.json'))[sid]
try:
    rho_x = json.load(open(f'results/prof/sim/sim_{sid}.json'))['rho_x']
except Exception:
    rho_x = np.nan
gbar = g_full.mean()
g_true = gbar + np.sqrt(rel['R_full']) * (g_full - gbar)
gbt = np.array([g_true[cond == c].mean() for c in range(NC)])
gt_c = g_true - gbt[cond]
mu = pf['M'][cond]
resid = Y - mu - (pf['beta_m'] + pf['k_m'] * mu) * (g_full - pf['gb'][cond])[:, None]
sd_cs = np.array([resid[cond == c].std(0) for c in range(NC)])     # per-condition noise SD (real)
sd_g = g_true.std()
effects = dict(NULL=np.zeros_like(Y), ADD=pf['beta'] * gt_c[:, None], MULT=pf['k'] * mu * gt_c[:, None],
               MIX=(pf['beta_m'] + pf['k_m'] * mu) * gt_c[:, None], K1=mu * (g_true / gbt[cond] - 1)[:, None])
sim = {}
for rho_name, rho in (('rel', rel['corr_g']), ('cross', rho_x)):
    if not np.isfinite(rho):
        continue
    sim[rho_name] = {}
    for sc, eff in effects.items():
        res = []
        for rep in range(3):
            Ys = mu + eff + rng.standard_normal(Y.shape) * sd_cs[cond]
            gm = np.clip(g_true + rng.standard_normal(T) * sd_g * np.sqrt(1 / rho ** 2 - 1), 0.1, None) if rho < 1 else g_true
            res.append(cv(Ys, lambda tr, te, gm=gm: (gm[tr], gm[te]), reps=1)[0])
            if rep == 0:
                bm = b_vs_mu(Ys, lambda idx, gm=gm: gm[idx], nrep=2)
        sim[rho_name][sc] = {mm: float(np.mean([r[mm] for r in res])) for mm in MODELS}
        sim[rho_name][sc].update(rho_b_mu=bm[0], dbdmu=bm[1], curve_b_mu=bm[2])
out['sim'] = sim
out['rho_rel'], out['rho_x'] = rel['corr_g'], rho_x
json.dump(out, open(f'results/prof/gainmodel/gm_{sid}.json', 'w'))
print(sid, {k: round(v, 4) for k, v in tot.items()}, 'rel_k %.2f' % out['rel_k'], flush=True)
