"""Feasibility + validation of stimulus-dependent subtraction in the professor's matched simulation. Same template,
RNG streams and draw order as sim_mk.py, so every condition shared with sim_mk.py is identical per rep (reused there).
New: subtraction (oracle / fitted mult / mix / free), a third noise model M (noise scales with the gain like the mean:
Yg = G*(Mt + eta); division is exact under M), noise-gain scaling alpha per noise model, signal / variance preservation.
Usage: python -I src/prof/sim_sub.py <session_id> [reps=20]"""
import sys, json, time
import numpy as np
sys.path.insert(0, 'src/exp_factors'); sys.path.insert(0, 'src/prof')
from common import (conditions, residuals, demean_within, halves, cv_ols_remove, gain_estimate, VISUAL,
                    stats as cstats, curves, fit_q)
from mkcorr import mk_correct
from subcorr import sub_correct, alpha_est

sid = sys.argv[1]
REPS = int(sys.argv[2]) if len(sys.argv) > 2 else 20
N_ORD, NH_REST = 400, 1600
rng = np.random.default_rng(int(sid) + 1)
t_start = time.time()

# ---------------------------------------------------------------- template: verbatim from e1_sim.py
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
m = VALID[:, AREA == 'VISp'].all(1)
Y = X[np.ix_(m, AREA == 'VISp')]
Y = Y[:, Y.std(0) > 0]
di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
N, T = Y.shape[1], len(Y)
ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
if ref.sum() < 20:
    ref = np.isin(AREA, VISUAL) & (AREA != 'VISp') & VALID[m].all(0)
ghat = np.clip(gain_estimate(X[np.ix_(m, ref)], cond), 0.1, None)
rel = json.load(open('results/calib/ghat_reliability.json'))[sid]
perms = np.array([rng.permutation(N) for _ in range(N_ORD)])
fold = halves(cond, rng)
R, Mt = residuals(Y, cond)
gc = demean_within(ghat, cond)[:, 0]
xg = Mt * gc[:, None]
k = (R * xg).sum(0) / np.maximum((xg ** 2).sum(0), 1e-12)
vR = R.var(0)
D = np.maximum(vR - (k[None] * xg).var(0), 0.2 * vR)
F = cstats(Y, di, cond, n_ori, n_tf)[0]
c = float(np.mean(F ** 2 / D[None]))
FF = F.T @ F
gbar = ghat.mean()
g_true = gbar + np.sqrt(rel['R_full']) * (ghat - gbar)
sd_g = g_true.std()
L_full = np.linalg.cholesky(np.diag(D) + FF / (c * NH_REST))


def measured(g, rho):
    if rho >= 1:
        return g.copy()
    return np.clip(g + rng.standard_normal(len(g)) * sd_g * np.sqrt(1 / rho ** 2 - 1), 0.1, None)
# ---------------------------------------------------------------- end of verbatim block

rng_p = np.random.default_rng([int(sid), 99])
rho_x = json.load(open(f'results/prof/sim/sim_{sid}.json'))['rho_x']
NC = n_ori * n_tf


def curve_q(Z):
    Fz, S, nu, Tz = cstats(Z, di, cond, n_ori, n_tf)
    Im = curves(Fz, S, nu, Tz, perms)
    return Im, fit_q(Im)[0], Fz, S


def regress(Z, g):
    Rz, Mz = residuals(Z, cond)
    return Mz + cv_ols_remove(Rz, g, cond, fold)


G = 1 + k[None] * (g_true - gbar)[:, None]
Mbar = np.maximum(Mt.mean(0), 1e-9)
mkf = lambda Z, g: mk_correct(Z, cond, g, fold, 'floor5')[0]
mko = lambda Z, g: mk_correct(Z, cond, g, fold, 'floor5', k_oracle=k, gbar_oracle=gbar)[0]
sub = lambda Z, g, kind='mult': sub_correct(Z, cond, g, fold, kind, NC)
subo = lambda Z, g: Z - Mt * k[None] * (g - gbar)[:, None]          # oracle: true k, true mu, generative centring
CURVE = ['truth', 'subo_true', 'subf_true', 'subf_noisy', 'subf_cross', 'mixf_noisy', 'freef_noisy', 'nogain_subf_noisy',
         'nogain_mixf_noisy', 'P_truth', 'P_subo_true', 'P_subf_true', 'P_subf_noisy', 'P_nogain_subf_noisy',
         'M_uncorr', 'M_div_true', 'M_div_noisy', 'M_reg_noisy', 'M_mko_true', 'M_mkf_noisy', 'M_subo_true', 'M_subf_noisy']
DIAG_ONLY = ['uncorr', 'div_noisy', 'reg_noisy', 'mkf_noisy', 'P_uncorr', 'P_div_noisy', 'P_reg_noisy', 'P_mkf_noisy']
curves_acc = {nm: np.zeros(N) for nm in CURVE}
q = {nm: [] for nm in CURVE}; err = {nm: [] for nm in CURVE}; dia = {nm: [] for nm in CURVE + DIAG_ONLY}
alpha = {'G': [], 'P': [], 'M': []}
for rep in range(REPS):
    z = rng.standard_normal((T, N))
    eta = z @ L_full.T
    Y0, Yg = Mt + eta, Mt * G + eta
    gm = measured(g_true, rel['corr_g'])
    gx = measured(g_true, rho_x)
    w = rng_p.standard_normal((T, F.shape[0])) / np.sqrt(c * NH_REST)
    lim = w @ F
    Y0p = Mt + np.sqrt(D[None] * np.maximum(Mt, 0) / Mbar) * z + lim
    Ygp = Mt * G + np.sqrt(D[None] * np.maximum(Mt * G, 0) / Mbar) * z + lim
    Ygm = G * (Mt + eta)
    if rep < 5:
        for key, Z in (('G', Yg), ('P', Ygp), ('M', Ygm)):
            alpha[key].append(alpha_est(Z, cond, gm, fold))
    V = dict(truth=Y0, subo_true=subo(Yg, g_true), subf_true=sub(Yg, g_true), subf_noisy=sub(Yg, gm), subf_cross=sub(Yg, gx),
             mixf_noisy=sub(Yg, gm, 'mix'), freef_noisy=sub(Yg, gm, 'free'), nogain_subf_noisy=sub(Y0, gm),
             nogain_mixf_noisy=sub(Y0, gm, 'mix'),
             P_truth=Y0p, P_subo_true=subo(Ygp, g_true), P_subf_true=sub(Ygp, g_true), P_subf_noisy=sub(Ygp, gm),
             P_nogain_subf_noisy=sub(Y0p, gm),
             M_uncorr=Ygm, M_div_true=Ygm / g_true[:, None], M_div_noisy=Ygm / gm[:, None], M_reg_noisy=regress(Ygm, gm),
             M_mko_true=mko(Ygm, g_true), M_mkf_noisy=mkf(Ygm, gm), M_subo_true=subo(Ygm, g_true), M_subf_noisy=sub(Ygm, gm),
             uncorr=Yg, div_noisy=Yg / gm[:, None], reg_noisy=regress(Yg, gm), mkf_noisy=mkf(Yg, gm),
             P_uncorr=Ygp, P_div_noisy=Ygp / gm[:, None], P_reg_noisy=regress(Ygp, gm), P_mkf_noisy=mkf(Ygp, gm))
    ref = {}
    for nm in ['truth', 'P_truth'] + [x for x in CURVE if x not in ('truth', 'P_truth')] + DIAG_ONLY:
        tkey = 'P_truth' if nm.startswith('P_') else 'truth'
        if nm in CURVE:
            Im, qq, Fz, S = curve_q(V[nm])
            curves_acc[nm] += Im; q[nm].append(qq)
            if nm in ('truth', 'P_truth'):
                ref[nm] = (Im, Fz, S)
            re = (Im[9:] - ref[tkey][0][9:]) / ref[tkey][0][9:]
            err[nm].append(dict(bias=float(re.mean()), rms=float(np.sqrt((re ** 2).mean())), end=float(re[-1])))
        else:
            Fz, S = cstats(V[nm], di, cond, n_ori, n_tf)[:2]
        F0, S0 = ref[tkey][1], ref[tkey][2]
        dia[nm].append(dict(signal_err=float(np.linalg.norm(Fz - F0) / np.linalg.norm(F0)),
                            var_ratio=float(np.median(np.diag(S) / np.diag(S0)))))
    if rep in (0, REPS - 1):
        print(sid, 'rep', rep, {nm: round(q[nm][-1] * 1e3, 2) for nm in CURVE}, '%.0fs' % (time.time() - t_start), flush=True)

json.dump(dict(session=sid, N=int(N), reps=REPS, alpha={kk: float(np.mean(v)) for kk, v in alpha.items()}, q=q, err=err,
               diag={nm: {m: float(np.median([d_[m] for d_ in v])) for m in ('signal_err', 'var_ratio')} for nm, v in dia.items()},
               curves={nm: (v / REPS).tolist() for nm, v in curves_acc.items()}, seconds=time.time() - t_start),
          open(f'results/prof/mk/sim_sub_{sid}.json', 'w'))
print('saved', sid, '%.0fs' % (time.time() - t_start))
