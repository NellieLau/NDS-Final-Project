"""Validation of the neuron-specific multiplicative correction in the professor's matched simulation (extends
sim_curves.py: identical template, RNG order and draws, so the shared conditions reproduce sim_curves.py per rep).
Gaussian (E1) noise: truth Y0 = Mt + eta ; gain Yg = Mt*G + eta, G = 1 + k_i (g - gbar)
Poisson-like noise (sensitivity): private variance proportional to the gain-modulated rate,
  eta_P = sqrt(D_i * max(lambda,0) / mean_t Mt_i) * z  +  w F   (w ~ N(0, 1/(c*1600)), the same limiting term as E1)
  truth P_truth: lambda = Mt ; gain P_uncorr: lambda = Mt*G (mean Mt*G)
Methods: div (Y/g), reg (Plan C cv_ols_remove, same fold), mko (oracle k_i = generating k), mkf (cross-fitted k_i on the
same fold, mkcorr.mk_correct); gains: true g, noisy g (corr_g), cross-area rho_x; no-gain controls with noisy g.
Usage: python -I src/prof/sim_mk.py <session_id> [reps=20]"""
import sys, json, time
import numpy as np
sys.path.insert(0, 'src/exp_factors'); sys.path.insert(0, 'src/prof')
from common import (conditions, residuals, demean_within, halves, cv_ols_remove, gain_estimate, VISUAL,
                    stats as cstats, curves, fit_q)
from mkcorr import mk_correct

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
rho_x = json.load(open(f'results/prof/sim/sim_{sid}.json'))['rho_x']     # computed by sim_curves.py (deterministic)


def curve_q(Z):
    Fz, S, nu, Tz = cstats(Z, di, cond, n_ori, n_tf)
    Im = curves(Fz, S, nu, Tz, perms)
    return Im, fit_q(Im)[0]


def regress(Z, g):
    Rz, Mz = residuals(Z, cond)
    return Mz + cv_ols_remove(Rz, g, cond, fold)


mko = lambda Z, g, rule='floor5': mk_correct(Z, cond, g, fold, rule, k_oracle=k, gbar_oracle=gbar)[0]
mkf = lambda Z, g, rule='floor5': mk_correct(Z, cond, g, fold, rule)[0]
G = 1 + k[None] * (g_true - gbar)[:, None]
Mbar = np.maximum(Mt.mean(0), 1e-9)
diag = dict(frac_G_lt05=float((G < .5).mean()), frac_G_lt0=float((G < 0).mean()), k_fit_vs_true=[], f_D_lt05_noisy=[])
GAUSS = ['truth', 'uncorr', 'div_true', 'reg_true', 'mko_true', 'mkf_true', 'div_noisy', 'reg_noisy', 'mko_noisy',
         'mkf_noisy', 'mkf_noisy_floor01', 'mkf_noisy_skip', 'nogain_div_noisy', 'nogain_reg_noisy', 'nogain_mkf_noisy',
         'div_cross', 'reg_cross', 'mkf_cross']
POIS = ['P_truth', 'P_uncorr', 'P_div_true', 'P_reg_true', 'P_mko_true', 'P_mkf_true', 'P_div_noisy', 'P_reg_noisy',
        'P_mkf_noisy', 'P_nogain_div_noisy', 'P_nogain_reg_noisy', 'P_nogain_mkf_noisy']
NAMES = GAUSS + POIS
curves_acc = {nm: np.zeros(N) for nm in NAMES}
q = {nm: [] for nm in NAMES}
err = {nm: [] for nm in NAMES}
for rep in range(REPS):
    z = rng.standard_normal((T, N))                    # same draw order as sim_curves.py
    eta = z @ L_full.T
    Y0, Yg = Mt + eta, Mt * G + eta
    gm = measured(g_true, rel['corr_g'])
    gx = measured(g_true, rho_x)
    w = rng_p.standard_normal((T, F.shape[0])) / np.sqrt(c * NH_REST)   # separate stream: Gaussian conditions = sim_curves.py
    lim = w @ F
    Y0p = Mt + np.sqrt(D[None] * np.maximum(Mt, 0) / Mbar) * z + lim
    Ygp = Mt * G + np.sqrt(D[None] * np.maximum(Mt * G, 0) / Mbar) * z + lim
    _, dg = mk_correct(Yg, cond, gm, fold)
    diag['k_fit_vs_true'].append(float(np.mean([np.corrcoef(kk, k)[0, 1] for kk in dg['k']])))
    diag['f_D_lt05_noisy'].append(float((dg['D'] < .5).mean()))
    versions = dict(truth=Y0, uncorr=Yg, div_true=Yg / g_true[:, None], reg_true=regress(Yg, g_true),
                    mko_true=mko(Yg, g_true), mkf_true=mkf(Yg, g_true),
                    div_noisy=Yg / gm[:, None], reg_noisy=regress(Yg, gm), mko_noisy=mko(Yg, gm), mkf_noisy=mkf(Yg, gm),
                    mkf_noisy_floor01=mkf(Yg, gm, 'floor'), mkf_noisy_skip=mkf(Yg, gm, 'skip'),
                    nogain_div_noisy=Y0 / gm[:, None], nogain_reg_noisy=regress(Y0, gm), nogain_mkf_noisy=mkf(Y0, gm),
                    div_cross=Yg / gx[:, None], reg_cross=regress(Yg, gx), mkf_cross=mkf(Yg, gx),
                    P_truth=Y0p, P_uncorr=Ygp, P_div_true=Ygp / g_true[:, None], P_reg_true=regress(Ygp, g_true),
                    P_mko_true=mko(Ygp, g_true), P_mkf_true=mkf(Ygp, g_true), P_div_noisy=Ygp / gm[:, None],
                    P_reg_noisy=regress(Ygp, gm), P_mkf_noisy=mkf(Ygp, gm), P_nogain_div_noisy=Y0p / gm[:, None],
                    P_nogain_reg_noisy=regress(Y0p, gm), P_nogain_mkf_noisy=mkf(Y0p, gm))
    I0 = {}
    for nm in NAMES:
        Im, qq = curve_q(versions[nm])
        curves_acc[nm] += Im; q[nm].append(qq)
        if nm in ('truth', 'P_truth'):
            I0[nm[:2] if nm.startswith('P_') else 'G'] = Im
        ref = I0['P_'] if nm.startswith('P_') else I0['G']
        re = (Im[9:] - ref[9:]) / ref[9:]
        err[nm].append(dict(bias=float(re.mean()), rms=float(np.sqrt((re ** 2).mean())), end=float(re[-1])))
    if rep in (0, REPS - 1):
        print(sid, 'rep', rep, {nm: round(q[nm][-1] * 1e3, 2) for nm in NAMES}, '%.0fs' % (time.time() - t_start), flush=True)

json.dump(dict(session=sid, N=int(N), trials=int(T), reps=REPS, corr_g=rel['corr_g'], rho_x=rho_x, gbar=float(gbar),
               diag=diag, q=q, err=err, curves={nm: (v / REPS).tolist() for nm, v in curves_acc.items()},
               seconds=time.time() - t_start), open(f'results/prof/mk/sim_mk_{sid}.json', 'w'))
print('saved', sid, '%.0fs' % (time.time() - t_start))
