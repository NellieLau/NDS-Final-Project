"""Professor's simulation: matched V1 populations with and without fluctuating gain; how well do division and
regression recover the no-gain information curve I(N), first with the TRUE gain, then with a NOISY estimate?

Extends src/calib/e1_sim.py (K): the template block below is copied verbatim from e1_sim.py (same RNG seed and
draw order for perms / fold, same fitted k_i, D_i, F, c, true gain g = gbar + sqrt(R_full)(g_hat - gbar), same
L_full = chol(diag(D) + FF'/(c*1600)), same measured() noise model, same divide (clip 0.1) and cv_ols_remove).
Per rep, ONE draw of the private noise eta is shared by both populations:
  Y0 = Mt + eta                       no fluctuating gain (ground truth)
  Yg = Mt + Mt*k*(g - gbar) + eta     fluctuating multiplicative gain (E1 scenario s3)
Conditions (all on the same 400 orderings; full curves kept):
  truth      Y0
  uncorr     Yg
  div_true   Yg / g                   reg_true   Yg with g regressed out (2-fold CV, as Plan C)
  div_noisy  Yg / g_meas              reg_noisy  Yg with g_meas regressed out      g_meas: corr(g_meas, g) = rel corr_g
Diagnostics: div/reg applied to Y0 (no gain present) with g_meas; div/reg with g_meas at the cross-area
reliability rho_x (sensitivity; corr of non-visual g_hat with a V1-internal gain, disattenuated for V1 only).
Usage: python -I src/prof/sim_curves.py <session_id> [reps=20]
"""
import sys, json, time
import numpy as np
sys.path.insert(0, 'src/exp_factors')
from common import (conditions, residuals, demean_within, halves, cv_ols_remove, gain_estimate, VISUAL,
                    stats as cstats, curves, fit_q)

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


# cross-area reliability of the outside-V1 estimate (sensitivity only): corr(g_hat_NV, g_hat_V1) / sqrt(R_V1),
# R_V1 = Spearman-Brown split-half reliability of the V1-internal gain estimate (within-condition centred)
gv = demean_within(gain_estimate(Y, cond), cond)[:, 0]
r_obs = np.corrcoef(demean_within(ghat, cond)[:, 0], gv)[0, 1]
rr = []
rs = np.random.default_rng(int(sid) + 7)
for _ in range(20):
    p = rs.permutation(N); h = N // 2
    a = demean_within(gain_estimate(Y[:, p[:h]], cond), cond)[:, 0]
    b2 = demean_within(gain_estimate(Y[:, p[h:]], cond), cond)[:, 0]
    rr.append(np.corrcoef(a, b2)[0, 1])
R_v1 = 2 * np.mean(rr) / (1 + np.mean(rr))
rho_x = float(np.clip(r_obs / np.sqrt(R_v1), 0.05, 1.0))


def curve_q(Z):
    Fz, S, nu, Tz = cstats(Z, di, cond, n_ori, n_tf)
    Im = curves(Fz, S, nu, Tz, perms)
    return Im, fit_q(Im)[0]


def regress(Z, g):
    Rz, Mz = residuals(Z, cond)
    return Mz + cv_ols_remove(Rz, g, cond, fold)


NAMES = ['truth', 'uncorr', 'div_true', 'reg_true', 'div_noisy', 'reg_noisy',
         'nogain_div_noisy', 'nogain_reg_noisy', 'div_cross', 'reg_cross']
curves_acc = {nm: np.zeros(N) for nm in NAMES}
q = {nm: [] for nm in NAMES}
err = {nm: [] for nm in NAMES}
mult = Mt * (k[None] * (g_true - gbar)[:, None])
for rep in range(REPS):
    z = rng.standard_normal((T, N))
    eta = z @ L_full.T
    Y0, Yg = Mt + eta, Mt + mult + eta
    gm = measured(g_true, rel['corr_g'])
    gx = measured(g_true, rho_x)
    versions = dict(truth=Y0, uncorr=Yg, div_true=Yg / g_true[:, None], reg_true=regress(Yg, g_true),
                    div_noisy=Yg / gm[:, None], reg_noisy=regress(Yg, gm),
                    nogain_div_noisy=Y0 / gm[:, None], nogain_reg_noisy=regress(Y0, gm),
                    div_cross=Yg / gx[:, None], reg_cross=regress(Yg, gx))
    I0 = None
    for nm, Z in versions.items():
        Im, qq = curve_q(Z)
        curves_acc[nm] += Im
        q[nm].append(qq)
        if nm == 'truth':
            I0 = Im
        rel_err = (Im[9:] - I0[9:]) / I0[9:]                       # n >= 10, paired with this rep's truth curve
        err[nm].append(dict(bias=float(rel_err.mean()), rms=float(np.sqrt((rel_err ** 2).mean())),
                            end=float(rel_err[-1])))
    if rep in (0, REPS - 1):
        print(sid, 'rep', rep, {nm: round(q[nm][-1] * 1e3, 2) for nm in NAMES}, '%.0fs' % (time.time() - t_start), flush=True)

json.dump(dict(session=sid, N=int(N), trials=int(T), reps=REPS, corr_g=rel['corr_g'], rho_x=rho_x,
               r_obs_nv_v1=float(r_obs), R_v1=float(R_v1), cv_k=float(k.std() / abs(k.mean())), mean_k=float(k.mean()),
               gbar=float(gbar), sd_g_true=float(sd_g), q=q, err=err, curves={nm: (v / REPS).tolist() for nm, v in curves_acc.items()},
               seconds=time.time() - t_start), open(f'results/prof/sim/sim_{sid}.json', 'w'))
print('saved', sid, '%.0fs' % (time.time() - t_start))
