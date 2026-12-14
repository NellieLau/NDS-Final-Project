"""E1 + E1b: calibrate the gain-removal methods (E1) and agent B's pair-wise 1/R estimator (E1b) on synthetic data
built from one real V1 session (template). Plan: notes/decisions.md 2026-12-14 (calibration batch 1).

Template (real data, as run_factors.py): V1 condition means M, trial conditions, N; residuals R; g_hat from
non-visual units. Fitted from the real data:
  k_i  multiplicative coupling: R_ti ~ k_i * M_c(t),i * (g_t - gbar)        (gain part of the noise)
  b_i  additive coupling:       R_ti ~ b_i * (g_t - gbar)                     (A's beta)
  D_i  private variance = var(R_i) - var(gain part), floored at 20 % of var(R_i)
  F    tuning derivative (8 adjacent pairs), c = mean per-neuron information F^2 / D
True gain g = gbar + sqrt(R_full) * (g_hat - gbar) (R_full from ghat_reliability.json: the true-gain share of g_hat);
the measured gain is g + e with corr(g_meas, g) = rho (rho = session value, or a grid in scenario 5).
Noise eta ~ N(0, D + FF'/(c * NH_REST)) (information-limiting remainder, D2 construction) or N(0, D) (none).
Scenarios (same eta, g, e within a rep):
  s1  eta_full                         no gain                -> removal must not change q
  s2  mult gain + eta_diag             gain only              -> divide: q ~ 0 ; regress: q not lower
  s3  mult gain + eta_full             both                   -> divide: q ~ q(s1 raw)
  s4  additive gain + eta_full         additive state only    -> divide must not lower q
  s5  as s3, measured gain with rho in RHO_GRID (divide only)  -> how much of the gain part is removed
Versions: raw / divide by measured gain (clipped at 0.1, as run_factors.py) / 2-fold CV regression of the measured
gain (cv_ols_remove, as agent C). Estimator = agent C's measure() (= agent A's), 400 orderings, q = 1/n_half.
E1b: eps grid, Gaussian eta = N(0, D + FF'/(c*nh)), agent B's estimator (pair-wise Sigma, N <= nu/2, 1/R vs N slope),
truth = same orderings with the exact Sigma and no trial noise.
Usage: python -I e1_sim.py <session_id> out.json [reps=10]
"""
import sys, json, time, numpy as np
sys.path.insert(0, 'src/exp_factors')
from common import (conditions, measure, residuals, demean_within, halves, cv_ols_remove, gain_estimate, VISUAL)

sid, out = sys.argv[1], sys.argv[2]
REPS = int(sys.argv[3]) if len(sys.argv) > 3 else 10
N_ORD, NH_REST, RHO_GRID = 400, 1600, [0.5, 0.7, 0.85, 0.95, 1.0]
B_NH, B_REPS, B_ORD = [None, 4000, 1600, 800, 400], 20, 50
B_GRID = [5, 10, 15, 20, 30, 40, 50, 60, 80, 100]
rng = np.random.default_rng(int(sid) + 1)
t_start = time.time()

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
meas = lambda Z: measure(Z, di, cond, n_ori, n_tf, perms)['q']

# ---- template quantities from the real session
R, Mt = residuals(Y, cond)                       # Mt = condition mean per trial (T x N)
gc = demean_within(ghat, cond)[:, 0]
xg = Mt * gc[:, None]
k = (R * xg).sum(0) / np.maximum((xg ** 2).sum(0), 1e-12)
b = R.T @ gc / (gc @ gc)
vR = R.var(0)
D = np.maximum(vR - (k[None] * xg).var(0), 0.2 * vR)
from common import stats as cstats
F = cstats(Y, di, cond, n_ori, n_tf)[0]
c = float(np.mean(F ** 2 / D[None]))
FF = F.T @ F
gbar = ghat.mean()
g_true = gbar + np.sqrt(rel['R_full']) * (ghat - gbar)
sd_g = g_true.std()
L_full = np.linalg.cholesky(np.diag(D) + FF / (c * NH_REST))
L_diag = np.sqrt(D)


def measured(g, rho):
    if rho >= 1:
        return g.copy()
    return np.clip(g + rng.standard_normal(len(g)) * sd_g * np.sqrt(1 / rho ** 2 - 1), 0.1, None)


def versions(Z, gm, which=('raw', 'div', 'reg')):
    o = {}
    if 'raw' in which:
        o['raw'] = meas(Z)
    if 'div' in which:
        o['div'] = meas(Z / gm[:, None])
    if 'reg' in which:
        Rz, Mz = residuals(Z, cond)
        o['reg'] = meas(Mz + cv_ols_remove(Rz, gm, cond, fold))
    return o


E1 = {s: [] for s in ('s1', 's2', 's3', 's4')}
E1['s5'] = {str(r): [] for r in RHO_GRID}
mult = Mt * (k[None] * (g_true - gbar)[:, None])     # multiplicative gain part
addv = (g_true - gbar)[:, None] * b[None]            # additive state part, along beta
for rep in range(REPS):
    z = rng.standard_normal((T, N))
    eta_full, eta_diag = z @ L_full.T, z * L_diag[None]
    gm = measured(g_true, rel['corr_g'])
    E1['s1'].append(versions(Mt + eta_full, gm))
    E1['s2'].append(versions(Mt + mult + eta_diag, gm))
    E1['s3'].append(versions(Mt + mult + eta_full, gm))
    E1['s4'].append(versions(Mt + addv + eta_full, gm))
    for r in RHO_GRID:
        E1['s5'][str(r)].append(versions(Mt + mult + eta_full, measured(g_true, r), which=('div',))['div'])
    print(sid, 'E1 rep', rep, {s: {v: round(E1[s][-1][v] * 1e3, 2) for v in E1[s][-1]} for s in ('s1', 's2', 's3', 's4')},
          '%.0fs' % (time.time() - t_start), flush=True)


# ---- E1b: agent B's estimator (copied from src/exp_original/run_session.py)
def pair_stats(Yb, Sig=None, mu=None):
    if Yb is not None:
        Rb, Mb = residuals(Yb, cond)
    P = []
    for kk in range(n_ori):
        k2 = (kk + 1) % n_ori
        sel = (di == kk) | (di == k2)
        if mu is None:
            m1 = [Mb[cond == kk * n_tf + t][0] for t in range(n_tf) if (cond == kk * n_tf + t).any() and (cond == k2 * n_tf + t).any()]
            m2 = [Mb[cond == k2 * n_tf + t][0] for t in range(n_tf) if (cond == kk * n_tf + t).any() and (cond == k2 * n_tf + t).any()]
            dmu = np.mean(m2, 0) - np.mean(m1, 0)
            nu = sel.sum() - len(np.unique(cond[sel]))
            S = Rb[sel].T @ Rb[sel] / nu
        else:
            dmu, S, nu = mu[kk], Sig, np.inf
        P.append(dict(dmu=dmu, S=S, nu=nu, T1=(di == kk).sum(), T2=(di == k2).sum(), true=mu is not None))
    return P


def b_curves(P, pm, Nmax):
    n = np.arange(1, Nmax + 1)
    Ir, Ii = np.zeros(Nmax), np.zeros(Nmax)
    for p in P:
        L = np.linalg.cholesky(p['S'][pm[:, :, None], pm[:, None, :]] + 1e-9 * np.eye(Nmax))
        zz = np.linalg.solve(L, p['dmu'][pm][..., None])[..., 0]
        if p['true']:
            Ir += np.cumsum(zz ** 2, 1).mean(0)
            Ii += np.cumsum((p['dmu'] ** 2 / np.diag(p['S']))[pm], 1).mean(0)
        else:
            corr = n * (1 / p['T1'] + 1 / p['T2'])
            Ir += (np.cumsum(zz ** 2, 1) * (p['nu'] - n - 1) / p['nu'] - corr).mean(0)
            di2 = p['dmu'] ** 2 / np.maximum(np.diag(p['S']), 1e-12) * (p['nu'] - 2) / p['nu'] - (1 / p['T1'] + 1 / p['T2'])
            Ii += np.cumsum(di2[pm], 1).mean(0)
    return Ir / len(P), Ii / len(P)


def b_slope(Ir, Ii, Nmax):
    gr = np.array([x for x in B_GRID if x <= Nmax] + ([Nmax] if Nmax not in B_GRID else []))
    gr = gr[gr >= 10]
    Rr = Ir[gr - 1] / Ii[gr - 1]
    ok = (Ir[gr - 1] > 0) & (Ii[gr - 1] > 0)
    if ok.sum() < 3:
        return None, None
    bb = np.linalg.lstsq(np.c_[np.ones(ok.sum()), gr[ok]], 1 / Rr[ok], rcond=None)[0]
    return float(bb[1]), float(bb[0])


nu_min = min(((di == kk) | (di == (kk + 1) % n_ori)).sum() - len(np.unique(cond[(di == kk) | (di == (kk + 1) % n_ori)]))
             for kk in range(n_ori))
NmaxB = int(min(N, 100, nu_min // 2))
mu_true = F * np.deg2rad(45.0)                      # TF-averaged mean difference per pair (B's dmu)
E1b = {}
for nh in B_NH:
    Sig = np.diag(D) + (FF / (c * nh) if nh else 0)
    Ls = np.linalg.cholesky(Sig)
    est, tru = [], []
    for rep in range(B_REPS):
        pm = np.array([rng.permutation(N)[:NmaxB] for _ in range(B_ORD)])
        tru.append(b_slope(*b_curves(pair_stats(None, Sig, mu_true), pm, NmaxB), NmaxB))
        Yb = Mt + rng.standard_normal((T, N)) @ Ls.T
        est.append(b_slope(*b_curves(pair_stats(Yb), pm, NmaxB), NmaxB))
    E1b[str(nh)] = dict(est=est, truth=tru)
    print(sid, 'E1b nh', nh, 'est slope %.2e' % np.nanmean([e[0] for e in est if e[0] is not None]),
          'true %.2e' % np.mean([t[0] for t in tru]), '%.0fs' % (time.time() - t_start), flush=True)

json.dump(dict(session=sid, N=N, trials=T, c=c, NH_REST=NH_REST, rel=rel, sd_g_true=float(sd_g),
               cv_k=float(k.std() / abs(k.mean())), NmaxB=NmaxB, E1=E1, E1b=E1b,
               seconds=time.time() - t_start), open(out, 'w'))
print('saved', out)
