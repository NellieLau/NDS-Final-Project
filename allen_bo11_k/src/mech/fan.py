"""Why regression and division of g_hat give opposite saturation trends: what each one removes, on real V1 data.

Multiplicative gain: r_t = g_t * mu_{c(t)} + noise, so the gain pushes stimulus A along mu_A and B along mu_B.
For one adjacent direction pair (A, B) at one TF, write m = (mu_A + mu_B)/2, Delta = mu_B - mu_A and
  mean axis   m_hat                                  (the big shared-noise direction, ~ e_1)
  signal axis s_hat = Delta orthogonalised to m_hat  (what a decoder needs)
On the signal axis the gain moves A trials by -|Delta_perp|/2 * dg and B trials by +|Delta_perp|/2 * dg: a "fan"
(A and B move apart when g is high, together when g is low). Removing ONE fixed vector beta * dg from every
trial (regression) shifts A and B equally, so the fan (slope_B - slope_A)/2 is unchanged by construction;
dividing by g_hat (or subtracting the stimulus-dependent k_i mu_i(s) dg, Nellie) removes it.

Per mouse, per method (raw / regress g_hat / divide by g_hat / stimulus-dependent subtraction):
  mean-axis slope   = sum (r - m).m_hat dg / sum |m| dg^2              (1 = moves with g like the mean response)
  signal-axis fan   = sum_B (r - m).s_hat dg - sum_A (...)  /  sum |Delta_perp|/2 dg^2   (1 = full multiplicative fan)
  q, intercept, slope of 1/I vs 1/N (agent C's measure(), N_ORD orderings)
Axes (means) come from the other trial half (2-fold, Plan C's split); dg = g_hat - mean(g_hat | condition, half).
Corrections as in Plan C (regression = cv_ols_remove, division clipped at 0.1) and Nellie (sub_correct, kind='mult').
Usage: python -I src/mech/fan.py <sid> out.json [n_orderings=0]  (0 = skip the Fisher curves; q per method is in
Nellie's results/prof/sub_real_per_mouse.csv, same Plan C pipeline)
"""
import os, sys, json, time, numpy as np
sys.path.insert(0, 'src/exp_factors')
sys.path.insert(0, 'src/prof' if os.path.isdir('src/prof') else '/scratch/qt2113/nellie_repo/allen_bo11_k/src/prof')
from common import conditions, measure, residuals, halves, cv_ols_remove, gain_estimate, VISUAL
from subcorr import sub_correct, center_within

sid, out = sys.argv[1], sys.argv[2]
N_ORD = int(sys.argv[3]) if len(sys.argv) > 3 else 0
rng = np.random.default_rng(int(sid) + 7)
t0 = time.time()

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
g = np.clip(gain_estimate(X[np.ix_(m, ref)], cond), 0.1, None)
fold = halves(cond, rng)
perms = np.array([rng.permutation(N) for _ in range(N_ORD)])

R, M = residuals(Y, cond)
V = dict(raw=Y,
         reg=M + cv_ols_remove(R, g, cond, fold),
         div=Y / g[:, None],
         sub=sub_correct(Y, cond, g, fold, kind='mult', NC=n_ori * n_tf))
dg = np.zeros(T)
for h in (0, 1):
    te = np.flatnonzero(fold == h)
    dg[te] = center_within(g, cond, te)


def axes_stats(Z, keep_bins=False):
    num_m = den_m = num_f = den_f = h2g = ssig = 0.0
    U, G, S = [], [], []                      # per trial: normalised signal-axis coordinate, dg, side (-1 A, +1 B)
    for h in (0, 1):
        tr, te = fold != h, fold == h
        for k in range(n_ori):
            k2 = (k + 1) % n_ori
            for t in range(n_tf):
                cA, cB = k * n_tf + t, k2 * n_tf + t
                iA, iB = tr & (cond == cA), tr & (cond == cB)
                if iA.sum() < 2 or iB.sum() < 2:
                    continue
                muA, muB = Z[iA].mean(0), Z[iB].mean(0)
                mm, D = (muA + muB) / 2, muB - muA
                mh = mm / np.linalg.norm(mm)
                Dp = D - (D @ mh) * mh
                half = np.linalg.norm(Dp) / 2
                sh = Dp / np.linalg.norm(Dp)
                for c, side in ((cA, -1), (cB, 1)):
                    j = te & (cond == c)
                    x = Z[j] - mm
                    num_m += (x @ mh) @ dg[j]; den_m += np.linalg.norm(mm) * (dg[j] @ dg[j])
                    num_f += side * ((x @ sh) @ dg[j]); den_f += half * (dg[j] @ dg[j])
                    h2g += half ** 2 * (dg[j] @ dg[j]); ssig += ((x @ sh - side * half) ** 2).sum()
                    if keep_bins:
                        U += list((x @ sh) / half); G += list(dg[j]); S += [side] * int(j.sum())
    fan = num_f / den_f
    # share of the trial-to-trial variance on the signal axis that the fan explains (fan^2 sum half^2 dg^2 / sum dev^2)
    o = dict(mean_slope=float(num_m / den_m), fan=float(fan), fan_share=float(fan ** 2 * h2g / ssig))
    if keep_bins:
        o['pts'] = dict(u=np.round(U, 4).tolist(), dg=np.round(G, 5).tolist(), side=S)
    return o


res = dict(session=sid, N=N, trials=T, n_ref=int(ref.sum()), sd_dg=float(dg.std()), N_ORD=N_ORD)
for name, Z in V.items():
    s = axes_stats(Z, keep_bins=True)
    if N_ORD:
        s.update(measure(Z, di, cond, n_ori, n_tf, perms))
    res[name] = s
    print(sid, name, 'mean-axis %.2f  fan %.2f' % (s['mean_slope'], s['fan']), '%.0fs' % (time.time() - t0), flush=True)
json.dump(res, open(out, 'w'))
print('saved', out)
