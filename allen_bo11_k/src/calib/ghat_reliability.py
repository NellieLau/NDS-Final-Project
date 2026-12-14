"""Split-half reliability of the gain estimate g_hat (Nellie gain_estimate) for the 30 V1 sessions.
Reference units = non-visual units valid on all V1 trials (fallback: visual areas outside V1), as in run_factors.py.
Within-condition-centred g_hat from two random halves of the reference units, 20 splits per session.
R_full = Spearman-Brown 2r/(1+r) = share of g_hat variance that is true gain; corr(g_hat, g) = sqrt(R_full).
Usage: python -I ghat_reliability.py out.json
"""
import sys, json, numpy as np
sys.path.insert(0, 'src/exp_factors')
from common import gain_estimate, conditions, demean_within, VISUAL

out = {}
for sid in open('results/exp_factors/v1_sessions.txt').read().split():
    rng = np.random.default_rng(int(sid))
    d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
    X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
    m = VALID[:, AREA == 'VISp'].all(1)
    di, cond, *_ = conditions(d['ori'][m], d['tf'][m])
    ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
    if ref.sum() < 20:
        ref = np.isin(AREA, VISUAL) & (AREA != 'VISp') & VALID[m].all(0)
    Xr = X[np.ix_(m, ref)]
    Xr = Xr[:, Xr.std(0) > 0]
    g = gain_estimate(Xr, cond)
    rs = []
    for _ in range(20):
        p = rng.permutation(Xr.shape[1]); h = len(p) // 2
        a = demean_within(gain_estimate(Xr[:, p[:h]], cond), cond)[:, 0]
        b = demean_within(gain_estimate(Xr[:, p[h:]], cond), cond)[:, 0]
        rs.append(np.corrcoef(a, b)[0, 1])
    r = float(np.mean(rs)); R = 2 * r / (1 + r)
    out[sid] = dict(n_ref=int(Xr.shape[1]), r_half=r, R_full=R, corr_g=float(np.sqrt(max(R, 0))),
                    sd_g_within=float(demean_within(g, cond).std()))
    print(sid, out[sid], flush=True)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
v = np.array([o['corr_g'] for o in out.values()])
print('corr(g_hat, g): median %.3f  IQR %.3f-%.3f' % (np.median(v), *np.percentile(v, [25, 75])))
