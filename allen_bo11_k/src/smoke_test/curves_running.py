"""I(N) curves after regressing out running speed (H3). Reuses analysis_allen functions."""
import sys, json, numpy as np, runpy
sys.argv = ['x', 'allen_dg.npz', '/dev/null']
# import functions without rerunning the heavy main part
src = open('analysis_allen.py').read().split("res = {'n_trials'")[0]
g = {}; exec(src, g)
from scipy.optimize import curve_fit
law = lambda N, a, e: N / (a + e * N)
out = {}
for a in ['LGd', 'VISp', 'VISl', 'VISrl', 'LP', 'VISpm']:
    Ya, ntr = g['area_data'](a); Ya, _ = g['regress_running'](Ya); na = Ya.shape[1]
    nmax = min(na, 100); grid = [n for n in [5, 10, 15, 20, 30, 40, 50, 60, 80, 100] if n <= nmax]
    if grid[-1] != nmax: grid.append(nmax)
    R, S = [], []
    for n in grid:
        reps = 30 if n < nmax else 5; vr, vs = [], []
        for _ in range(reps):
            sub = g['rng'].choice(na, n, replace=False); Y = Ya[:, sub]
            vr.append(g['fisher_pairs'](Y)[0]); vs.append(g['fisher_pairs'](g['shuffle_within'](Y))[0])
        R.append(np.mean(vr)); S.append(np.mean(vs))
    N = np.array(grid, float)
    pr, _ = curve_fit(law, N, R, p0=[1, 0.001], bounds=([0, -1], [np.inf, 10]))
    ps, _ = curve_fit(law, N, S, p0=[1, 0.001], bounds=([0, -1], [np.inf, 10]))
    out[a] = dict(N=grid, r=[round(x, 1) for x in R], s=[round(x, 1) for x in S], eps_real=float(pr[1]), eps_shuf=float(ps[1]))
    print(a, out[a])
json.dump(out, open('res_allen_running.json', 'w'), indent=1)
