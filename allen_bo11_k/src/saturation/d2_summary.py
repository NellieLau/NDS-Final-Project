"""Summarize D2 (d2_*.npz) into results/d2/d2_report.md + d2_q.csv.
Usage (repo root): python -I src/saturation/d2_summary.py [dir=results/d2]
q = intercept/slope of 1/I vs 1/N (n >= 10, I > 0), as saturation.py, computed on the curve up to M neurons.
"""
import sys, glob, numpy as np, pandas as pd
from scipy import stats

ORDER = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
MS = [30, 45, 60, 0]          # 0 = each area-session's full N (as table B2)
DIR = sys.argv[1] if len(sys.argv) > 1 else 'results/d2'
SCEN = ['null_gauss', 'null_poiss', 'null_half', 'sat8000', 'sat4000', 'sat2000', 'sat1000', 'sat500', 'sat250', 'sat500_half', 'real_cov']


def q(I, M):
    I = I[:M] if M else I
    n = np.arange(1, len(I) + 1); s = (n >= 10) & (I > 0)
    if s.sum() < 3:
        return np.nan
    b = np.linalg.lstsq(np.c_[np.ones(s.sum()), 1 / n[s]], 1 / I[s], rcond=None)[0]
    return b[0] / b[1]


rows = []
for f in sorted(glob.glob(f'{DIR}/d2_*.npz')):
    sid = f.split('_')[-1].split('.')[0]
    for a, v in np.load(f, allow_pickle=True)['res'].item().items():
        for sc in [x for x in SCEN if x in v]:
            for r, (e, t) in enumerate(zip(v[sc]['est'], v[sc]['truth'])):
                for M in MS:
                    if M and v['N'] < M:
                        continue
                    rows.append(dict(session=sid, area=a, N=v['N'], scen=sc, rep=r, M=M, q_est=q(e, M), q_true=q(t, M)))
D = pd.DataFrame(rows)
D.to_csv(f'{DIR}/d2_q.csv', index=False)
SCEN = [x for x in SCEN if x in set(D.scen)]
reps = D.rep.max() + 1
Mname = lambda M: 'full N' if M == 0 else f'N = {M}'
L = [f'# D2 · calibration of the saturation metric', '',
     f'{D.session.nunique()} sessions, {D[(D.scen == "null_gauss") & (D.M == 0) & (D.rep == 0)].shape[0]} area x session templates, {reps} reps per scenario.', '']

# 1. bias: estimate - truth (same orderings), by N bin
D['Nbin'] = pd.cut(D.N, [29, 45, 60, 90, 200], labels=['30-45', '46-60', '61-90', '91-198'])
full = D[D.M == 0]
L += ['## 1 · Bias from finite trials (median q_est − q_truth, full N, ×1e-3)', '',
      '| scenario | ' + ' | '.join(f'N {b}' for b in full.Nbin.cat.categories) + ' |', '|---' * (1 + len(full.Nbin.cat.categories)) + '|']
for sc in SCEN:
    g = full[full.scen == sc]
    L.append(f'| {sc} | ' + ' | '.join(f'{1e3 * (x.q_est - x.q_true).median():+.2f}' for _, x in g.groupby('Nbin', observed=False)) + ' |')
L += ['', '## 2 · Spread of q under no saturation (null_gauss, full N, ×1e-3)', '',
      '| N bin | SD of q_truth (ordering noise only) | SD of q_est (ordering + trials) | median q_est |', '|---|---|---|---|']
for b, x in full[full.scen == 'null_gauss'].groupby('Nbin', observed=False):
    L.append(f'| {b} | {1e3 * x.q_true.std():.2f} | {1e3 * x.q_est.std():.2f} | {1e3 * x.q_est.median():+.2f} |')
rho = [stats.spearmanr(x.N, x.q_est).correlation for _, x in full[full.scen == 'null_gauss'].groupby('rep')]
L += ['', f'Spearman ρ(q_est, N) under null_gauss: mean over reps {np.mean(rho):+.2f} (real data: +0.32).', '']


# 3. detection rate of the real test design: per area, one-sided t across that area's sessions (N >= M), per rep
def rate(sc, M):
    out = {}
    for a in ORDER:
        g = D[(D.scen == sc) & (D.M == M) & (D.area == a)]
        ps = []
        for r, x in g.groupby('rep'):
            v = x.q_est.dropna().values
            if len(v) >= 3:
                ps.append(stats.ttest_1samp(v, 0, alternative='greater').pvalue)
        out[a] = (np.mean(np.array(ps) < 0.05) if ps else np.nan, g[g.rep == 0].shape[0])
    return out


for M in MS:
    L += [f'## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, {Mname(M)})', '',
          '| scenario | ' + ' | '.join(ORDER) + ' |', '|---' * (1 + len(ORDER)) + '|']
    ks = None
    for sc in SCEN:
        rr = rate(sc, M); ks = rr
        L.append(f'| {sc} | ' + ' | '.join('—' if np.isnan(rr[a][0]) else f'{100 * rr[a][0]:.0f}%' for a in ORDER) + ' |')
    L.append('| (sessions) | ' + ' | '.join(str(ks[a][1]) for a in ORDER) + ' |')
    L.append('')

# 4. truth of the saturation scenarios (what n_half the generator actually produced) and real_cov
L += ['## 4 · What the generators produced (median over templates, full N)', '', '| scenario | median q_truth (×1e-3) | median n½ = 1/q_truth | median q_est (×1e-3) |', '|---|---|---|---|']
for sc in SCEN:
    g = full[full.scen == sc]
    qt = g.q_true.median()
    L.append(f'| {sc} | {1e3 * qt:+.2f} | {"∞" if qt <= 0 else f"{1 / qt:,.0f}"} | {1e3 * g.q_est.median():+.2f} |')
L += ['', 'real_cov caveat: its truth is the plug-in curve of the noisy template (f\', Σ estimated from 15 trials/condition), which is inflated at large n, so its q_truth sits ~1–2.5e-3 below the real-data estimate. Use it only for est vs truth (bias), not for power.', '']
open(f'{DIR}/d2_report.md', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
