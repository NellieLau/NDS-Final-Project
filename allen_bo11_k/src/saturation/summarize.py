"""Across-session summary (TORCH_PROMPT step 4), same logic as make_fig.py, plus the checks from the review.
Usage (from results/saturation): python -I summarize.py [min_units=30]
Writes table_B2.md / table_B2.csv / fig_invI_vs_invN.png in the current directory.

Main (make_fig.py logic, restricted to areas with N >= min_units):
  q = intercept/slope of 1/I vs 1/N (= 1/n_half), one-sided t-test q > 0 across sessions per area,
  pooled sign test over all area x session, real / shuffle at max N, masked lin extrapolation error.
Extra controls (review 2026-12-13, no method change):
  q_shuf from the shuffle curves (null), paired one-sided t-test q_real - q_shuf > 0,
  per-session sign test (median q over a session's areas) so areas from one mouse count once.
"""
import sys, json, glob, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

MIN = int(sys.argv[1]) if len(sys.argv) > 1 else 30
ORDER = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'LP', 'VISpm', 'VISam']
NAME = {'LGd': 'LGd', 'VISp': 'V1', 'VISl': 'LM', 'VISrl': 'RL', 'VISal': 'AL', 'LP': 'LP', 'VISpm': 'PM', 'VISam': 'AM'}
runs = {f.split('_')[1].split('.')[0]: json.load(open(f)) for f in sorted(glob.glob('sat_*.json'))}

rec = []
for sid, r in runs.items():
    for a, v in r['areas'].items():
        x = v['all']
        if x['N'] < MIN:
            continue
        re, sh = x['real'], x['shuf']
        rec.append(dict(session=sid, area=a, N=x['N'], trials=x['trials'],
                        q=re['intercept'] / re['slope'], q_shuf=sh['intercept'] / sh['slope'],
                        intercept=re['intercept'], I_end=re['I_mean'][-1], I_end_shuf=sh['I_mean'][-1],
                        err=re['masked']['lin']['err_end']))
D = pd.DataFrame(rec)
D.to_csv('per_area_session.csv', index=False)

def t1(v):  # one-sided t-test mean > 0
    v = np.asarray(v)
    if len(v) < 2:
        return np.nan
    return float(1 - stats.t.cdf(v.mean() / (v.std(ddof=1) / np.sqrt(len(v))), len(v) - 1))

rows = []
for a in ORDER:
    g = D[D.area == a]
    if g.empty:
        continue
    qm = g.q.mean()
    rows.append(dict(area=NAME[a], sessions=len(g), N_range=f'{g.N.min()}–{g.N.max()}',
                     int_pos=f'{(g.q > 0).sum()}/{len(g)}', n_half=(1 / qm if qm > 0 else np.inf), p_t=t1(g.q),
                     real_over_shuf=float((g.I_end / g.I_end_shuf).mean()), lin_err_pct=100 * g.err.mean(),
                     shuf_int_pos=f'{(g.q_shuf > 0).sum()}/{len(g)}', p_real_minus_shuf=t1(g.q - g.q_shuf)))
T = pd.DataFrame(rows)
npos = int((D.q > 0).sum()); p_all = stats.binomtest(npos, len(D), 0.5, alternative='greater').pvalue
ms = D.groupby('session').q.median(); p_sess = stats.binomtest(int((ms > 0).sum()), len(ms), 0.5, alternative='greater').pvalue
nps = int((D.q_shuf > 0).sum()); p_shuf = stats.binomtest(nps, len(D), 0.5, alternative='greater').pvalue
T.to_csv('table_B2.csv', index=False)

fmt = lambda v: '∞' if not np.isfinite(v) else f'{v:,.0f}'
fp = lambda v: '—' if not np.isfinite(v) else (f'{v:.3f}' if v >= 0.001 else '<0.001')
md = [f'# Table B2 · saturation across sessions (areas with N ≥ {MIN}; all trials)', '',
      f'{len(runs)} sessions, {len(D)} area × session.', '',
      '| area | sessions | N range | intercept > 0 | n½ = 1/mean(q) | one-sided p (t) | real ÷ shuffle | lin extrapolation err | shuffle intercept > 0 | p (q_real − q_shuf > 0) |',
      '|---|---|---|---|---|---|---|---|---|---|']
for _, r in T.iterrows():
    md.append(f"| {r.area} | {r.sessions} | {r.N_range} | {r.int_pos} | {fmt(r.n_half)} | {fp(r.p_t)} | {r.real_over_shuf:.2f} | {r.lin_err_pct:+.0f}% | {r.shuf_int_pos} | {fp(r.p_real_minus_shuf)} |")
md += ['', f'- Pooled sign test (area × session): {npos}/{len(D)} intercepts > 0, one-sided p = {fp(p_all)}.',
       f'- Per-session sign test (median q per session): {int((ms > 0).sum())}/{len(ms)} > 0, p = {fp(p_sess)}.',
       f'- Shuffle null (same sign test on q_shuf): {nps}/{len(D)} > 0, p = {fp(p_shuf)}.']
open('table_B2.md', 'w').write('\n'.join(md) + '\n')
print('\n'.join(md))

# 1/I vs 1/N, one panel per area, one line per session
areas = [a for a in ORDER if a in set(D.area)]
fig, axs = plt.subplots(2, 4, figsize=(15, 7), squeeze=False)
for ax, a in zip(axs.flat, areas):
    for _, r in D[D.area == a].iterrows():
        x = runs[r.session]['areas'][a]['all']['real']
        I = np.array(x['I_mean']); n = np.arange(1, len(I) + 1); sel = (n >= 10) & (I > 0)
        l, = ax.plot(1 / n[sel], 1 / I[sel], lw=1, alpha=.7)
        xx = np.r_[0, 1 / 10]; ax.plot(xx, x['intercept'] + x['slope'] * xx, ls=':', lw=.8, color=l.get_color())
    ax.axhline(0, color='k', lw=.5); ax.set_xlim(0, .105)
    ax.set_title(f'{NAME[a]} ({a}) · {int((D.area == a).sum())} sessions'); ax.set_xlabel('1/N'); ax.set_ylabel('1/I  (rad²)')
for ax in list(axs.flat)[len(areas):]:
    ax.axis('off')
fig.suptitle('1/I vs 1/N (n ≥ 10), real data, all trials · dotted = regression; intercept > 0 ⇒ saturation')
fig.tight_layout(); fig.savefig('fig_invI_vs_invN.png', dpi=130)
print('saved table_B2.md, table_B2.csv, per_area_session.csv, fig_invI_vs_invN.png')
