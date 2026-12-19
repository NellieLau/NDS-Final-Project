"""Summarise results/mech/fan_<sid>.json -> results/mech/fan_summary.json, fan_per_mouse.csv, fig_fan.png.
Saturation-fit numbers (q, intercept = 1/I_inf, slope = 1/c) for raw / divide / regress come from Plan C
(results/exp_factors/fac_<sid>_main.json); stimulus-dependent subtraction q from Nellie
(nellie_repo/allen_bo11_k/results/prof/sub_real_per_mouse.csv, q_sub10, same pipeline)."""
import json, os, numpy as np, pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

EX = '763673393'
M4 = ['raw', 'reg', 'div', 'sub']
LAB = {'raw': 'raw', 'reg': 'regress ĝ\n(subtract fixed βĝ)', 'div': 'divide by ĝ', 'sub': 'stimulus-dependent\nsubtraction'}
SH = {'raw': 'raw', 'reg': 'regress', 'div': 'divide', 'sub': 'stim.-dep.\nsubtract'}
COL = {'raw': '#555555', 'reg': '#c0502a', 'div': '#2a6fb0', 'sub': '#1b8a7a'}
S = open('results/exp_factors/v1_sessions.txt').read().split()
F = {s: json.load(open(f'results/mech/fan_{s}.json')) for s in S}
nel = pd.read_csv(('results/prof/' if os.path.isdir('results/prof') else '/scratch/qt2113/nellie_repo/allen_bo11_k/results/prof/') + 'sub_real_per_mouse.csv', index_col=0)

rows = []
for s in S:
    r = dict(session=s, N=F[s]['N'])
    for m in M4:
        r[f'mean_{m}'], r[f'fan_{m}'], r[f'share_{m}'] = F[s][m]['mean_slope'], F[s][m]['fan'], F[s][m]['fan_share']
    d = json.load(open(f'results/exp_factors/fac_{s}_main.json'))
    for m, v in (('raw', d['orig']), ('div', d['main']['total_gain']), ('reg', d['gainreg']['total'])):
        r[f'q_{m}'], r[f'icpt_{m}'], r[f'slope_{m}'] = v['q'] * 1e3, v['intercept'] * 1e3, v['slope']
    r['q_sub'] = nel.loc[int(s), 'q_sub10']
    rows.append(r)
df = pd.DataFrame(rows)
df.to_csv('results/mech/fan_per_mouse.csv', index=False)


def paired(x, y):
    dd = np.asarray(y) - np.asarray(x)
    return dict(median_before=float(np.median(x)), median_after=float(np.median(y)), median_change=float(np.median(dd)),
                n_lower=int((dd < 0).sum()), n=len(dd), p=float(wilcoxon(dd).pvalue))


out = dict(n=len(df))
for m in M4[1:]:
    out[m] = dict(mean_axis=paired(df.mean_raw, df[f'mean_{m}']), fan=paired(df.fan_raw, df[f'fan_{m}']),
                  q=paired(df.q_raw, df[f'q_{m}']))
for m in ('reg', 'div'):
    out[m]['intercept'] = paired(df.icpt_raw, df[f'icpt_{m}'])
    out[m]['slope'] = paired(df.slope_raw, df[f'slope_{m}'])
out['raw_levels'] = dict(mean_axis=float(df.mean_raw.median()), fan=float(df.fan_raw.median()),
                         fan_share=float(df.share_raw.median()))
# exploratory (same trials; q is noisy): does the raw fan predict how much division / subtraction lowers q?
for m in ('div', 'sub', 'reg'):
    for x in ('fan_raw', 'share_raw'):
        rho, p = spearmanr(df[x], df[f'q_{m}'] - df.q_raw)
        out[f'pred_{x}_dq_{m}'] = dict(rho=float(rho), p=float(p))
json.dump(out, open('results/mech/fan_summary.json', 'w'), indent=1)

# ---------------- figure
fig = plt.figure(figsize=(16, 8.4))
gs = fig.add_gridspec(2, 4, hspace=0.55, wspace=0.32)
e = F[EX]
for i, m in enumerate(M4):
    ax = fig.add_subplot(gs[0, i])
    p = e[m]['pts']; u, g, sd = np.array(p['u']), np.array(p['dg']), np.array(p['side'])
    edges = np.quantile(g, np.linspace(0, 1, 9))
    for side, c, nm in ((-1, '#d08a2e', 'stimulus A'), (1, '#6a4fb0', 'stimulus B')):
        k = sd == side
        b = np.clip(np.digitize(g[k], edges[1:-1]), 0, 7)
        xm = [g[k][b == j].mean() for j in range(8)]
        ym = [np.median(u[k][b == j]) for j in range(8)]
        ax.plot(xm, ym, 'o', color=c, ms=5, label=nm)
        A = np.c_[np.ones(k.sum()), g[k]]
        cf = np.linalg.lstsq(A, u[k], rcond=None)[0] if np.isfinite(u[k]).all() else (0, 0)
        xx = np.array([edges[0], edges[-1]]); ax.plot(xx, cf[0] + cf[1] * xx, color=c, lw=1.6)
    ax.axhline(0, color='#999', lw=.6)
    ax.set_ylim(-2.6, 2.6); ax.set_xlim(edges[0], edges[-1])
    ax.set_title(('abcd'[i]) + '  ' + LAB[m].replace('\n', ' '), loc='left', fontsize=11, fontweight='bold')
    ax.text(.03, .04, f'fan = {e[m]["fan"]:.2f}', transform=ax.transAxes, fontsize=11)
    ax.set_xlabel('ĝ − mean ĝ in its condition')
    if i == 0:
        ax.set_ylabel('position on signal axis ŝ\n(A mean = −1, B mean = +1)')
        ax.legend(fontsize=9, loc='upper left', frameon=False)
fig.text(0.07, 0.965, f'Example mouse {EX} (N = {e["N"]}): binned medians over 8 direction pairs × 5 TFs; axes from the other trial half',
         fontsize=11, color='#444')


def strip(ax, key, title, ylab, ref=None):
    xs = np.arange(4)
    for _, r in df.iterrows():
        ax.plot(xs, [r[f'{key}_{m}'] for m in M4], color='#bbb', lw=.6, zorder=1)
    for j, m in enumerate(M4):
        v = df[f'{key}_{m}'].values
        ax.scatter(np.full(len(v), j) + np.random.default_rng(j).uniform(-.08, .08, len(v)), v, s=14, color=COL[m], zorder=2)
        ax.hlines(np.median(v), j - .25, j + .25, color='k', lw=2.5, zorder=3)
    ax.axhline(0, color='#888', lw=.8)
    if ref is not None:
        ax.axhline(ref, color='#888', lw=.8, ls='--')
    ax.set_xticks(xs); ax.set_xticklabels([SH[m] for m in M4], fontsize=9)
    ax.set_title(title, loc='left', fontsize=11.5, fontweight='bold'); ax.set_ylabel(ylab)


ax = fig.add_subplot(gs[1, 0])
strip(ax, 'mean', 'e  stretch along mean axis m̂', 'slope on ĝ along m̂\n(1 = moves like the mean)', ref=1)
ax = fig.add_subplot(gs[1, 1])
strip(ax, 'fan', 'f  fan along signal axis ŝ', 'fan (1 = full multiplicative)', ref=1)
ax = fig.add_subplot(gs[1, 2])
for j, (m, c) in enumerate((('reg', COL['reg']), ('div', COL['div']))):
    for k, (key, off) in enumerate((('icpt', -.17), ('slope', .17))):
        base = df[f'{key}_raw'].values
        v = (df[f'{key}_{m}'].values - base) / np.abs(base).mean()
        x = j + off
        ax.scatter(np.full(len(v), x) + np.random.default_rng(10 * j + k).uniform(-.05, .05, len(v)), v, s=12,
                   color=c, alpha=.9 if key == 'icpt' else .45, marker='o' if key == 'icpt' else 's')
        ax.hlines(np.median(v), x - .11, x + .11, color='k', lw=2.3)
ax.axhline(0, color='#888', lw=.8)
ax.set_xticks([-.17, .17, .83, 1.17]); ax.set_xticklabels(['intercept\n1/I∞', 'slope\n1/c', 'intercept\n1/I∞', 'slope\n1/c'], fontsize=8.5)
ax.text(0, -0.2, 'regress ĝ', transform=ax.get_xaxis_transform(), ha='center', fontsize=9.5, color=COL['reg'])
ax.text(1, -0.2, 'divide by ĝ', transform=ax.get_xaxis_transform(), ha='center', fontsize=9.5, color=COL['div'])
ax.set_ylabel('change vs raw\n(÷ mean |raw value|)')
ax.set_title('g  which fit term moves', loc='left', fontsize=11.5, fontweight='bold')
ax = fig.add_subplot(gs[1, 3])
strip(ax, 'q', 'h  saturation q', 'q = intercept / slope (×10⁻³)')
ax.set_ylim(-8, 12)
plt.savefig('results/mech/fig_fan.png', dpi=130, bbox_inches='tight')
print(json.dumps({k: out[k] for k in ('raw_levels', 'reg', 'div', 'sub')}, indent=0)[:3500])
print({k: v for k, v in out.items() if k.startswith('pred')})
