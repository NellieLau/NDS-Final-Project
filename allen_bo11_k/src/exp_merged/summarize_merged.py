"""Summarize merged-plan runs (results/exp_merged/per_session/merged_*.json) into tables + figures.
Usage (repo root): python -I src/exp_merged/summarize_merged.py
Writes results/exp_merged/{sq1.csv, sq2.csv, sq3_par.csv, sq3_modes.csv, summary.json, fig_*.png}.
"""
import glob, json, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

OUT = 'results/exp_merged'
runs = {f.split('_')[-1].split('.')[0]: json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/per_session/merged_*.json'))}
NAME = {'VISp': 'V1', 'LGd': 'LGd', 'VISl': 'LM', 'VISrl': 'RL', 'VISal': 'AL', 'LP': 'LP', 'VISpm': 'PM', 'VISam': 'AM'}
S = {}

# ---------------- SQ1
r1 = []
for sid, r in runs.items():
    v = r['areas'].get('VISp')
    if v and 'sq1' in v:
        r1.append(dict(session=sid, N=v['N'], trials=v['trials'], ref=v['ref'], n_ref=v['n_ref'], **v['sq1']))
A = pd.DataFrame(r1); A.to_csv(f'{OUT}/sq1.csv', index=False)
S['sq1'] = dict(n=len(A), cos_median=float(A.cos.median()), null_median=float(A.null_mean.median()),
                wilcoxon_p=float(stats.wilcoxon(A.cos, A.null_mean, alternative='greater').pvalue),
                n_perm_sig=int((A.p_perm < 0.05).sum()), lam1_median=float(A.lam1_share.median()),
                corr_run_median=float(A.corr_g_run.median()), corr_run_pos=int((A.corr_g_run > 0).sum()),
                cv_beta_median=float(A.cv_beta.median()), refs=A.ref.value_counts().to_dict())

# ---------------- SQ2
r2 = []
for sid, r in runs.items():
    v = r['areas'].get('VISp')
    if not v or 'sq2' not in v:
        continue
    row = dict(session=sid, N=v['N'], g_dropped=v['g_dropped'], n_stationary=v['sq2']['n_stationary'])
    for k in ['orig_v1mask', 'orig', 'norm', 'stationary']:
        if k in v['sq2']:
            x = v['sq2'][k]
            row.update({f'{k}_q': x['real']['q'], f'{k}_Iinf': x['real']['Iinf'], f'{k}_c': x['real']['c'],
                        f'{k}_Iend': x['real']['I_end'], f'{k}_shufq': x['shuf']['q']})
    r2.append(row)
B = pd.DataFrame(r2); B.to_csv(f'{OUT}/sq2.csv', index=False)


def onesided(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return dict(n=int(len(x)), pos=int((x > 0).sum()), mean=float(x.mean()), median=float(np.median(x)),
                n_half=(float(1 / x.mean()) if x.mean() > 0 else None),
                p_t=float(stats.ttest_1samp(x, 0, alternative='greater').pvalue))


S['sq2'] = {k: onesided(B[f'{k}_q']) for k in ['orig_v1mask', 'orig', 'norm', 'stationary'] if f'{k}_q' in B}
S['sq2_shuf'] = {k: onesided(B[f'{k}_shufq']) for k in ['orig', 'norm', 'stationary'] if f'{k}_shufq' in B}
for a, b in [('orig', 'norm'), ('orig', 'stationary')]:
    m = B[[f'{a}_q', f'{b}_q']].dropna()
    S['sq2'][f'paired_{a}_vs_{b}'] = dict(n=int(len(m)), median_diff=float((m[f'{b}_q'] - m[f'{a}_q']).median()),
                                         n_lower=int((m[f'{b}_q'] < m[f'{a}_q']).sum()),
                                         wilcoxon_p=float(stats.wilcoxon(m[f'{a}_q'], m[f'{b}_q']).pvalue))
for k in ['orig', 'norm', 'stationary']:
    if f'{k}_Iinf' in B:
        S['sq2'][k]['Iinf_median_pos'] = float(B[f'{k}_Iinf'].dropna().median()) if B[f'{k}_Iinf'].notna().any() else None
        S['sq2'][k]['c_median'] = float(B[f'{k}_c'].dropna().median())
        S['sq2'][k]['Iend_median'] = float(B[f'{k}_Iend'].dropna().median())
S['sq2']['g_dropped_total'] = int(B.g_dropped.sum()); S['sq2']['g_dropped_mice'] = int((B.g_dropped > 0).sum())

# ---------------- SQ3 modes (V1, gain-normalised)
r3 = []
for sid, r in runs.items():
    v = r['areas'].get('VISp')
    if v and 'sq3_modes' in v:
        for k, x in v['sq3_modes'].items():
            r3.append(dict(session=sid, k=k, **x))
M = pd.DataFrame(r3); M.to_csv(f'{OUT}/sq3_modes.csv', index=False)
S['sq3_modes'] = M.groupby('k')[['noise_var', 'info', 'par_noise']].median().to_dict('index')

# ---------------- SQ3 sigma_par(N): slope real vs shuffle, all areas, both versions
r4 = []
for sid, r in runs.items():
    for a, v in r['areas'].items():
        if 'sigma_par' not in v:
            continue
        g = np.array(v['sigma_par']['grid'])
        if len(g) < 3:
            continue
        for ver in ['orig', 'norm']:
            re, sh = np.array(v['sigma_par'][ver]['real']), np.array(v['sigma_par'][ver]['shuf'])
            sr, ss = np.polyfit(g, re, 1)[0], np.polyfit(g, sh, 1)[0]
            r4.append(dict(session=sid, area=a, ver=ver, N=v['N'], slope_real=sr, slope_shuf=ss,
                           rel_diff=(sr - ss) / sh.mean(),            # excess growth per neuron, relative to shuffle level
                           ratio_end=re[-1] / sh[-1]))
P = pd.DataFrame(r4); P.to_csv(f'{OUT}/sq3_par.csv', index=False)
S['sq3_par'] = {}
for ver in ['norm', 'orig']:
    for a in NAME:
        x = P[(P.ver == ver) & (P.area == a)].rel_diff
        if len(x) >= 5:
            S['sq3_par'][f'{ver}_{a}'] = dict(n=int(len(x)), median_rel_diff_per_neuron=float(x.median()), pos=int((x > 0).sum()),
                                              wilcoxon_p=float(stats.wilcoxon(x, alternative='greater').pvalue))
    v1 = P[(P.ver == ver) & (P.area == 'VISp')].rel_diff; oth = P[(P.ver == ver) & (P.area != 'VISp')].rel_diff
    S['sq3_par'][f'{ver}_V1_vs_others_mwu_p'] = float(stats.mannwhitneyu(v1, oth, alternative='greater').pvalue)
json.dump(S, open(f'{OUT}/summary.json', 'w'), indent=1, default=float)

# ---------------- figures
plt.rcParams.update({'font.size': 11})
# SQ1
fig, ax = plt.subplots(figsize=(9, 4))
A2 = A.sort_values('cos').reset_index(drop=True)
ax.vlines(A2.index, 0, A2.null_p95, color='0.8', lw=6, label='null (g shuffled within condition) 0-95%')
ax.scatter(A2.index, A2.null_mean, color='0.45', s=18, label='null mean', zorder=3)
ax.scatter(A2.index, A2.cos, color='#0d6b66', s=34, label='|cos(e1, beta)| real', zorder=4)
ax.set_xlabel('mouse (sorted by |cos|)'); ax.set_ylabel('|cos(e1, β)|'); ax.set_ylim(0, 1)
ax.set_title(f'SQ1 - V1 top noise mode vs brain-wide gain coupling (n = {len(A)} mice)'); ax.legend(loc='upper left', fontsize=9)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_sq1.png', dpi=140); plt.close(fig)
# SQ2
cols = [c for c in ['orig_q', 'norm_q', 'stationary_q'] if c in B]
lab = {'orig_q': 'original', 'norm_q': '/ g (gain-normalised)', 'stationary_q': 'stationary only'}
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for _, row in B.iterrows():
    ys = [row[c] * 1e3 for c in cols]; ax.plot(range(len(cols)), ys, color='#0d6b66', alpha=.25, marker='o', ms=3)
ax.plot(range(len(cols)), [B[c].median() * 1e3 for c in cols], color='k', lw=3, marker='o', label='median')
ax.plot(range(len(cols)), [B[c.replace('_q', '_shufq')].median() * 1e3 for c in cols], color='0.5', lw=2, ls='--', marker='s', label='shuffle median')
ax.axhline(0, color='0.3', lw=.8); ax.set_xticks(range(len(cols))); ax.set_xticklabels([lab[c] for c in cols])
ax.set_ylabel('q = 1/n_half (x1e-3)'); ax.set_title('SQ2 - V1 saturation index, three versions (line = mouse)'); ax.legend(fontsize=9)
lo, hi = np.nanpercentile(B[cols].values * 1e3, [2, 98]); ax.set_ylim(min(lo, -1), hi * 1.1)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_sq2.png', dpi=140); plt.close(fig)
# SQ3 sigma_par ratio vs N
fig, axs = plt.subplots(1, 2, figsize=(12, 4.3), sharey=True)
colors = {'VISp': '#0d6b66'}
for ax, ver in zip(axs, ['norm', 'orig']):
    for a in NAME:
        curves = []
        for sid, r in runs.items():
            v = r['areas'].get(a)
            if v and 'sigma_par' in v:
                g = v['sigma_par']['grid']; re = np.array(v['sigma_par'][ver]['real']); sh = np.array(v['sigma_par'][ver]['shuf'])
                curves.append(pd.Series(re / sh, index=g))
        if not curves:
            continue
        D = pd.concat(curves, axis=1); cnt = D.notna().sum(1); med = D.median(1)[cnt >= max(3, len(curves) // 2)]
        ax.plot(med.index, med.values, lw=3 if a == 'VISp' else 1.3, color=colors.get(a, None) if a == 'VISp' else None,
                alpha=1 if a == 'VISp' else .7, label=NAME[a])
    ax.axhline(1, color='0.3', lw=.8, ls=':'); ax.set_xlabel('N (neurons)')
    ax.set_title(f'SQ3 - signal-aligned noise, real / shuffle ({"gain-normalised" if ver == "norm" else "original"})')
axs[0].set_ylabel('sigma2_par real / shuffle (median over mice)'); axs[0].legend(fontsize=9, ncol=2)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_sq3_par.png', dpi=140); plt.close(fig)
# SQ3 modes
fig, ax = plt.subplots(figsize=(7, 4))
ks = ['top1', 'top3', 'top5', 'top10']; Mm = M.groupby('k')[['noise_var', 'info', 'par_noise']].median().reindex(ks)
x = np.arange(len(ks)); w = .27
ax.bar(x - w, Mm['noise_var'], w, label='share of noise variance', color='0.6')
ax.bar(x, Mm['par_noise'], w, label='share of signal-aligned noise', color='#b4432f')
ax.bar(x + w, Mm['info'], w, label='share of information', color='#0d6b66')
ax.set_xticks(x); ax.set_xticklabels(['top 1', 'top 3', 'top 5', 'top 10']); ax.set_ylabel('share (median over mice)')
ax.set_title('SQ3 - V1 (gain-normalised) noise-mode decomposition'); ax.legend(fontsize=9)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_sq3_modes.png', dpi=140); plt.close(fig)
print(json.dumps(S, indent=1, default=float))
