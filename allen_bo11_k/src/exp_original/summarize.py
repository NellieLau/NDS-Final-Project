"""Aggregate agent B (plan v1) results across 32 sessions: per-area stats, hierarchy, figures.
Usage (repo root): python -I src/exp_original/summarize.py
"""
import glob, json, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

OUT = 'results/exp_original'
ORDER = ['LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'VISpm', 'VISam', 'LP']
RANK = {'LGd': 0, 'VISp': 1, 'VISl': 2, 'VISrl': 2, 'VISal': 2, 'VISpm': 3, 'VISam': 3}
VERS = ['raw', 'speed_regressed', 'gain_removed', 'stationary', 'running']
rows, curves = [], []
for f in sorted(glob.glob(f'{OUT}/sessions/orig_*.json')):
    sid = f.split('_')[-1][:9]
    for a, v in json.load(open(f))['areas'].items():
        base = dict(session=sid, area=a, N=v['N'], trials=v['trials'], frac_stat=v['frac_stationary'],
                    gain_run_r=v.get('gain_running_corr'), state_tpd=v['state_trials_per_dir'])
        for ver in VERS:
            x = v.get(ver)
            if not x or 'error' in x:
                continue
            g = x['geometry']
            r = dict(base, version=ver, Nmax=x['Nmax'], slope=x.get('slope'), intercept=x.get('intercept'), Nstar=x.get('Nstar'),
                     se_jk=x.get('slope_se_jk'), eps=x.get('fit_eps'), ang_dmu=g['ang_pc1_dmu'], ang_gain=g['ang_pc1_gain'],
                     pc1_share=g['pc1_var_share'], info_pc1=g['info_share_pc1'], info_top5=g['info_share_top5'],
                     sigpar_ratio_last=g['sigpar_real'][-1] / g['sigpar_ind'][-1],
                     sigpar_ratio_first=g['sigpar_real'][0] / g['sigpar_ind'][0])
            if ver == 'raw':
                r['slope_shuf'] = x['shufcheck'].get('slope'); r['icpt_shuf'] = x['shufcheck'].get('intercept')
                r.update({f'lda_real_{k}': z['real'] for k, z in v['lda'].items()}); r.update({f'lda_shuf_{k}': z['shuf'] for k, z in v['lda'].items()})
                curves.append(dict(session=sid, area=a, grid=x['grid'], R=x['R'], sg=g['sigpar_grid'], sr=g['sigpar_real'], si=g['sigpar_ind']))
            rows.append(r)
D = pd.DataFrame(rows); D.to_csv(f'{OUT}/per_area_session_version.csv', index=False)
raw = D[D.version == 'raw']


def t1(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return (float(stats.ttest_1samp(x, 0, alternative='greater').pvalue), float(stats.wilcoxon(x, alternative='greater').pvalue)) if len(x) >= 3 else (np.nan, np.nan)


S1 = []
for a in ORDER:
    g = raw[raw.area == a]
    if g.empty:
        continue
    pt, pw = t1(g.slope)
    S1.append(dict(area=a, k=len(g), Nmax=f'{g.Nmax.min()}–{g.Nmax.max()}', slope_mean=g.slope.mean(), slope_pos=f'{(g.slope > 0).sum()}/{len(g)}',
                   p_t=pt, p_w=pw, jk_sig=f'{((g.slope - 1.645 * g.se_jk) > 0).sum()}/{len(g)}', icpt=g.intercept.mean(),
                   Nstar_med=g.Nstar.dropna().median() if g.Nstar.notna().any() else np.nan,
                   shuf_agree=stats.spearmanr(g.slope, g.slope_shuf).correlation if len(g) > 2 else np.nan,
                   slope_shuf_mean=g.slope_shuf.mean()))
S1 = pd.DataFrame(S1); S1.to_csv(f'{OUT}/sq1_per_area.csv', index=False)

S2 = raw.groupby('area')[['ang_dmu', 'ang_gain', 'pc1_share', 'info_pc1', 'info_top5', 'sigpar_ratio_first', 'sigpar_ratio_last']].median().reindex(ORDER).dropna(how='all')
S2.to_csv(f'{OUT}/sq2_per_area.csv')

S3 = []
for a in ORDER:
    g = D[D.area == a]
    rr = g[g.version == 'raw'].set_index('session')
    if rr.empty:
        continue
    row = dict(area=a)
    for ver in ['speed_regressed', 'gain_removed']:
        v = g[g.version == ver].set_index('session'); c = rr.index.intersection(v.index)
        row[f'{ver}_slope'] = v.loc[c, 'slope'].mean()
        row[f'{ver}_icpt'] = v.loc[c, 'intercept'].mean()
        row[f'{ver}_p_slope'] = stats.wilcoxon(rr.loc[c, 'slope'], v.loc[c, 'slope']).pvalue if len(c) >= 5 else np.nan
        row[f'{ver}_p_icpt'] = stats.wilcoxon(rr.loc[c, 'intercept'], v.loc[c, 'intercept']).pvalue if len(c) >= 5 else np.nan
        row[f'{ver}_ang_dmu'] = v.loc[c, 'ang_dmu'].median(); row[f'{ver}_ang_gain'] = v.loc[c, 'ang_gain'].median()
    st, ru = g[g.version == 'stationary'].set_index('session'), g[g.version == 'running'].set_index('session')
    c = st.index.intersection(ru.index)
    row.update(state_k=len(c), stat_slope=st.loc[c, 'slope'].mean() if len(c) else np.nan, run_slope=ru.loc[c, 'slope'].mean() if len(c) else np.nan,
               state_p=stats.wilcoxon(st.loc[c, 'slope'], ru.loc[c, 'slope']).pvalue if len(c) >= 5 else np.nan,
               stat_Nmax=f'{st.loc[c, "Nmax"].min()}–{st.loc[c, "Nmax"].max()}' if len(c) else '')
    S3.append(row)
S3 = pd.DataFrame(S3); S3.to_csv(f'{OUT}/sq3_per_area.csv', index=False)

h = raw[raw.area.isin(RANK)]
kw = stats.kruskal(*[x.slope.values for _, x in raw.groupby('area')])
sp = stats.spearmanr(h.area.map(RANK), h.slope)
lda = raw.groupby('area')[[c for c in raw.columns if c.startswith('lda_')]].mean().reindex(ORDER).dropna(how='all')
lda.to_csv(f'{OUT}/e5_lda.csv')
json.dump(dict(kruskal_H=kw.statistic, kruskal_p=kw.pvalue, spearman_rho=sp.correlation, spearman_p=sp.pvalue,
               n_area_sessions=len(raw), n_sessions=raw.session.nunique()), open(f'{OUT}/hierarchy.json', 'w'), indent=1)

# ---- figures
COL = dict(zip(ORDER, ['#7a5195', '#0d6b66', '#3f8f6b', '#6aa84f', '#a3b13a', '#d17b0f', '#c0392b', '#666666']))
fig, axs = plt.subplots(2, 4, figsize=(15, 7), sharex=True)
for ax, a in zip(axs.flat, ORDER):
    for c in [c for c in curves if c['area'] == a]:
        ax.plot(c['grid'], 1 / np.array(c['R']), color=COL[a], alpha=.35, lw=1)
    ax.axhline(1, color='k', ls=':', lw=1)
    r = S1[S1.area == a]
    if len(r):
        r = r.iloc[0]; ax.set_title(f"{a} · {r.k} mice · slope>0 {r.slope_pos} · p={r.p_t:.3f}", fontsize=10)
    ax.set_xlabel('N'); ax.set_ylabel('1/R = I_ind / I_real'); ax.set_ylim(0, 2)
fig.suptitle('SQ1 · 1/R vs N per mouse (raw). Rising line = real falls behind independent (information-limiting).')
fig.tight_layout(); fig.savefig(f'{OUT}/fig1_invR_vs_N.png', dpi=120); plt.close(fig)

fig, axs = plt.subplots(1, 3, figsize=(15, 4.5))
for j, (col, lab) in enumerate([('ang_dmu', '∠(noise PC1, Δμ) [deg]'), ('ang_gain', '∠(noise PC1, gain axis) [deg]'), ('pc1_share', 'PC1 share of noise variance')]):
    data = [raw[raw.area == a][col].values for a in ORDER if a in set(raw.area)]
    axs[j].boxplot(data, tick_labels=[a for a in ORDER if a in set(raw.area)]); axs[j].set_ylabel(lab); axs[j].tick_params(axis='x', rotation=45)
    if 'ang' in col: axs[j].axhline(90, color='k', ls=':', lw=1)
fig.suptitle('SQ2 · noise geometry per area (raw, one value per mouse)'); fig.tight_layout(); fig.savefig(f'{OUT}/fig2_pc1_angles.png', dpi=120); plt.close(fig)

fig, ax = plt.subplots(figsize=(13, 4.8))
vs = ['raw', 'speed_regressed', 'gain_removed', 'stationary', 'running']; w = .16
for i, ver in enumerate(vs):
    m, e = [], []
    for a in ORDER:
        x = D[(D.area == a) & (D.version == ver)].slope.dropna()
        m.append(x.mean() if len(x) else np.nan); e.append(x.std(ddof=1) / np.sqrt(len(x)) if len(x) > 1 else np.nan)
    ax.bar(np.arange(len(ORDER)) + (i - 2) * w, m, w, yerr=e, label=ver, capsize=2)
ax.axhline(0, color='k', lw=.8); ax.set_xticks(range(len(ORDER))); ax.set_xticklabels(ORDER); ax.set_ylabel('1/R slope (mean ± SEM over mice)')
ax.legend(ncol=5, fontsize=9); ax.set_title('SQ3 · 1/R slope across running versions × area (stationary/running: balanced subsets, fewer mice)')
fig.tight_layout(); fig.savefig(f'{OUT}/fig3_slope_versions.png', dpi=120); plt.close(fig)

fig, axs = plt.subplots(2, 4, figsize=(15, 7), sharex=True)
for ax, a in zip(axs.flat, ORDER):
    for c in [c for c in curves if c['area'] == a]:
        ax.plot(c['sg'], np.array(c['sr']) / np.array(c['si']), color=COL[a], alpha=.35, lw=1)
    ax.axhline(1, color='k', ls=':', lw=1); ax.set_title(a); ax.set_xlabel('N'); ax.set_ylabel('σ²∥ real / independent')
fig.suptitle('SQ2 · noise variance along Δμ vs N, real ÷ independent (per mouse)'); fig.tight_layout(); fig.savefig(f'{OUT}/fig4_sigpar_vs_N.png', dpi=120); plt.close(fig)

pd.set_option('display.width', 250); pd.set_option('display.max_columns', 40)
print(S1.round(4).to_string(index=False)); print(S2.round(3).to_string()); print(S3.round(4).to_string(index=False)); print(lda.round(3).to_string())
print('hierarchy', json.load(open(f'{OUT}/hierarchy.json')))
