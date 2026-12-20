"""S4 (agent C): pool fac_<sid>_{main,win}.json + cov_<sid>.json into tables, 3 figures and REPORT.md.
Usage (repo root): python -I src/exp_factors/summarize.py
"""
import json, glob, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

OUT = 'results/exp_factors'
LAB = {'gain': 'gain ÷ ĝ', 'gainreg': 'gain (regress)', 'speed': 'speed', 'drift': 'slow drift', 'pupil': 'pupil', 'lgd': 'LGd input'}


def wil(x):
    x = np.asarray([v for v in x if np.isfinite(v)])
    if len(x) < 5 or np.allclose(x, 0):
        return np.nan
    return float(stats.wilcoxon(x).pvalue)


def holm(ps):
    ps = np.asarray(ps, float); o = np.argsort(np.where(np.isfinite(ps), ps, 9)); m = np.isfinite(ps).sum()
    adj = np.full_like(ps, np.nan); run = 0.0
    for r, i in enumerate(o):
        if not np.isfinite(ps[i]):
            continue
        run = max(run, min(1.0, (m - r) * ps[i])); adj[i] = run
    return adj


def effects(blocks, factors):
    """per mouse: total, null, total-null, unique for q and relative sigma_par"""
    rows = []
    for sid, orig, b in blocks:
        for f in factors:
            if f'total_{f}' not in b:
                continue
            tq = b[f'total_{f}']['q'] - orig['q']
            nq = np.mean([x['q'] for x in b[f'null_{f}']]) - orig['q']
            ts = b[f'total_{f}']['sigpar'] / orig['sigpar'] - 1
            ns = np.mean([x['sigpar'] for x in b[f'null_{f}']]) / orig['sigpar'] - 1
            uq = b['all']['q'] - b[f'allbut_{f}']['q']
            us = b['all']['sigpar'] / b[f'allbut_{f}']['sigpar'] - 1
            rows.append(dict(session=sid, factor=f, total=tq, null=nq, diff=tq - nq, unique=uq,
                             sig_total=ts, sig_null=ns, sig_diff=ts - ns, sig_unique=us))
    return pd.DataFrame(rows)


def table(E, label):
    out = []
    for f, g in E.groupby('factor', sort=False):
        out.append(dict(set=label, factor=f, n=len(g), total=g.total.median(), null=g.null.median(),
                        p_vs_null=wil(g['diff']), p_total0=wil(g.total), unique=g.unique.median(), p_unique=wil(g.unique),
                        sig_total=g.sig_total.median(), sig_null=g.sig_null.median(), p_sig=wil(g.sig_diff),
                        total_iqr=(g.total.quantile(.25), g.total.quantile(.75)),
                        null_iqr=(g.null.quantile(.25), g.null.quantile(.75)),
                        unique_iqr=(g.unique.quantile(.25), g.unique.quantile(.75))))
    T = pd.DataFrame(out)
    T['p_vs_null_holm'] = holm(T.p_vs_null); T['p_total0_holm'] = holm(T.p_total0); T['p_unique_holm'] = holm(T.p_unique)
    return T


main = {f.split('_')[-2]: json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/fac_*_main.json'))}
win = {f.split('_')[-2]: json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/fac_*_win.json'))}
cov = pd.DataFrame([json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/win/cov_*.json'))])

# --- main set (all V1 mice): gain, speed, drift + gain-by-regression sensitivity
Em = effects([(s, r['orig'], r['main']) for s, r in main.items()], ['gain', 'speed', 'drift'])
gr = []
for s, r in main.items():
    if 'gainreg' in r:
        t = r['gainreg']['total']['q'] - r['orig']['q']; n = np.mean([x['q'] for x in r['gainreg']['null']]) - r['orig']['q']
        ts = r['gainreg']['total']['sigpar'] / r['orig']['sigpar'] - 1; ns = np.mean([x['sigpar'] for x in r['gainreg']['null']]) / r['orig']['sigpar'] - 1
        gr.append(dict(session=s, factor='gainreg', total=t, null=n, diff=t - n, unique=np.nan, sig_total=ts, sig_null=ns, sig_diff=ts - ns, sig_unique=np.nan))
Egr = pd.DataFrame(gr)
El = effects([(s, r['orig'], r['lgd']) for s, r in main.items() if 'lgd' in r], ['gain', 'speed', 'drift', 'lgd'])
Ep = effects([(s, r['orig'], r['pupil']) for s, r in win.items() if 'pupil' in r], ['gain', 'speed', 'drift', 'pupil'])
Tm = table(pd.concat([Em, Egr]), 'main')
Tl = table(El, 'LGd subset') if len(El) else pd.DataFrame()
Tp = table(Ep, 'pupil subset') if len(Ep) else pd.DataFrame()
pd.concat([Em, Egr, El.assign(set='lgd'), Ep.assign(set='pupil')]).to_csv(f'{OUT}/per_mouse_effects.csv', index=False)

# --- absolute q levels
lev = pd.DataFrame([dict(session=s, orig=r['orig']['q'], shuffle=r['orig_shuffle']['q'], all_removed=r['main']['all']['q'],
                         all_removed_shuffle=r['main']['all_shuffle']['q'], N=r['N'], ref=r['ref_kind']) for s, r in main.items()])

# --- windows
W = pd.DataFrame([dict(session=s, early=r['early']['q'], late=r['late']['q'], early_sh=r['early_shuffle']['q'],
                       late_sh=r['late_shuffle']['q'], early_I=r['early']['I_end'], late_I=r['late']['I_end'],
                       N=r.get('late_N')) for s, r in win.items() if 'early' in r])

# --- factor correlations (median Spearman across mice)
keys = ['gain', 'speed', 't0', 'pupil']
C = np.full((4, 4), np.nan); np.fill_diagonal(C, 1.0); Cq = {}
pairs = {('gain', 'speed'): [r['corr']['gain_speed'] for r in main.values()],
         ('gain', 't0'): [r['corr']['gain_t0'] for r in main.values()],
         ('speed', 't0'): [r['corr']['speed_t0'] for r in main.values()],
         ('gain', 'pupil'): [r['corr']['gain_pupil'] for r in win.values() if 'corr' in r],
         ('speed', 'pupil'): [r['corr']['speed_pupil'] for r in win.values() if 'corr' in r],
         ('pupil', 't0'): [r['corr']['pupil_t0'] for r in win.values() if 'corr' in r]}
for (a, b), v in pairs.items():
    if v:
        i, j = keys.index(a), keys.index(b); C[i, j] = C[j, i] = np.median(v)
        Cq[f'{a}–{b}'] = (np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v))

# ================= figures
plt.rcParams.update({'font.size': 11})
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[4, 4]))
def bars(ax, T, title):
    x = np.arange(len(T))
    for i, r in enumerate(T.itertuples()):
        ax.add_patch(plt.Rectangle((i - .42, r.null_iqr[0] * 1e3), .84, (r.null_iqr[1] - r.null_iqr[0]) * 1e3, color='0.85', zorder=0))
        ax.plot([i - .42, i + .42], [r.null * 1e3] * 2, color='0.55', lw=1.5, zorder=1)
        ax.bar(i - .17, r.total * 1e3, .32, color='#0d6b66', label='total' if i == 0 else None)
        ax.errorbar(i - .17, r.total * 1e3, yerr=[[r.total * 1e3 - r.total_iqr[0] * 1e3], [r.total_iqr[1] * 1e3 - r.total * 1e3]], color='k', lw=1, capsize=3)
        if np.isfinite(r.unique):
            ax.bar(i + .17, r.unique * 1e3, .32, color='#bf6410', label='unique' if i == 0 else None)
            ax.errorbar(i + .17, r.unique * 1e3, yerr=[[r.unique * 1e3 - r.unique_iqr[0] * 1e3], [r.unique_iqr[1] * 1e3 - r.unique * 1e3]], color='k', lw=1, capsize=3)
    ax.axhline(0, color='k', lw=.8)
    ax.set_xticks(x); ax.set_xticklabels([f"{LAB[f]}\n(n={n})" for f, n in zip(T.factor, T.n)])
    ax.set_ylabel('Δq = q(removed) − q(original)  [×1e-3]'); ax.set_title(title)
bars(axs[0], Tm, 'All V1 mice: total vs unique Δq (grey = null median, band = null IQR)')
axs[0].legend(loc='best')
sub = pd.concat([Tl.assign(lbl='LGd subset'), Tp.assign(lbl='pupil subset')]) if len(Tp) else Tl.assign(lbl='LGd subset')
sub = sub[sub.factor.isin(['lgd', 'pupil'])].reset_index(drop=True)
if len(sub):
    bars(axs[1], sub, 'Subsets (separate from main ranking)')
fig.tight_layout(); fig.savefig(f'{OUT}/fig_factor_dq.png', dpi=140); plt.close(fig)

if len(W):
    fig, ax = plt.subplots(figsize=(6.2, 4.8))
    for r in W.itertuples():
        ax.plot([0, 1], [r.early * 1e3, r.late * 1e3], color='#0d6b66', alpha=.35)
    ax.plot([0, 1], [W.early.median() * 1e3, W.late.median() * 1e3], color='#0d6b66', lw=3, marker='o', label='real (median)')
    ax.plot([0, 1], [W.early_sh.median() * 1e3, W.late_sh.median() * 1e3], color='0.5', lw=2.5, ls='--', marker='o', label='shuffle (median)')
    ax.axhline(0, color='k', lw=.8); ax.set_xticks([0, 1]); ax.set_xticklabels(['early 0.05–0.25 s\n(exploratory)', 'late 0.25–2.0 s'])
    ax.set_ylabel('q = 1/n½  [×1e-3]'); ax.set_title(f'V1 saturation by count window (n={len(W)} mice)'); ax.legend()
    fig.tight_layout(); fig.savefig(f'{OUT}/fig_window_q.png', dpi=140); plt.close(fig)

fig, ax = plt.subplots(figsize=(5.4, 4.6))
im = ax.imshow(C, vmin=-1, vmax=1, cmap='RdBu_r')
ax.set_xticks(range(4)); ax.set_yticks(range(4)); ax.set_xticklabels(['ĝ', 'speed', 'trial time', 'pupil']); ax.set_yticklabels(['ĝ', 'speed', 'trial time', 'pupil'])
for i in range(4):
    for j in range(4):
        if np.isfinite(C[i, j]):
            ax.text(j, i, f'{C[i, j]:+.2f}', ha='center', va='center', color='w' if abs(C[i, j]) > .6 else 'k')
ax.set_title('Factor correlations (median Spearman ρ across mice)'); fig.colorbar(im, ax=ax, shrink=.8)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_factor_corr.png', dpi=140); plt.close(fig)

# ================= REPORT.md
e3 = lambda v: '—' if not np.isfinite(v) else f'{v * 1e3:+.2f}'
pv = lambda v: '—' if not np.isfinite(v) else (f'{v:.3f}' if v >= .001 else '<0.001')
pc = lambda v: '—' if not np.isfinite(v) else f'{v * 100:+.0f}%'
def md_table(T):
    L = ['| factor | n mice | total Δq | p (total ≠ 0, Holm) | null Δq | p (total vs null, Holm) | unique Δq | p (unique ≠ 0, Holm) | Δσ²∥ total | Δσ²∥ null | p (σ²∥ vs null) |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in T.itertuples():
        L.append(f'| {LAB[r.factor]} | {r.n} | {e3(r.total)} | {pv(r.p_total0_holm)} | {e3(r.null)} | {pv(r.p_vs_null_holm)} | {e3(r.unique)} | {pv(r.p_unique_holm)} | {pc(r.sig_total)} | {pc(r.sig_null)} | {pv(r.p_sig)} |')
    return '\n'.join(L)

T_rank = Tm[Tm.factor != 'gainreg'].sort_values('unique')
ncov = len(cov)
v1s = set(main)
cov['V1'] = cov.session.astype(str).isin(v1s)
L = ['# Agent C · Multi-factor decomposition: which factor explains V1 information saturation', '',
     'The saturation metric is the same as in `src/saturation/saturation.py`: Σ pooled over the 40 conditions, Kanitscheider bias correction, 400 neuron-addition orders, q = intercept/slope (1/I vs 1/N, n ≥ 10). All versions of the same mouse share the same set of addition orders, so Δq is a paired comparison. Δq < 0 means saturation becomes weaker after the factor is removed.', '',
     'Units: Δq is in ×1e-3; tables give medians across mice; p values are from two-sided Wilcoxon signed-rank tests across mice, Holm-corrected across the factors within each table.', '',
     '## 1. Pupil and eye-tracking coverage', '',
     f'BO1.1 has {ncov} sessions in total: {int(cov.has_eye_tracking.sum())} with eye tracking, {int(cov.has_pupil.sum())} with pupil, {int(cov.has_gaze.sum())} with gaze. Of the {int(cov.V1.sum())} sessions with V1 ≥ 30, {int((cov.V1 & cov.has_pupil).sum())} have pupil. Counts recomputed over the full window match the dg npz: {int(cov.full_window_matches.sum())}/{ncov}.', '',
     '| session | V1 | eye tracking | pupil | gaze | pupil missing fraction |', '|---|---|---|---|---|---|']
for r in cov.sort_values('session').itertuples():
    L.append(f"| {r.session} | {'✓' if r.V1 else ''} | {'✓' if r.has_eye_tracking else '—'} | {'✓' if r.has_pupil else '—'} | {'✓' if r.has_gaze else '—'} | {'' if not r.has_pupil or not np.isfinite(getattr(r, 'pupil_nan_frac', np.nan)) else f'{r.pupil_nan_frac:.0%}'} |")
L += ['', '## 2. Level of the saturation metric itself', '',
      f'V1, {len(lev)} mice (median, ×1e-3): original q {e3(lev.orig.median())}; q after removing all three of gain, speed and drift {e3(lev.all_removed.median())}; q of the shuffled original data {e3(lev.shuffle.median())}; q after removing all three and then shuffling {e3(lev.all_removed_shuffle.median())}. Gain reference: non-visual areas in {int((lev.ref == "nonvisual").sum())} mice, fallback to visual areas outside V1 in {int((lev.ref == "outside").sum())} mice.', '',
      'Note: changing only the random seed of the addition orders moves q of the same data by about ±1e-3 (in a trial run, q of 715093703 ranged over 0.0018–0.0039). So only the paired Δq is interpreted here, not the absolute q.', '',
      '## 3. Main ranking: all V1 mice (gain, speed, drift)', '',
      md_table(Tm), '',
      '- **total**: only this factor removed. **unique**: the additional change from removing it after the other factors have been removed. **null**: mean over 5 circular shifts of the factor along the trial time axis.',
      '- **The slow-drift null is also conservative**: after a circular shift of t0, the spline is still a smooth function of time and can still remove part of the real drift, so the drift null is close to its total. Read the drift effect as "total − null"; it is small.',
      '- **The gain ÷ ĝ null is biased**: dividing by a misaligned ĝ injects multiplicative noise, which by itself raises q. So gain is tested by "Δq vs 0", with the regression version **gain (regress)** as the control (the regression null injects no noise).', '',
      '![Δq](fig_factor_dq.png)', '',
      '## 4. Subsets (not in the main ranking)', '',
      f'### LGd input ({int(Tl.n.max()) if len(Tl) else 0} mice, both V1 and LGd with ≥ 30 valid units)', '', md_table(Tl) if len(Tl) else 'None', '']
if len(Tp):
    L += [f'### Pupil ({int(Tp.n.max())} mice)', '', md_table(Tp), '']
else:
    L += ['### Pupil', '', 'Too few V1 mice have pupil data with < 20% missing (fewer than 10), so the pupil factor was not analysed.', '']
L += ['## 5. Time windows (the early window is exploratory)', '']
if len(W):
    L += [f'{len(W)} mice. Median q (×1e-3): early 0.05–0.25 s {e3(W.early.median())} (shuffle {e3(W.early_sh.median())}); late 0.25–2.0 s {e3(W.late.median())} (shuffle {e3(W.late_sh.median())}). Early vs late paired Wilcoxon p = {pv(wil(W.early - W.late))}; mice with q > 0: early {int((W.early > 0).sum())}/{len(W)}, late {int((W.late > 0).sum())}/{len(W)}.',
          'The early window is only 200 ms, so counts are low; D2 calibrated the 2 s window with 15 repeats and did not calibrate counts this low, so the early-window result is exploratory only.', '', '![windows](fig_window_q.png)', '']
else:
    L += ['Window data not complete.', '']
L += ['## 6. Correlations between factors (collinearity)', '', '| factor pair | median ρ | IQR | n mice |', '|---|---|---|---|']
for k, (med, a, b, n) in Cq.items():
    L.append(f'| {k} | {med:+.2f} | [{a:+.2f}, {b:+.2f}] | {n} |')
L += ['', '![corr](fig_factor_corr.png)', '',
      '## 7. Ranking and conclusions', '', 'Sorted by unique Δq (main set; more negative = larger unique contribution):', '']
for i, r in enumerate(T_rank.itertuples(), 1):
    L.append(f'{i}. {LAB[r.factor]}: unique {e3(r.unique)} (Holm p {pv(r.p_unique_holm)}), total {e3(r.total)}, null {e3(r.null)}')
g_ = Tm.set_index('factor')
L += ['', '### Interpretation (speculative, to be discussed)', '',
      f"- **Only “dividing by ĝ” weakens saturation** (total {e3(g_.loc['gain','total'])}, unique {e3(g_.loc['gain','unique'])}). Every other removal (speed, drift, pupil, LGd, and removing ĝ by regression) **raises** q.",
      f"- The same ĝ, removed in two ways, moves q in opposite directions: division {e3(g_.loc['gain','total'])}, regression {e3(g_.loc['gainreg','total'])}. One explanation: the noise produced by a multiplicative gain in condition c is (g−1)μ_c, and its along-signal term ¼ΔΔᵀ varies with the condition. A regression with fixed coefficients can only remove the part along the mean-response direction (which is orthogonal to the signal and was originally “helping”) and leaves the part along Δ, so q rises instead; division removes both parts together, so q falls. This agrees with Nellie's H2 identity ½(μ_Aμ_Aᵀ+μ_Bμ_Bᵀ) = mmᵀ + ¼ΔΔᵀ.",
      '- Removing the “additive” shared fluctuations (speed, pupil, LGd) raises q, which shows that in V1 they lie mainly along directions orthogonal to the signal and “help”; they are not the source of saturation.',
      '- V1 is still saturated after the three main factors are removed (Section 2), so there are other sources; this is left to SQ3 (noise along the signal direction).']
L += ['', '## 8. Limitations', '',
      '- ĝ and speed are highly correlated (see Section 6), so their total effects overlap heavily; read mainly the unique effects.',
      '- The division version of gain changes the signal scale; q is scale-invariant but σ²∥ is not, so interpret the gain Δσ²∥ with caution.',
      '- Regression removal only removes linear (and squared-term) relations; cross-validation prevents overfitting but also makes the removal incomplete, so the results are conservative.',
      '- The absolute value of q depends strongly on the addition order (about ±1e-3), so only the paired Δq is interpreted.',
      '- LGd has only 13 mice; the early window has not been calibrated.']
open(f'{OUT}/REPORT.md', 'w').write('\n'.join(L) + '\n')
print(Tm[['factor', 'n', 'total', 'p_total0_holm', 'null', 'p_vs_null_holm', 'unique', 'p_unique_holm', 'sig_total']].to_string())
if len(Tl): print(Tl[['factor', 'n', 'total', 'null', 'p_vs_null_holm', 'unique', 'p_unique_holm']].to_string())
if len(Tp): print(Tp[['factor', 'n', 'total', 'null', 'p_vs_null_holm', 'unique', 'p_unique_holm']].to_string())
print(W.median(numeric_only=True).to_string() if len(W) else 'no windows'); print(Cq)
