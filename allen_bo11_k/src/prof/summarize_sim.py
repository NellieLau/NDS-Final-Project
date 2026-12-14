"""Summarise the professor's simulation (results/prof/sim/sim_<sid>.json) + compare with real Plan C data.
Per mouse: mean over reps; across mice: median, bootstrap 95% CI of the median (mice resampled), Wilcoxon vs 0.
Writes results/prof/sim_summary.txt, results/prof/sim_per_mouse.csv, results/prof/fig_sim_curves.png."""
import json, glob
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

K = 1e3
SESS = open('results/exp_factors/v1_sessions.txt').read().split()
S = {s: json.load(open(f'results/prof/sim/sim_{s}.json')) for s in SESS if glob.glob(f'results/prof/sim/sim_{s}.json')}
REAL = {s: json.load(open(f'results/prof/repro/repro_{s}.json')) for s in S if glob.glob(f'results/prof/repro/repro_{s}.json')}
MAIN = ['truth', 'uncorr', 'div_true', 'reg_true', 'div_noisy', 'reg_noisy']
DIAG = ['nogain_div_noisy', 'nogain_reg_noisy', 'div_cross', 'reg_cross']
rng = np.random.default_rng(0)
out = []


def ci(x, B=4000):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    b = [np.median(rng.choice(x, len(x))) for _ in range(B)]
    return np.median(x), *np.percentile(b, [2.5, 97.5])


def line(lbl, x, test=True):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    md, lo, hi = ci(x)
    p = wilcoxon(x).pvalue if test and len(x) > 5 and np.any(x != 0) else np.nan
    out.append(f'{lbl:44s} median {md:+8.3f}  95% CI [{lo:+.3f}, {hi:+.3f}]  >0 {int((x > 0).sum()):2d}/{len(x)}  Wilcoxon p {p:.2g}')


rows = []
for s, d in S.items():
    r = dict(session=s, N=d['N'], trials=d['trials'], corr_g=d['corr_g'], rho_x=d['rho_x'], cv_k=d['cv_k'])
    for nm in MAIN + DIAG:
        r[f'q_{nm}'] = np.mean(d['q'][nm]) * K
        r[f'qsd_{nm}'] = np.std(d['q'][nm]) * K
        for e in ('bias', 'rms', 'end'):
            r[f'{e}_{nm}'] = np.mean([x[e] for x in d['err'][nm]])
    if s in REAL:
        for v in ('orig', 'div', 'reg'):
            r[f'real_q_{v}'] = REAL[s][f'{v}_mine'] * K
    rows.append(r)
df = pd.DataFrame(rows)
df.to_csv('results/prof/sim_per_mouse.csv', index=False)
n = len(df)
out.append(f'Simulation: {n} mice x {S[SESS[0]]["reps"]} reps (per-mouse mean over reps). q in 1e-3.')
out.append(f'reliability inputs: corr_g (K, split-half non-visual) median {df.corr_g.median():.3f}; '
           f'cross-area rho_x (non-visual vs V1-internal gain, disattenuated for V1) median {df.rho_x.median():.3f} '
           f'[IQR {df.rho_x.quantile(.25):.2f}-{df.rho_x.quantile(.75):.2f}]')
out.append('\n-- q per condition')
for nm in MAIN + DIAG:
    line(f'q[{nm}]', df[f'q_{nm}'])
out.append('\n-- saturation (q) estimation error vs the no-gain truth (same eta): q[cond] - q[truth]')
for nm in MAIN[1:] + DIAG:
    line(f'dq[{nm}]', df[f'q_{nm}'] - df.q_truth)
out.append('\n-- full-curve recovery error vs truth, n >= 10 (relative; per rep, then mean over reps)')
for nm in MAIN[1:] + DIAG:
    line(f'bias  I[{nm}]/I[truth]-1 (mean over n)', df[f'bias_{nm}'])
for nm in MAIN[1:] + DIAG:
    line(f'RMS   rel. error [{nm}]', df[f'rms_{nm}'], test=False)
for nm in MAIN[1:] + DIAG:
    line(f'I(N)  rel. error at n = N [{nm}]', df[f'end_{nm}'])
out.append('\n-- attribution (paired within mouse)')
line('method, divide: q[div_true] - q[truth]', df.q_div_true - df.q_truth)
line('method, regress: q[reg_true] - q[truth]', df.q_reg_true - df.q_truth)
line('estimation error, divide: q[div_noisy] - q[div_true]', df.q_div_noisy - df.q_div_true)
line('estimation error, regress: q[reg_noisy] - q[reg_true]', df.q_reg_noisy - df.q_reg_true)
line('estimation error (cross rho), divide: q[div_cross]-q[div_true]', df.q_div_cross - df.q_div_true)
line('estimation error (cross rho), regress: q[reg_cross]-q[reg_true]', df.q_reg_cross - df.q_reg_true)
out.append('\n-- opposite trends: change relative to the uncorrected gain population (as measured on real data)')
for nm in ['div_true', 'reg_true', 'div_noisy', 'reg_noisy', 'div_cross', 'reg_cross']:
    line(f'sim dq = q[{nm}] - q[uncorr]', df[f'q_{nm}'] - df.q_uncorr)
if 'real_q_orig' in df:
    line('REAL dq = q[div] - q[orig]', df.real_q_div - df.real_q_orig)
    line('REAL dq = q[reg] - q[orig]', df.real_q_reg - df.real_q_orig)
    for v, nm in (('div', 'div_noisy'), ('reg', 'reg_noisy')):
        rr = spearmanr(df[f'real_q_{v}'] - df.real_q_orig, df[f'q_{nm}'] - df.q_uncorr).correlation
        out.append(f'  across mice, Spearman(real dq_{v}, sim dq_{nm}) = {rr:+.2f}')
    out.append(f'  opposite-sign pattern (div < 0 and reg > 0): real {int(((df.real_q_div < df.real_q_orig) & (df.real_q_reg > df.real_q_orig)).sum())}/{n}, '
               f'sim noisy {int(((df.q_div_noisy < df.q_uncorr) & (df.q_reg_noisy > df.q_uncorr)).sum())}/{n}, '
               f'sim true {int(((df.q_div_true < df.q_uncorr) & (df.q_reg_true > df.q_uncorr)).sum())}/{n}')
    out.append(f'  sim gain strength check: q[uncorr]-q[truth] median {np.median(df.q_uncorr - df.q_truth):+.2f}; '
               f'real q[orig] median {df.real_q_orig.median():.2f} vs sim q[uncorr] {df.q_uncorr.median():.2f}')

# real-data full curves: ratios to the original curve
if REAL:
    out.append('\n-- REAL data full curves (Plan C, all trials): median over mice of I[version](n)/I[orig](n)')
    for v in ('div', 'reg'):
        vals = {}
        for nn in (10, 20, 35):
            vals[nn] = np.median([REAL[s]['curves'][v][nn - 1] / REAL[s]['curves']['orig'][nn - 1] for s in REAL])
        vals['N'] = np.median([REAL[s]['curves'][v][-1] / REAL[s]['curves']['orig'][-1] for s in REAL])
        frac_up = np.mean([REAL[s]['curves'][v][-1] > REAL[s]['curves']['orig'][-1] for s in REAL])
        out.append(f'  {v}: n=10 {vals[10]:.3f}  n=20 {vals[20]:.3f}  n=35 {vals[35]:.3f}  n=N {vals["N"]:.3f}  (I(N) higher in {frac_up:.0%} of mice)')
    out.append('-- SIM full curves: median over mice of I[cond](n)/I[truth](n)')
    for nm in MAIN[1:]:
        vals = [np.median([S[s]['curves'][nm][nn - 1] / S[s]['curves']['truth'][nn - 1] for s in S]) for nn in (10, 20, 35)]
        vN = np.median([S[s]['curves'][nm][-1] / S[s]['curves']['truth'][-1] for s in S])
        out.append(f'  {nm:10s}: n=10 {vals[0]:.3f}  n=20 {vals[1]:.3f}  n=35 {vals[2]:.3f}  n=N {vN:.3f}')

txt = '\n'.join(out)
open('results/prof/sim_summary.txt', 'w').write(txt)
print(txt)

# ---------------------------------------------------------------- figure
col = {'truth': 'k', 'uncorr': '#888888', 'div_true': '#1f5fbf', 'div_noisy': '#7aa7e6', 'reg_true': '#c2410c',
       'reg_noisy': '#f0a27a'}
lab = {'truth': 'no gain (truth)', 'uncorr': 'gain, uncorrected', 'div_true': 'divide, true gain',
       'div_noisy': 'divide, noisy gain', 'reg_true': 'regress, true gain', 'reg_noisy': 'regress, noisy gain'}
fig, axs = plt.subplots(2, 3, figsize=(15, 8.4))
ax = [axs[0, 0], axs[0, 1], axs[0, 2], axs[1, 1], axs[1, 0]]
s_ex = df.iloc[(df.N - df.N.median()).abs().argsort().iloc[0]].session
for nm in MAIN:
    c = np.array(S[s_ex]['curves'][nm]); nn = np.arange(1, len(c) + 1)
    ax[0].plot(nn, c, color=col[nm], lw=2.2 if nm == 'truth' else 1.6, ls='-' if 'noisy' not in nm else '--', label=lab[nm])
ax[0].set(xlabel='neurons n', ylabel='I(n)  (rad$^{-2}$)', title=f'A  example mouse ({s_ex}, N={S[s_ex]["N"]})')
ax[0].legend(fontsize=7.5, frameon=False)
NC = 35
for nm in MAIN[1:]:
    rat = np.array([np.array(S[s]['curves'][nm][:NC]) / np.array(S[s]['curves']['truth'][:NC]) for s in S])
    nn = np.arange(1, NC + 1)
    med = np.median(rat, 0)
    ax[1].plot(nn[9:], med[9:], color=col[nm], ls='-' if 'noisy' not in nm else '--', lw=1.8, label=lab[nm])
ax[1].axhline(1, color='k', lw=1)
ax[1].set(xlabel='neurons n (all 30 mice, n <= 35)', ylabel='I(n) / I_truth(n), median over mice', title='B  curve recovery')
order = MAIN
pos = np.arange(len(order))
for i, nm in enumerate(order):
    v = df[f'q_{nm}']
    ax[2].scatter(np.full(len(v), i) + rng.uniform(-.15, .15, len(v)), v, s=9, color=col[nm], alpha=.6)
    ax[2].plot([i - .25, i + .25], [v.median()] * 2, color='k', lw=2)
ax[2].axhline(df.q_truth.median(), color='k', ls=':', lw=1)
ax[2].set_xticks(pos); ax[2].set_xticklabels(['truth', 'uncorr', 'div\ntrue', 'reg\ntrue', 'div\nnoisy', 'reg\nnoisy'], fontsize=8)
ax[2].set(ylabel='q = 1/n$_{1/2}$  (×10$^{-3}$)', title='C  saturation per condition (sim)')
if 'real_q_orig' in df:
    ax[3].scatter(df.q_div_noisy - df.q_uncorr, df.real_q_div - df.real_q_orig, color=col['div_true'], s=16, label='divide')
    ax[3].scatter(df.q_reg_noisy - df.q_uncorr, df.real_q_reg - df.real_q_orig, color=col['reg_true'], s=16, label='regress')
    lim = np.nanpercentile(np.abs(np.r_[df.q_div_noisy - df.q_uncorr, df.real_q_div - df.real_q_orig,
                                         df.q_reg_noisy - df.q_uncorr, df.real_q_reg - df.real_q_orig]), 98) * 1.1
    ax[3].plot([-lim, lim], [-lim, lim], color='k', lw=.8); ax[3].axhline(0, color='k', lw=.5); ax[3].axvline(0, color='k', lw=.5)
    ax[3].set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel='simulated Δq (noisy gain) ×10$^{-3}$',
              ylabel='real Δq ×10$^{-3}$', title='D  real vs simulated change in q')
    ax[3].legend(fontsize=8, frameon=False)
if REAL:
    for v, cc, lb in (('div', col['div_true'], 'divide by $\\hat g$'), ('reg', col['reg_true'], 'regress out $\\hat g$')):
        rat = np.array([np.array(REAL[s]['curves'][v][:NC]) / np.array(REAL[s]['curves']['orig'][:NC]) for s in REAL])
        nn = np.arange(1, NC + 1)
        ax[4].plot(nn[9:], np.median(rat, 0)[9:], color=cc, lw=2, label=lb)
        ax[4].fill_between(nn[9:], *np.percentile(rat, [25, 75], 0)[:, 9:], color=cc, alpha=.15)
    ax[4].axhline(1, color='k', lw=1)
    ax[4].set(xlabel='neurons n (all 30 mice, n <= 35)', ylabel='I_corrected(n) / I_orig(n)  (median, IQR)',
              title='D  REAL data: corrected vs original curve')
    ax[4].legend(fontsize=8, frameon=False)
axs[1, 2].axis('off')
for a in ax:
    a.spines[['top', 'right']].set_visible(False)
ax[3].set_title('E  real vs simulated change in q')
fig.tight_layout()
fig.savefig('results/prof/fig_sim_curves.png', dpi=160)
