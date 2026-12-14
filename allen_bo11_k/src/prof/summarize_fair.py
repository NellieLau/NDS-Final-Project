"""Fair 2x2 (division/subtraction x 2/10-fold cross-fitting): matched simulations + 30 real V1 mice + label audit.
Writes results/prof/fair_summary.txt, results/prof/fair_per_mouse.csv, results/prof/fig_fair.png"""
import json
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
K = 1e3
SESS = open('results/exp_factors/v1_sessions.txt').read().split()
CELLS = ['div2', 'div10', 'sub2', 'sub10']
SCEN = ['G_noisy', 'P_noisy', 'M_noisy', 'G_cross', 'G_true', 'P_true']
S = {s: json.load(open(f'results/prof/mk/sim_fair_{s}.json')) for s in SESS}
assert all(S[s]['reps'] == 20 for s in SESS)
R = {s: json.load(open(f'results/prof/mk/fair_real_{s}.json')) for s in SESS}
rng = np.random.default_rng(8)
wp = lambda x: wilcoxon(x).pvalue if np.any(np.asarray(x) != 0) else 1.0
bm = lambda x: np.percentile([np.median(rng.choice(np.asarray(x), len(x))) for _ in range(4000)], [2.5, 97.5])


def ref_of(nm):
    return 'P_truth' if ('_P_' in nm or 'nogainP' in nm) else 'truth'


def sm(nm):
    rows = []
    for s in SESS:
        d = S[s]; e = pd.DataFrame(d['err'][nm]); qe = np.array(d['q'][nm]) - np.array(d['q'][ref_of(nm)])
        rows.append(dict(end=e.end.median(), rms=e.rms.median(), qerr=np.median(qe) * K, aq=np.median(np.abs(qe)) * K))
    return pd.DataFrame(rows, index=SESS)


L = ['FAIR 2x2: division vs subtraction x 2-fold vs 10-fold cross-fitting; one implementation (subcorr.correct_v2, no shrinkage);',
     'identical simulation realizations, partitions (Plan C 2-fold fold; one 10-fold partition), gain estimates and metrics.',
     'div2 reproduces the existing neuron-specific division exactly (sim and real); sub10 reproduces the earlier 10-fold subtraction.',
     '\nSIMULATION (30 matched mice x 20 reps): median across mice of I(N) error at n = N | curve rms | q error (e-3)']
L.append('  scenario       ' + ''.join(f'{c:>26s}' for c in CELLS))
T = {(sc, c): sm(f'{c}_{sc}') for sc in SCEN + ['nogainG_noisy', 'nogainP_noisy'] for c in CELLS}
for sc in SCEN + ['nogainG_noisy', 'nogainP_noisy']:
    L.append(f'  {sc:14s} ' + ''.join(f'{100 * T[sc, c].end.median():+7.1f}% {100 * T[sc, c].rms.median():5.1f}% {T[sc, c].qerr.median():+6.2f}   ' for c in CELLS))
L.append('\n  DECOMPOSITION of the improvement div2 -> sub10 (absolute errors; negative = improvement; paired across mice)')
for met_, lab in (('end', '|I(N) error|'), ('rms', 'curve rms'), ('aq', '|q error|')):
    L.append(f'  metric: {lab}')
    for sc in SCEN:
        a = {c: np.abs(T[sc, c][met_]) for c in CELLS}
        eff = dict(method_at2=a['sub2'] - a['div2'], method_at10=a['sub10'] - a['div10'],
                   folds_div=a['div10'] - a['div2'], folds_sub=a['sub10'] - a['sub2'], total=a['sub10'] - a['div2'])
        meth = 0.5 * (eff['method_at2'] + eff['method_at10']); fold = 0.5 * (eff['folds_div'] + eff['folds_sub'])
        sc_ = 100 if met_ != 'aq' else 1
        u = '%' if met_ != 'aq' else 'e-3'
        L.append(f'    {sc:8s} total {sc_ * eff["total"].median():+6.2f}{u} | method (sub-div) at 2-fold {sc_ * eff["method_at2"].median():+6.2f} '
                 f'({(eff["method_at2"] < 0).sum()}/30, p {wp(eff["method_at2"]):.1g}), at 10-fold {sc_ * eff["method_at10"].median():+6.2f} '
                 f'({(eff["method_at10"] < 0).sum()}/30, p {wp(eff["method_at10"]):.1g}) | folds (10-2) div {sc_ * eff["folds_div"].median():+6.2f} '
                 f'({(eff["folds_div"] < 0).sum()}/30, p {wp(eff["folds_div"]):.1g}), sub {sc_ * eff["folds_sub"].median():+6.2f} '
                 f'({(eff["folds_sub"] < 0).sum()}/30, p {wp(eff["folds_sub"]):.1g}) | Shapley share method '
                 f'{100 * np.median(meth) / np.median(eff["total"]) if np.median(eff["total"]) != 0 else np.nan:.0f}%')
# implementation confound of the earlier 2-fold subtraction (within condition x half centring of g_hat)
old = []
for s in SESS:
    d = json.load(open(f'results/prof/mk/sim_sub_{s}.json'))
    old.append(dict(G=np.median([e['end'] for e in d['err']['subf_noisy']]), P=np.median([e['end'] for e in d['err']['P_subf_noisy']])))
old = pd.DataFrame(old, index=SESS)
L.append(f'\n  earlier 2-fold subtraction (g_hat centred within condition x test half): I(N) error G {100 * old.G.median():+.1f}%, '
         f'P {100 * old.P.median():+.1f}%  vs matched sub2 (centred within condition): G {100 * T["G_noisy", "sub2"].end.median():+.1f}%, '
         f'P {100 * T["P_noisy", "sub2"].end.median():+.1f}%  -> the earlier 2-fold deficit was the centring, not training size')

# ---------------------------------------------------------------- real
df = pd.DataFrame([{**{f'q_{c}': R[s]['q'][c][0] * K for c in CELLS}, **{f'qm_{c}': np.median(R[s]['q'][c]) * K for c in CELLS},
                    **{f'sdq_{c}': np.std(R[s]['q'][c]) * K for c in CELLS},
                    **{f'I_{c}': R[s]['I_end'][c][0] / R[s]['I_end_orig'] - 1 for c in CELLS},
                    **{f'I10_{c}': R[s]['curves'][c][9] / R[s]['curves']['orig'][9] - 1 for c in CELLS},
                    **{f'shq_{c}': np.median(R[s]['shuf'][c]['q']) * K - R[s]['q_orig'] * K for c in CELLS},
                    **{f'shI_{c}': np.median(R[s]['shuf'][c]['I_end']) / R[s]['I_end_orig'] - 1 for c in CELLS},
                    'q_orig': R[s]['q_orig'] * K, **{f'lf_q_{c}': R[s][f'labelfree_{c}']['q'] * K for c in ('sub2', 'sub10')},
                    **{f'lf_ratio_{c}': R[s][f'labelfree_{c}']['I_ratio_end'] for c in ('sub2', 'sub10')},
                    'lf_ratio10_sub10': R[s]['labelfree_sub10']['I_ratio_10'],
                    **{f'g_{k}': v for k, v in R[s]['ghat_audit'].items()}, 'N': R[s]['N']} for s in SESS], index=SESS)
df.to_csv('results/prof/fair_per_mouse.csv')
L.append(f'\nREAL V1 (30 mice; Plan C inputs/estimator; primary partition = Plan C fold / earlier 10-fold seed; q in e-3; original median {df.q_orig.median():.3f})')
L.append('  cell    median q   dq vs orig [95% CI]       lower   p        | median over 5 partitions  partition SD | I(n=10)  I(N)  vs orig | shuffled-g: dq, I(N)')
for c in CELLS:
    x = df[f'q_{c}'] - df.q_orig; lo, hi = bm(x); xm = df[f'qm_{c}'] - df.q_orig
    L.append(f'  {c:6s} {df[f"q_{c}"].median():8.3f}   {x.median():+.3f} [{lo:+.2f}, {hi:+.2f}]   {(x < 0).sum():2d}/30  {wp(x):.1g}   | '
             f'dq {xm.median():+.3f} ({(xm < 0).sum()}/30)          {df[f"sdq_{c}"].median():.3f}      | {100 * df[f"I10_{c}"].median():+5.1f}%  '
             f'{100 * df[f"I_{c}"].median():+5.1f}%   | {df[f"shq_{c}"].median():+.3f}, {100 * df[f"shI_{c}"].median():+.1f}%')
L.append('  paired effects on real data (no ground truth; q and I(N) differences, primary partitions):')
for a, b, lab in (('sub2', 'div2', 'method at 2-fold'), ('sub10', 'div10', 'method at 10-fold'), ('div10', 'div2', 'folds, division'),
                  ('sub10', 'sub2', 'folds, subtraction')):
    x = df[f'q_{a}'] - df[f'q_{b}']; lo, hi = bm(x)
    r = (1 + df[f'I_{a}']) / (1 + df[f'I_{b}'])
    L.append(f'    {lab:20s} dq {x.median():+.3f} [{lo:+.2f}, {hi:+.2f}] ({(x < 0).sum()}/30 lower, p {wp(x):.1g});  I(N) ratio {r.median():.3f} '
             f'(>1 in {(r > 1).sum()}/30)')
pred = {}
for sc in ('G_noisy', 'P_noisy', 'M_noisy'):
    pr = [(1 + T[sc, 'sub2'].end[s]) / (1 + T[sc, 'div2'].end[s]) for s in SESS]
    pred[sc] = np.median(pr)
L.append('    sim-predicted I(N) ratio sub2/div2: ' + ', '.join(f'{k} {v:.3f}' for k, v in pred.items()))

L.append('\nLABEL AUDIT')
L.append('  (a) where stimulus labels enter: Plan C information estimate (condition means f\', within-condition pooled covariance) - all methods;'
         ' g_hat normaliser (LOO condition means of reference units) - all corrections; centring of g_hat within condition - regression, subtraction;'
         ' mu_i(s) of the trial\'s own condition - subtraction only. Division needs no label beyond g_hat. No V1 test-trial response enters its own correction'
         ' (cross-fitting), and the subtracted term averages to zero within each condition, so f\' is preserved.')
L.append(f'  (b) g_hat with label-free normalisation (global means): corr with Plan C g_hat {df.g_corr_raw.median():.3f} (min {df.g_corr_raw.min():.3f}); '
         f'within-condition corr {df.g_corr_within.median():.3f} (min {df.g_corr_within.min():.3f}); stimulus share of label-free g_hat variance '
         f'{100 * df.g_eta2_stim_glf.median():.1f}% (max {100 * df.g_eta2_stim_glf.max():.1f}%)')
for c in ('sub2', 'sub10'):
    L.append(f'  (c) label-free pair decoding cost, {c}: I(N) label-free / stimulus-conditioned {df[f"lf_ratio_{c}"].median():.3f} '
             f'[IQR {df[f"lf_ratio_{c}"].quantile(.25):.3f}, {df[f"lf_ratio_{c}"].quantile(.75):.3f}]; q {df[f"lf_q_{c}"].median():.3f} '
             f'(stimulus-conditioned {df[f"q_{c}"].median():.3f}); label-free dq vs orig {(df[f"lf_q_{c}"] - df.q_orig).median():+.3f} '
             f'[{bm(df[f"lf_q_{c}"] - df.q_orig)[0]:+.2f}, {bm(df[f"lf_q_{c}"] - df.q_orig)[1]:+.2f}] '
             f'({((df[f"lf_q_{c}"] - df.q_orig) < 0).sum()}/30 lower, p {wp(df[f"lf_q_{c}"] - df.q_orig):.1g})')
L.append(f'      sub10 label-free vs div2 (label-free given g_hat): dq {(df.lf_q_sub10 - df.q_div2).median():+.3f} '
         f'({((df.lf_q_sub10 - df.q_div2) < 0).sum()}/30 lower, p {wp(df.lf_q_sub10 - df.q_div2):.1g}); I(N) ratio '
         f'{np.median(df.lf_ratio_sub10 * (1 + df.I_sub10) / (1 + df.I_div2)):.3f}')
txt = '\n'.join(L); open('results/prof/fair_summary.txt', 'w').write(txt); print(txt)

# ---------------------------------------------------------------- figure
col = dict(div2='#9db7e6', div10='#1f5fbf', sub2='#9fd39f', sub10='#2e7d32', orig='#8a8a8a')
lab = dict(div2='division, 2-fold', div10='division, 10-fold', sub2='subtraction, 2-fold', sub10='subtraction, 10-fold', orig='original')
fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
sc_lab = ['Gaussian', 'Poisson-\nlike', 'fully\nmult.', 'cross-\narea ĝ', 'Gaussian,\ntrue g', 'Poisson,\ntrue g']
for j, c in enumerate(CELLS):
    ax[0].bar(np.arange(6) + (j - 1.5) * 0.2, [abs(T[sc, c].end.median()) * 100 for sc in SCEN], 0.19, color=col[c], label=lab[c])
ax[0].set_xticks(range(6), sc_lab, fontsize=8)
ax[0].set(ylabel='|I(N) error| vs gain-free truth (%)', title='A  sim: matched 2×2 (noisy ĝ unless noted)')
ax[0].legend(frameon=False, fontsize=8)


def med_curve(key):
    A_ = np.full((30, 115), np.nan)
    for i, s in enumerate(SESS):
        c_ = np.array(R[s]['curves'][key] if key in R[s]['curves'] else R[s]['labelfree_sub10']['curve']); o = np.array(R[s]['curves']['orig'])
        A_[i, :len(c_)] = c_ / o
    ok = np.sum(np.isfinite(A_), 0) >= 15
    return np.arange(1, 116)[ok], np.nanmedian(A_, 0)[ok]


for c in CELLS:
    n, r = med_curve(c); ax[1].plot(n, 100 * (r - 1), color=col[c], lw=1.8, label=lab[c])
n, r = med_curve('labelfree'); ax[1].plot(n, 100 * (r - 1), '--', color=col['sub10'], lw=1.5, label='subtraction, 10-fold, label-free decoder')
ax[1].axhline(0, color='k', lw=.6)
ax[1].set(xlabel='neurons n', ylabel='I(n) change vs original (%)', title='B  real V1: information change (median, 30 mice)')
ax[1].legend(frameon=False, fontsize=7.5)
order = ['orig'] + CELLS
for j, c in enumerate(order):
    v = df.q_orig if c == 'orig' else df[f'q_{c}']
    ax[2].scatter(np.full(30, j) + rng.uniform(-.08, .08, 30), v, s=11, color=col[c], alpha=.85)
    ax[2].plot([j - .25, j + .25], [v.median()] * 2, color='k', lw=2)
for s in SESS:
    ax[2].plot(range(5), [df.loc[s, 'q_orig']] + [df.loc[s, f'q_{c}'] for c in CELLS], color='#cccccc', lw=.5, zorder=0)
ax[2].set_xticks(range(5), ['original', 'div 2f', 'div 10f', 'sub 2f', 'sub 10f'])
ax[2].set_ylim(-8, 12)
ax[2].set(ylabel='q = 1/n½ (×10⁻³)', title='C  real V1: q per mouse (1 mouse > 12 not shown)')
for a_ in ax:
    a_.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig('results/prof/fig_fair.png', dpi=150)
