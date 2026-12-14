"""Summarize sim_mk.py (validation) and mk_real.py (real V1). Mice are the unit throughout.
Writes results/prof/mk_summary.txt, results/prof/mk_per_mouse.csv, results/prof/fig_mk.png"""
import json
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

K = 1e3
SESS = open('results/exp_factors/v1_sessions.txt').read().split()
S = {s: json.load(open(f'results/prof/mk/sim_mk_{s}.json')) for s in SESS}
R = {s: json.load(open(f'results/prof/mk/real_{s}.json')) for s in SESS}
rng = np.random.default_rng(3)
L = []


def boot_med(x, n=5000):
    x = np.asarray(x); b = [np.median(rng.choice(x, len(x))) for _ in range(n)]
    return np.percentile(b, [2.5, 97.5])


def wp(x):
    x = np.asarray(x)
    return wilcoxon(x).pvalue if np.any(x != 0) else 1.0


def sim_metrics(nm):
    """per mouse: median over reps of q error (vs paired truth), curve bias, rms, end error; and median q"""
    ref = 'P_truth' if nm.startswith('P_') else 'truth'
    out = []
    for s in SESS:
        d = S[s]
        qe = np.array(d['q'][nm]) - np.array(d['q'][ref])
        e = pd.DataFrame(d['err'][nm])
        out.append(dict(q=np.median(d['q'][nm]) * K, qerr=np.median(qe) * K, aqerr=np.median(np.abs(qe)) * K,
                        bias=e.bias.median(), rms=e.rms.median(), end=e.end.median()))
    return pd.DataFrame(out, index=SESS)


GN = ['truth', 'uncorr', 'div_true', 'reg_true', 'mko_true', 'mkf_true', 'div_noisy', 'reg_noisy', 'mko_noisy', 'mkf_noisy',
      'mkf_noisy_floor01', 'mkf_noisy_skip', 'nogain_div_noisy', 'nogain_reg_noisy', 'nogain_mkf_noisy',
      'div_cross', 'reg_cross', 'mkf_cross']
PN = ['P_truth', 'P_uncorr', 'P_div_true', 'P_reg_true', 'P_mko_true', 'P_mkf_true', 'P_div_noisy', 'P_reg_noisy',
      'P_mkf_noisy', 'P_nogain_div_noisy', 'P_nogain_reg_noisy', 'P_nogain_mkf_noisy']
SM = {nm: sim_metrics(nm) for nm in GN + PN}
dgn = pd.DataFrame([dict(kr=np.mean(S[s]['diag']['k_fit_vs_true']), fD=np.mean(S[s]['diag']['f_D_lt05_noisy']),
                         fG=S[s]['diag']['frac_G_lt05']) for s in SESS])
L.append(f'SIMULATION (professor framework, {len(SESS)} matched mice x {S[SESS[0]]["reps"]} reps; I(N) errors relative to the '
         f'paired no-gain truth over n >= 10; medians across mice)')
L.append(f'  fitted vs oracle k_i: corr {dgn.kr.median():.2f}; entries with D < 0.5 (floored): fitted {100 * dgn.fD.median():.1f}%, '
         f'generative G < 0.5 {100 * dgn.fG.median():.1f}%')
for title, names in (('Gaussian private noise (E1)', GN), ('Poisson-like, gain-dependent private noise', PN)):
    L.append(f'\n  {title}')
    L.append('    condition                 q(e-3)  q-truth  |q-truth|  curve bias  curve rms  I(N) error')
    for nm in names:
        m = SM[nm]
        L.append(f'    {nm:24s} {m.q.median():7.2f} {m.qerr.median():+8.2f} {m.aqerr.median():9.2f}   {100 * m.bias.median():+7.1f}%  '
                 f'{100 * m.rms.median():7.1f}%   {100 * m.end.median():+7.1f}%')


def cmp(a, b, metric, lbl):
    x = np.abs(SM[a][metric]) - np.abs(SM[b][metric])
    L.append(f'    {lbl:44s} median diff {np.median(x):+.3f}  {(x < 0).sum():2d}/30 mice better  Wilcoxon p {wp(x):.2g}')


L.append('\n  PAIRED across mice: is mkf (fitted k_i) more accurate? negative = mkf closer to truth')
for g in ('true', 'noisy'):
    for other in ('div', 'reg'):
        for met, nmm in (('rms', 'curve rms'), ('end', '|I(N) error|'), ('aqerr', '|q error|')):
            cmp(f'mkf_{g}', f'{other}_{g}', met, f'Gauss {g}: mkf vs {other}, {nmm}')
for other in ('div', 'reg'):
    for met, nmm in (('rms', 'curve rms'), ('end', '|I(N) error|'), ('aqerr', '|q error|')):
        cmp('P_mkf_noisy', f'P_{other}_noisy', met, f'Poisson noisy: mkf vs {other}, {nmm}')
cmp('mkf_noisy', 'uncorr', 'rms', 'Gauss noisy: mkf vs uncorrected, curve rms')
cmp('mkf_noisy', 'uncorr', 'aqerr', 'Gauss noisy: mkf vs uncorrected, |q error|')
cmp('P_mkf_noisy', 'P_uncorr', 'aqerr', 'Poisson noisy: mkf vs uncorrected, |q error|')
cmp('mkf_cross', 'uncorr', 'aqerr', 'cross-area rho_x: mkf vs uncorrected, |q error|')
x = SM['nogain_mkf_noisy'].qerr
L.append(f'  no-gain control (mkf on gain-free data): q change {x.median():+.2f}e-3 [CI {boot_med(x)[0]:+.2f}, {boot_med(x)[1]:+.2f}], '
         f'Wilcoxon p {wp(x):.2g}; Poisson {SM["P_nogain_mkf_noisy"].qerr.median():+.2f}e-3 (p {wp(SM["P_nogain_mkf_noisy"].qerr):.2g})')
# predicted change in q by each method (vs uncorrected) and true gain contribution, per mouse
pred = {a: (SM[f'{a}_noisy'].q - SM['uncorr'].q) for a in ('div', 'reg', 'mkf')}
true_gain = SM['truth'].q - SM['uncorr'].q
L.append(f'  sim: q(truth) - q(uncorr) = gain contribution {true_gain.median():+.2f}e-3; predicted method change (noisy g) '
         + ', '.join(f'{a} {pred[a].median():+.2f}' for a in pred))

# ---------------------------------------------------------------- real data
L.append(f'\nREAL V1 ({len(SESS)} BO1.1 mice; Plan C preprocessing, 400 orderings, 8 stimulus comparisons, q fit identical)')
df = pd.DataFrame([dict(session=s, N=R[s]['N'], **{f'q_{a}': R[s]['q'][a] * K for a in R[s]['q']},
                        **{f'Iend_{a}': R[s]['I_end'][a] for a in R[s]['I_end']},
                        sd_fold_mk=np.std(R[s]['q_folds']['mk']) * K, sd_fold_reg=np.std(R[s]['q_folds']['reg']) * K,
                        qmk_foldmed=np.median(R[s]['q_folds']['mk']) * K, k_half_r=R[s]['k_half_r'],
                        f_D_lt05=R[s]['f_D_lt05'], f_D_lt0=R[s]['f_D_lt0'], frac_k_neg=R[s]['frac_k_neg'],
                        pred_mk=pred['mkf'][s], pred_div=pred['div'][s], pred_reg=pred['reg'][s], sim_gain=true_gain[s])
                   for s in SESS])
df.to_csv('results/prof/mk_per_mouse.csv', index=False)
L.append(f'  denominators (primary rule D >= 0.5): floored entries median {100 * df.f_D_lt05.median():.1f}% '
         f'(D < 0: {100 * df.f_D_lt0.median():.2f}%); k_i cross-half r median {df.k_half_r.median():.2f} (min {df.k_half_r.min():.2f}); '
         f'k_i < 0 in {100 * df.frac_k_neg.median():.0f}% of neurons')
for a in ['orig', 'div', 'reg', 'mk', 'mk_floor01', 'mk_skip']:
    L.append(f'  q {a:11s} median {df[f"q_{a}"].median():.3f}e-3  IQR [{df[f"q_{a}"].quantile(.25):.2f}, {df[f"q_{a}"].quantile(.75):.2f}]')
L.append('  paired dq (mice = unit; bootstrap 95% CI of the median; Wilcoxon signed-rank)')
for a, b in [('mk', 'orig'), ('div', 'orig'), ('reg', 'orig'), ('mk', 'div'), ('mk', 'reg'), ('mk_floor01', 'orig'), ('mk_skip', 'orig')]:
    x = df[f'q_{a}'] - df[f'q_{b}']; lo, hi = boot_med(x)
    L.append(f'    {a:10s} - {b:5s} {x.median():+.3f}e-3 [{lo:+.2f}, {hi:+.2f}]  lower in {(x < 0).sum():2d}/30  p {wp(x):.2g}')
x = df.qmk_foldmed - df.q_orig
L.append(f'    mk (median over 10 folds) - orig {x.median():+.3f}e-3 [{boot_med(x)[0]:+.2f}, {boot_med(x)[1]:+.2f}]  lower in {(x < 0).sum()}/30  p {wp(x):.2g}')
L.append(f'  fold-to-fold SD of q within mouse: mk {df.sd_fold_mk.median():.2f}e-3, reg {df.sd_fold_reg.median():.2f}e-3 '
         f'(between-mouse SD of q_orig {df.q_orig.std():.2f}e-3)')
# information across population sizes, relative to orig
Lr = {}
for a in ('div', 'reg', 'mk'):
    rows = []
    for s in SESS:
        o, c = np.array(R[s]['curves']['orig']), np.array(R[s]['curves'][a])
        rows.append({n: c[n - 1] / o[n - 1] - 1 for n in (10, 20, 35)} | {'N': c[-1] / o[-1] - 1})
    Lr[a] = pd.DataFrame(rows)
L.append('  information change vs orig, median across mice (I_method / I_orig - 1):')
for a in Lr:
    L.append(f'    {a:4s} ' + '  '.join(f'n={c}: {100 * Lr[a][c].median():+.1f}% ({(Lr[a][c] > 0).sum()}/30 up)' for c in Lr[a]))
# attribution: real change vs matched-simulation prediction
L.append('  real vs matched-simulation prediction (per mouse):')
for a in ('mk', 'div', 'reg'):
    real = df[f'q_{a}'] - df.q_orig
    r = spearmanr(real, df[f'pred_{a}']).correlation
    L.append(f'    {a:4s} real dq {real.median():+.2f}e-3, sim-predicted {df[f"pred_{a}"].median():+.2f}e-3, Spearman {r:+.2f}')
L.append(f'    sim gain contribution (truth - uncorr) {df.sim_gain.median():+.2f}e-3; sim q_uncorr {SM["uncorr"].q.median():.2f} vs real q_orig {df.q_orig.median():.2f}')
txt = '\n'.join(L)
open('results/prof/mk_summary.txt', 'w').write(txt)
print(txt)

# ---------------------------------------------------------------- figure
col = dict(truth='#111111', uncorr='#8a8a8a', div='#1f5fbf', reg='#c2410c', mkf='#2e7d32', mko='#6aa84f', mk='#2e7d32', orig='#8a8a8a')


def ratio_curve(get, ref, nmax=None):
    rows = []
    for s in SESS:
        c, o = np.array(get(s)), np.array(ref(s))
        r = np.full(115, np.nan); r[:len(c)] = c / o; rows.append(r)
    A = np.array(rows); ok = np.sum(np.isfinite(A), 0) >= 15
    return np.arange(1, 116)[ok], np.nanmedian(A, 0)[ok]


fig, ax = plt.subplots(1, 4, figsize=(17, 4))
for i, (pre, ttl) in enumerate((('', 'A  sim, Gaussian noise (noisy g)'), ('P_', 'B  sim, Poisson-like noise (noisy g)'))):
    for nm, lab in (('uncorr', 'uncorrected'), ('div_noisy', 'uniform division'), ('reg_noisy', 'regression'),
                    ('mkf_noisy', 'neuron-specific mult. (fitted k)'), ('mko_true', 'oracle k, true g'), ('nogain_mkf_noisy', 'no-gain control + mkf')):
        if pre == 'P_' and nm == 'mko_true':
            continue
        key = pre + nm
        cc = col.get(nm.split('_')[0], '#999')
        ls = ':' if nm.startswith('nogain') else ('--' if nm.startswith('mko') else '-')
        n, r = ratio_curve(lambda s: S[s]['curves'][key], lambda s: S[s]['curves'][pre + 'truth'])
        ax[i].plot(n, 100 * (r - 1), ls, color=cc if not nm.startswith('nogain') else '#2e7d32', lw=1.8, label=lab)
    ax[i].axhline(0, color='k', lw=.6)
    ax[i].set(xlabel='neurons n', ylabel='I(n) error vs no-gain truth (%)', title=ttl)
ax[0].legend(frameon=False, fontsize=7.5)
for a in ('div', 'reg', 'mk'):
    n, r = ratio_curve(lambda s: R[s]['curves'][a], lambda s: R[s]['curves']['orig'])
    ax[2].plot(n, 100 * (r - 1), color=col[a], lw=1.8, label={'div': 'uniform division', 'reg': 'regression', 'mk': 'neuron-specific mult.'}[a])
ax[2].axhline(0, color='k', lw=.6)
ax[2].set(xlabel='neurons n', ylabel='I(n) change vs original (%)', title='C  real V1: information change (median, 30 mice)')
ax[2].legend(frameon=False, fontsize=8)
for j, a in enumerate(['orig', 'div', 'reg', 'mk']):
    ax[3].scatter(np.full(30, j) + rng.uniform(-.08, .08, 30), df[f'q_{a}'], s=12, color=col[a], alpha=.8)
    ax[3].plot([j - .25, j + .25], [df[f'q_{a}'].median()] * 2, color='k', lw=2)
for _, r in df.iterrows():
    ax[3].plot(range(4), [r.q_orig, r.q_div, r.q_reg, r.q_mk], color='#bbbbbb', lw=.5, zorder=0)
ax[3].set_xticks(range(4), ['original', 'division', 'regression', 'neuron-\nspecific'])
ax[3].set(ylabel='q = 1/n½ (×10⁻³)', title='D  real V1: saturation q per mouse')
for a_ in ax:
    a_.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
fig.savefig('results/prof/fig_mk.png', dpi=150)
