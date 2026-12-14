"""Aggregate gain_models.py: per-mouse CV R2, paired across-mouse tests (mice = units), model recovery in matched sims.
Writes results/prof/gainmodel_summary.txt, results/prof/gainmodel_per_mouse.csv, results/prof/fig_gainmodel.png"""
import json
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, binomtest
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

SESS = open('results/exp_factors/v1_sessions.txt').read().split()
G = [json.load(open(f'results/prof/gainmodel/gm_{s}.json')) for s in SESS]
M = ['ADD', 'MULT', 'KC', 'K1', 'MIX']
rel = json.load(open('results/calib/ghat_reliability.json'))
rng = np.random.default_rng(5)
df = pd.DataFrame([dict(session=g['session'], N=g['N'], T=g['T'], **{m: g['R2'][m] for m in M},
                        **{'shuf_' + m: g['R2_shuffled_gain'][m] for m in M},
                        kc=g['kc_full'], kc_disatt=g['kc_full'] / rel[g['session']]['R_full'], k_median=g['k_median'],
                        rel_k=g['rel_k'], rel_beta=g['rel_beta'], cv_k_true=g['cv_k_true'], frac_k_pos=g['frac_k_pos'],
                        rho_b_mu=g['rho_b_mu'], dbdmu=g['pooled_dbdmu'], fn_MULT_gt_ADD=g['frac_neurons_MULT_gt_ADD'],
                        fn_MIX_gt_MULT=g['frac_neurons_MIX_gt_MULT'], rho_x=g['rho_x']) for g in G])
df.to_csv('results/prof/gainmodel_per_mouse.csv', index=False)
L = [f'Gain-modulation model comparison: {len(df)} BO1.1 V1 mice, N median {df.N.median():.0f} neurons, '
     f'T median {df['T'].median():.0f} trials; 10-fold condition-stratified CV x 3, identical folds; R2 = out-of-sample '
     f'fraction of trial-to-trial (within-condition) variance explained, pooled over neurons, vs M0 = condition mean']
L.append('\nCV R2 per mouse: median [IQR]   (mean)')
for m in M:
    L.append(f'  {m:5s} {df[m].median():.4f} [{df[m].quantile(.25):.4f}, {df[m].quantile(.75):.4f}]  ({df[m].mean():.4f})')
L.append('  shuffled-gain control (ref. trials permuted within condition): ' +
         ', '.join(f'{m} {df["shuf_" + m].median():+.4f}' for m in M))


def paired(a, b, lbl):
    dd = (df[a] - df[b]).values
    bt = [np.median(rng.choice(dd, len(dd))) for _ in range(5000)]
    lo, hi = np.percentile(bt, [2.5, 97.5])
    rr = np.median(dd / df[b].values)
    p = wilcoxon(dd).pvalue
    L.append(f'  {lbl:34s} median dR2 {np.median(dd):+.4f} [95% CI {lo:+.4f}, {hi:+.4f}]  rel {100 * rr:+.1f}%  '
             f'{(dd > 0).sum():2d}/{len(dd)} mice >0  Wilcoxon p {p:.2g}')


L.append('\nPAIRED across mice (dR2 = first - second; bootstrap CI of median over mice; rel = median dR2 / R2 of second)')
for a, b, lbl in [('MULT', 'ADD', 'MULT - ADD'), ('MIX', 'MULT', 'MIX - MULT (additive term on top)'),
                  ('MIX', 'ADD', 'MIX - ADD (rate-dependent term on top)'), ('MULT', 'KC', 'MULT - KC (heterogeneous k_i)'),
                  ('KC', 'K1', 'KC - K1 (fitted vs unit magnitude)'), ('MULT', 'K1', 'MULT - K1'), ('ADD', 'K1', 'ADD - K1')]:
    paired(a, b, lbl)
win = df[M].idxmax(1).value_counts()
L.append('  best model per mouse: ' + ', '.join(f'{m} {win.get(m, 0)}' for m in M))
L.append(f'  per-neuron: MULT > ADD in median {100 * df.fn_MULT_gt_ADD.median():.0f}% of neurons; MIX > MULT in '
         f'{100 * df.fn_MIX_gt_MULT.median():.0f}%')

L.append('\nCOUPLING PARAMETERS (full-data fit on Plan C g_hat; median [IQR] across mice)')
q = lambda c: f'{df[c].median():.2f} [{df[c].quantile(.25):.2f}, {df[c].quantile(.75):.2f}]'
L.append(f'  common k (KC): {q("kc")}; disattenuated by R_full: {q("kc_disatt")}  (uniform division assumes 1)')
L.append(f'  per-neuron k_i: median {q("k_median")}; fraction k_i > 0: {q("frac_k_pos")}')
L.append(f'  split-half reliability (Spearman, g re-estimated per half): k_i {q("rel_k")}, beta_i {q("rel_beta")}')
L.append(f'  noise-corrected CV of k_i across neurons (sqrt cov(k_A,k_B)/|mean k|): {q("cv_k_true")}')
L.append(f'  sign test fraction k_i>0 > 0.5: {(df.frac_k_pos > .5).sum()}/{len(df)}')

L.append('\nGAIN SENSITIVITY vs STIMULUS-DEPENDENT RATE (b_i(s) half B, mu_i(s) half A, within neuron)')
L.append(f'  median within-neuron Spearman: {q("rho_b_mu")}  (> 0 in {(df.rho_b_mu > 0).sum()}/30, '
         f'Wilcoxon p {wilcoxon(df.rho_b_mu).pvalue:.2g})')
L.append(f'  pooled slope db/dmu (Hz per unit gain per Hz): {q("dbdmu")}  (ADD predicts 0, K1 predicts ~1)')

# ---------------------------------------------------------------- matched simulations
SC = ['NULL', 'ADD', 'MULT', 'MIX', 'K1']
for rn, lab in (('rel', 'rho = corr_g (within-area reliability)'), ('cross', 'rho = rho_x (cross-area, pessimistic)')):
    L.append(f'\nMATCHED SIMULATIONS, {lab}: median CV R2 across mice; recovery = mice where model wins')
    L.append('  truth   ' + ''.join(f'{m:>8s}' for m in M) + '   winner counts (ADD/MULT/KC/K1/MIX)   rho_b_mu  db/dmu')
    for sc in SC:
        R = pd.DataFrame([g['sim'][rn][sc] for g in G if rn in g['sim']])
        w = R[M].idxmax(1).value_counts()
        L.append(f'  {sc:6s}  ' + ''.join(f'{R[m].median():8.4f}' for m in M) + '   ' +
                 '/'.join(str(w.get(m, 0)) for m in M) + f'   {R.rho_b_mu.median():+.3f}   {R.dbdmu.median():+.3f}')
    if rn == 'rel':
        # per-mouse signature: (MULT-ADD)/MIX and (MIX-MULT)/MIX, real vs each simulated truth
        sig = lambda d: ((d['MULT'] - d['ADD']) / d['MIX'], (d['MIX'] - d['MULT']) / d['MIX'])
        sr = sig(df)
        L.append(f'  signature (MULT-ADD)/MIX, (MIX-MULT)/MIX: real {np.median(sr[0]):+.3f}, {np.median(sr[1]):+.3f}')
        for sc in ['ADD', 'MULT', 'MIX', 'K1']:
            R = pd.DataFrame([g['sim'][rn][sc] for g in G])
            s2 = sig(R)
            L.append(f'      sim {sc:4s}: {np.median(s2[0]):+.3f}, {np.median(s2[1]):+.3f}   '
                     f'real - sim paired: Wilcoxon p {wilcoxon(sr[0] - s2[0]).pvalue:.2g}, {wilcoxon(sr[1] - s2[1]).pvalue:.2g}')
        sm = pd.DataFrame([g['sim'][rn]['MULT'] for g in G])
        L.append(f'  real vs sim-MULT per mouse: Spearman(R2_MULT real, sim) '
                 f'{pd.Series(df.MULT.values).corr(pd.Series(sm.MULT.values), method="spearman"):+.2f}; '
                 f'real/sim median ratio {np.median(df.MULT.values / sm.MULT.values):.2f}')
txt = '\n'.join(L)
open('results/prof/gainmodel_summary.txt', 'w').write(txt)
print(txt)

# ---------------------------------------------------------------- figure
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
order = ['ADD', 'K1', 'KC', 'MULT', 'MIX']
for _, r in df.iterrows():
    ax[0].plot(range(5), [r[m] for m in order], color='#9aa5b1', lw=.7, alpha=.7)
ax[0].plot(range(5), [df[m].median() for m in order], color='#1f3a93', lw=2.2, marker='o', ms=6, label='median')
ax[0].set_xticks(range(5), ['additive\n(β_i)', 'k=1\n(division)', 'common k', 'mult.\n(k_i)', 'mixed'])
ax[0].set(ylabel='out-of-sample R² (within-condition var.)', title='A  CV R², one line per mouse (n=30)')
cr = np.array([g['curve_b_mu'] for g in G])
ax[1].plot(cr[:, :, 0].mean(0), cr[:, :, 1].mean(0), 'o-', color='#111', lw=2, ms=6, label='real')
for sc, c in (('ADD', '#c2410c'), ('MULT', '#1f5fbf'), ('K1', '#2e7d32')):
    cs = np.array([g['sim']['rel'][sc]['curve_b_mu'] for g in G])
    ax[1].plot(cs[:, :, 0].mean(0), cs[:, :, 1].mean(0), 's--', color=c, lw=1.4, ms=4, label=f'sim {sc}')
ax[1].set(xlabel='condition mean rate μ_i(s), half A (Hz; within-neuron quintiles)',
          ylabel='gain slope b_i(s), half B (Hz / unit gain)', title='B  gain sensitivity vs rate')
ax[1].legend(frameon=False, fontsize=8)
C = np.zeros((5, 5))
for i, sc in enumerate(['ADD', 'K1', 'MULT', 'MIX', 'NULL']):
    w = pd.Series([max(M, key=lambda m: g['sim']['rel'][sc][m]) for g in G]).value_counts()
    C[i] = [w.get(m, 0) for m in order]
im = ax[2].imshow(C, cmap='Blues', vmin=0, vmax=30)
for i in range(5):
    for j in range(5):
        ax[2].text(j, i, int(C[i, j]), ha='center', va='center', fontsize=9, color='w' if C[i, j] > 18 else 'k')
ax[2].set_xticks(range(5), ['ADD', 'K1', 'KC', 'MULT', 'MIX'])
ax[2].set_yticks(range(5), ['ADD', 'K1', 'MULT', 'MIX', 'NULL'])
real_w = df[M].idxmax(1).value_counts()
ax[2].set(xlabel='winning model (CV)', ylabel='simulated truth',
          title='C  model recovery (30 mice / row)\nreal: ' + ', '.join(f'{m} {real_w.get(m, 0)}' for m in order))
for a in ax[:2]:
    a.spines[['top', 'right']].set_visible(False)
fig.tight_layout()
fig.savefig('results/prof/fig_gainmodel.png', dpi=160)
