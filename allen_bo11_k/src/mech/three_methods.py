"""One figure for the three gain-removal methods: regression of g_hat (fixed vector, wrong model), division by g_hat,
stimulus-dependent subtraction (k_i mu_i(s) dg, 10-fold cross-fitted). Inputs are Nellie's per-mouse outputs
(nellie_repo/allen_bo11_k/results/prof/), all on Plan C's pipeline, plus K's fan analysis (results/mech/fan_*.json).
  simulation (professor's design, gain-free truth known; K's E1 generative model, Gaussian private noise, 20 reps):
    sim/sim_<sid>.json          truth, uncorrected, divide / regress with true and noisy g, both applied to gain-free data
    mk/sim_fair_<sid>.json      truth, subtraction (sub10) with true and noisy g, and applied to gain-free data
    each method is compared with the truth of its own file (paired realisations)
  real V1: mk/sub_real_<sid>.json  curves and q for orig / reg / div / sub10
Outputs: results/mech/fig_three_methods.png, results/mech/three_methods_summary.json"""
import json, os, numpy as np
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

P = 'results/prof/' if os.path.isdir('results/prof') else '/scratch/qt2113/nellie_repo/allen_bo11_k/results/prof/'
S = open('results/exp_factors/v1_sessions.txt').read().split()
COL = dict(truth='#000000', uncorr='#9a9a9a', reg='#c0502a', div='#2a6fb0', sub='#1b8a7a')
NAME = dict(truth='gain-free truth', uncorr='uncorrected', reg='regress ĝ (wrong)', div='divide by ĝ', sub='stim.-dep. subtract')
NMAX = 35                                   # all 30 mice have N >= 35
n = np.arange(1, NMAX + 1)

sim = {s: json.load(open(P + f'sim/sim_{s}.json')) for s in S}
fair = {s: json.load(open(P + f'mk/sim_fair_{s}.json')) for s in S}
real = {s: json.load(open(P + f'mk/sub_real_{s}.json')) for s in S}
fan = {s: json.load(open(f'results/mech/fan_{s}.json')) for s in S}


def q_mean(d, k):
    return float(np.mean(d['q'][k])) * 1e3


def ratio(d, k, ref):
    return np.array(d['curves'][k][:NMAX]) / np.array(d['curves'][ref][:NMAX])


# ---- simulation: per mouse q (mean over reps) and curve ratio to the paired truth
SIMQ = {m: [] for m in ('truth', 'uncorr', 'reg_true', 'reg_noisy', 'div_true', 'div_noisy', 'sub_true', 'sub_noisy',
                        'ng_reg', 'ng_div', 'ng_sub', 'truth_fair')}
SIMC = {m: [] for m in ('uncorr', 'reg_true', 'reg_noisy', 'div_true', 'div_noisy', 'sub_true', 'sub_noisy')}
for s in S:
    a, f = sim[s], fair[s]
    for m in ('truth', 'uncorr', 'reg_true', 'reg_noisy', 'div_true', 'div_noisy'):
        SIMQ[m].append(q_mean(a, m))
    SIMQ['sub_true'].append(q_mean(f, 'sub10_G_true')); SIMQ['sub_noisy'].append(q_mean(f, 'sub10_G_noisy'))
    SIMQ['truth_fair'].append(q_mean(f, 'truth'))
    SIMQ['ng_reg'].append(q_mean(a, 'nogain_reg_noisy') - q_mean(a, 'truth'))
    SIMQ['ng_div'].append(q_mean(a, 'nogain_div_noisy') - q_mean(a, 'truth'))
    SIMQ['ng_sub'].append(q_mean(f, 'sub10_nogainG_noisy') - q_mean(f, 'truth'))
    for m in ('uncorr', 'reg_true', 'reg_noisy', 'div_true', 'div_noisy'):
        SIMC[m].append(ratio(a, m, 'truth'))
    SIMC['sub_true'].append(ratio(f, 'sub10_G_true', 'truth')); SIMC['sub_noisy'].append(ratio(f, 'sub10_G_noisy', 'truth'))
SIMQ = {k: np.array(v) for k, v in SIMQ.items()}
SIMC = {k: np.array(v) for k, v in SIMC.items()}

# ---- real data
RQ = {m: np.array([real[s]['q'][k] * 1e3 for s in S]) for m, k in (('orig', 'orig'), ('reg', 'reg'), ('div', 'div'), ('sub', 'sub10'))}
RC = {m: np.array([ratio(real[s], k, 'orig') for s in S]) for m, k in (('reg', 'reg'), ('div', 'div'), ('sub', 'sub10'))}
RE = {m: np.array([real[s]['I_end'][k] / real[s]['I_end']['orig'] for s in S]) for m, k in (('reg', 'reg'), ('div', 'div'), ('sub', 'sub10'))}
FAN = {m: np.array([fan[s][m]['fan'] for s in S]) for m in ('raw', 'reg', 'div', 'sub')}


def pw(x, y):
    d = np.asarray(y) - np.asarray(x)
    return dict(before=float(np.median(x)), after=float(np.median(y)), change=float(np.median(d)), n_lower=int((d < 0).sum()),
                n=len(d), p=float(wilcoxon(d).pvalue))


out = dict(
    sim=dict(q_median={k: float(np.median(v)) for k, v in SIMQ.items() if not k.startswith('ng_')},
             q_minus_truth_median={k: float(np.median(SIMQ[k] - (SIMQ['truth_fair'] if k.startswith('sub') else SIMQ['truth'])))
                                   for k in ('uncorr', 'reg_true', 'reg_noisy', 'div_true', 'div_noisy', 'sub_true', 'sub_noisy')},
             curve_ratio_n10_n35={k: [float(np.median(v[:, 9])), float(np.median(v[:, -1]))] for k, v in SIMC.items()},
             nogain_q_minus_truth_median={k: float(np.median(SIMQ[k])) for k in ('ng_reg', 'ng_div', 'ng_sub')}),
    real=dict(q={m: pw(RQ['orig'], RQ[m]) for m in ('reg', 'div', 'sub')},
              q_positive_after={m: int((RQ[m] > 0).sum()) for m in RQ},
              I_ratio_n10_n35={m: [float(np.median(v[:, 9])), float(np.median(v[:, -1]))] for m, v in RC.items()},
              I_ratio_at_full_N={m: dict(median=float(np.median(v)), n_up=int((v > 1).sum())) for m, v in RE.items()},
              fan={m: float(np.median(v)) for m, v in FAN.items()}))
json.dump(out, open('results/mech/three_methods_summary.json', 'w'), indent=1)

# ---------------- figure
fig = plt.figure(figsize=(16, 9.2))
gs = fig.add_gridspec(2, 3, hspace=0.5, wspace=0.36)
fig.text(0.02, 0.965, 'Simulation (professor\'s design): matched populations with and without gain; known gain-free truth; 30 template mice × 20 reps',
         fontsize=11.5, fontweight='bold')
fig.text(0.02, 0.475, 'Real V1, 30 mice (Plan C pipeline)', fontsize=11.5, fontweight='bold')


def med_line(ax, arr, col, ls='-', lab=None, band=False):
    m = np.median(arr, 0)
    if band:
        ax.fill_between(n, np.percentile(arr, 25, 0), np.percentile(arr, 75, 0), color=col, alpha=.15, lw=0)
    ax.plot(n, m, color=col, ls=ls, lw=2.2, label=lab)


# a: information curve recovery
ax = fig.add_subplot(gs[0, 0])
ax.axhline(1, color='k', lw=1.4, label='gain-free truth')
med_line(ax, SIMC['uncorr'], COL['uncorr'], lab='uncorrected')
for m in ('reg', 'div', 'sub'):
    med_line(ax, SIMC[f'{m}_true'], COL[m], '-', NAME[m] + ', true g')
    med_line(ax, SIMC[f'{m}_noisy'], COL[m], '--', NAME[m] + ', noisy ĝ')
ax.set_xlim(10, NMAX); ax.set_ylim(0.42, 1.06)
ax.set_xlabel('neurons n'); ax.set_ylabel('I(n) / I_truth(n)   (median over mice)')
ax.set_title('a  recovery of the gain-free information curve', loc='left', fontweight='bold', fontsize=11.5)
ax.legend(fontsize=7.6, ncol=2, loc='lower left', frameon=False)

# b: q per mouse
ax = fig.add_subplot(gs[0, 1])
cols = [('truth', 'truth', COL['truth']), ('uncorr', 'uncorr.', COL['uncorr']),
        ('reg_true', 'reg\ntrue', COL['reg']), ('reg_noisy', 'reg\nnoisy', COL['reg']),
        ('div_true', 'div\ntrue', COL['div']), ('div_noisy', 'div\nnoisy', COL['div']),
        ('sub_true', 'sub\ntrue', COL['sub']), ('sub_noisy', 'sub\nnoisy', COL['sub'])]
for j, (k, lab, c) in enumerate(cols):
    v = SIMQ[k]
    ax.scatter(np.full(len(v), j) + np.random.default_rng(j).uniform(-.12, .12, len(v)), v, s=11, color=c,
               alpha=.55 if 'noisy' in k else .9)
    ax.hlines(np.median(v), j - .3, j + .3, color='k', lw=2.4)
ax.axhline(np.median(SIMQ['truth']), color='k', ls=':', lw=1)
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c[1] for c in cols], fontsize=8.5)
ax.text(0.99, 0.97, 'reg = regress ĝ, div = divide, sub = stim.-dep. subtract\ntrue = true gain, noisy = ĝ with measured noise', transform=ax.transAxes, ha='right', va='top', fontsize=7.8, color='#444')
ax.set_ylabel('q = 1/n½  (×10⁻³)'); ax.set_ylim(-3, 12.6)
ax.set_title('b  saturation q (dotted = truth)', loc='left', fontweight='bold', fontsize=11.5)

# c: gain-free control
ax = fig.add_subplot(gs[0, 2])
for j, (k, m) in enumerate((('ng_reg', 'reg'), ('ng_div', 'div'), ('ng_sub', 'sub'))):
    v = SIMQ[k]
    ax.scatter(np.full(len(v), j) + np.random.default_rng(j + 9).uniform(-.1, .1, len(v)), v, s=14, color=COL[m])
    ax.hlines(np.median(v), j - .3, j + .3, color='k', lw=2.4)
    ax.text(j, 8.6, f'{np.median(v):+.2f}', ha='center', fontsize=10)
ax.axhline(0, color='k', lw=1)
ax.set_xticks(range(3)); ax.set_xticklabels(['regress ĝ', 'divide by ĝ', 'stim.-dep.\nsubtract'], fontsize=9)
ax.set_ylabel('q on gain-free data − q truth (×10⁻³)'); ax.set_ylim(-2, 9.5)
ax.set_title('c  control: NO gain in the data', loc='left', fontweight='bold', fontsize=11.5)

# d: real information ratio
ax = fig.add_subplot(gs[1, 0])
ax.axhline(1, color='k', lw=1.2)
for m in ('reg', 'div', 'sub'):
    med_line(ax, RC[m], COL[m], '-', NAME[m], band=True)
ax.set_xlim(10, NMAX); ax.set_xlabel('neurons n'); ax.set_ylabel('I_corrected(n) / I_raw(n)   (median, IQR)')
ax.set_title('d  information after removing the gain', loc='left', fontweight='bold', fontsize=11.5)
ax.legend(fontsize=8.5, loc='upper left', frameon=False)

# e: real q per mouse
ax = fig.add_subplot(gs[1, 1])
order = [('orig', 'raw', '#555555'), ('reg', 'regress ĝ\n(wrong)', COL['reg']), ('div', 'divide\nby ĝ', COL['div']), ('sub', 'stim.-dep.\nsubtract', COL['sub'])]
for i in range(len(S)):
    ax.plot(range(4), [RQ[k][i] for k, _, _ in order], color='#ccc', lw=.6, zorder=1)
for j, (k, lab, c) in enumerate(order):
    v = RQ[k]
    ax.scatter(np.full(len(v), j), v, s=14, color=c, zorder=2)
    ax.hlines(np.median(v), j - .28, j + .28, color='k', lw=2.5, zorder=3)
    ax.text(j, 12.3, f'{np.median(v):.2f}', ha='center', fontsize=10)
ax.axhline(0, color='#888', lw=.8)
ax.set_xticks(range(4)); ax.set_xticklabels([o[1] for o in order], fontsize=9)
ax.set_ylabel('q = 1/n½  (×10⁻³)'); ax.set_ylim(-8, 13.4)
ax.set_title('e  saturation per mouse (median above)', loc='left', fontweight='bold', fontsize=11.5)

# f: mechanism
ax = fig.add_subplot(gs[1, 2])
order = [('raw', 'raw', '#555555'), ('reg', 'regress ĝ', COL['reg']), ('div', 'divide', COL['div']), ('sub', 'stim.-dep.\nsubtract', COL['sub'])]
for i in range(len(S)):
    ax.plot(range(4), [FAN[k][i] for k, _, _ in order], color='#ccc', lw=.6, zorder=1)
for j, (k, lab, c) in enumerate(order):
    v = FAN[k]
    ax.scatter(np.full(len(v), j), v, s=14, color=c, zorder=2)
    ax.hlines(np.median(v), j - .28, j + .28, color='k', lw=2.5, zorder=3)
ax.axhline(0, color='#888', lw=.8); ax.axhline(1, color='#888', lw=.8, ls='--')
ax.set_xticks(range(4)); ax.set_xticklabels([o[1] for o in order], fontsize=9)
ax.set_ylabel('gain "fan" on the signal axis\n(1 = full multiplicative, 0 = removed)')
ax.set_title('f  why: only div / subtract remove the\n    signal-aligned part of the gain', loc='left', fontweight='bold', fontsize=11.5)
plt.savefig('results/mech/fig_three_methods.png', dpi=130, bbox_inches='tight')
print(json.dumps(out, indent=1))

# ---- compact arrays for the plan page (merged into src/nds/site/main_data.json as "three" by add_three_data.py)
r3 = lambda a: [round(float(x), 4) for x in a]
site = dict(n=list(range(10, NMAX + 1)),
            sim_curves={k: r3(np.median(v, 0)[9:]) for k, v in SIMC.items()},
            sim_q={k: r3(SIMQ[k]) for k in ('truth', 'uncorr', 'reg_true', 'reg_noisy', 'div_true', 'div_noisy', 'sub_true', 'sub_noisy')},
            sim_ng={k: r3(SIMQ['ng_' + k]) for k in ('reg', 'div', 'sub')},
            real_curves={m: dict(med=r3(np.median(v, 0)[9:]), lo=r3(np.percentile(v, 25, 0)[9:]), hi=r3(np.percentile(v, 75, 0)[9:]))
                         for m, v in RC.items()},
            real_q={k: r3(v) for k, v in RQ.items()}, fan={k: r3(v) for k, v in FAN.items()},
            real_end={m: r3(v) for m, v in RE.items()})
json.dump(site, open('results/mech/three_methods_site.json', 'w'))
