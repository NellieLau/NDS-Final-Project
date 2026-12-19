"""EXPLORATORY state-dependent coding extension: group summary across mice (mice = replicates).
Usage: python -I src/state/summarize_state.py [prefix]   (prefix '' = main run, 'pilot_' = pilot files)
Primary family (frozen before the 30-mouse run; Holm across the family): real vs matched gain-only simulation (base), paired
Wilcoxon across mice -- dR2(INT-MIX); blocked-split generalisation gap, SA-P, W-P, log state effect (direction, TF);
TF - direction interaction; gain-only decoder vs 0.  Sensitivity: positive controls (pc05, pc10) vs base with the same tests."""
import sys, json, glob
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, spearmanr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

PRE = sys.argv[1] if len(sys.argv) > 1 else ''
OUT = 'results/state'
files = sorted(glob.glob(f'{OUT}/{PRE}state_*.json'))
SC = ['base', 'base_x', 'pc05', 'pc10']


def dec_stats(D, tag):
    r = {}
    for t in ('dir', 'tf'):
        d = D[t]
        win, crs = (d['Wh@1'] + d['Wl@0']) / 2, (d['Wh@0'] + d['Wl@1']) / 2
        r.update({f'{tag}gap_{t}': win - crs, f'{tag}relgap_{t}': (win - crs) / win, f'{tag}within_{t}': win,
                  f'{tag}SAP_{t}': (d['SA@0'] + d['SA@1'] - d['P@0'] - d['P@1']) / 2,
                  f'{tag}WP_{t}': (d['Wh@1'] - d['P@1'] + d['Wl@0'] - d['P@0']) / 2,
                  f'{tag}G_{t}': (d['G@0'] + d['G@1']) / 2,
                  f'{tag}lr_{t}': np.log(max(d['Wh@1'], .1) / max(d['Wl@0'], .1)), f'{tag}dd_{t}': d['Wh@1'] - d['Wl@0'],
                  f'{tag}aucgap_{t}': (d['auc_Wh@1'] + d['auc_Wl@0'] - d['auc_Wh@0'] - d['auc_Wl@1']) / 2,
                  f'{tag}ntrain_{t}': d['n_train']})
    r[f'{tag}inter'] = r[f'{tag}lr_tf'] - r[f'{tag}lr_dir']
    r[f'{tag}inter_abs'] = r[f'{tag}dd_tf'] - r[f'{tag}dd_dir']
    return r


def one(o_real, enc_keys):
    r = {}
    for k, v in enc_keys.items():
        r[k] = o_real[v[0]][v[1]]
    r.update(dec_stats(o_real['dec_state_blocked'], 'b_'))
    r.update(dec_stats(o_real['dec_state'], 'r_'))
    r.update(dec_stats(o_real['dec_time'], 't_'))
    if 'dec_resid' in o_real:
        r.update(dec_stats(o_real['dec_resid'], 'x_'))
    return r


ENC_REAL = dict(dR2=('enc', 'dR2'), R2_MIX=('enc', 'R2_MIX'), R2_INT=('enc', 'R2_INT'), dR2_Q=('enc', 'dR2_Q'),
                dR2_IQ=('enc', 'dR2_IQ'), dR2_blk=('enc_blocked', 'dR2'), dR2_D=('enc_drift', 'dR2_D'),
                drift_gain=('enc_drift', 'drift_gain'), dR2_resid=('enc_resid', 'dR2'), R2_MIX_resid=('enc_resid', 'R2_MIX'),
                dR2_time=('enc_time', 'dR2'), lam_inf=('enc', 'frac_lam_inf'))
ENC_SIM = dict(dR2=('enc', 'dR2'), R2_MIX=('enc', 'R2_MIX'), dR2_Q=('enc', 'dR2_Q'), dR2_IQ=('enc', 'dR2_IQ'),
               dR2_D=('enc_drift', 'dR2_D'), lam_inf=('enc', 'frac_lam_inf'))
rows = []
for f in files:
    o = json.load(open(f)); sid = o['session']
    r = dict(session=sid, src='real', N=o['N'], T=o['T'], **one(o['real'], ENC_REAL), **o['confounds'])
    try:
        w = json.load(open(f'results/exp_factors/fac_{sid}_win.json'))
        r['gain_pupil'] = w['corr']['gain_pupil'] if 'corr' in w else np.nan
    except FileNotFoundError:
        r['gain_pupil'] = np.nan
    rows.append(r)
    for sc in SC:
        reps = [one(rp, ENC_SIM) for rp in o['sim'][sc]]
        rows.append(dict(session=sid, src=sc, **{k: float(np.mean([x[k] for x in reps])) for k in reps[0]}))
df = pd.DataFrame(rows)
df.to_csv(f'{OUT}/{PRE}per_mouse_state.csv', index=False)
P = {s: df[df.src == s].set_index('session').sort_index() for s in ['real'] + SC}
nm = len(P['real'])
rng = np.random.default_rng(0)


def boot_ci(x, B=5000):
    x = np.asarray(x); bs = np.median(x[rng.integers(0, len(x), (B, len(x)))], 1)
    return np.percentile(bs, [2.5, 97.5])


def wil(x):
    x = np.asarray(x); x = x[np.isfinite(x)]
    return float(wilcoxon(x).pvalue) if len(x) >= 6 and np.any(x != 0) else np.nan


PRIMARY = [('dR2', 'A1 encoding: R2(INT) - R2(MIX) x100', 100),
           ('b_gap_dir', 'A2 generalisation gap, direction (d\')', 1), ('b_gap_tf', 'A2 generalisation gap, TF (d\')', 1),
           ('b_SAP_dir', 'A2 state-aware - pooled, direction', 1), ('b_SAP_tf', 'A2 state-aware - pooled, TF', 1),
           ('b_WP_dir', 'A2 within-state - pooled, direction', 1), ('b_WP_tf', 'A2 within-state - pooled, TF', 1),
           ('b_lr_dir', 'A3 state effect log(d\'hi/d\'lo), direction', 1), ('b_lr_tf', 'A3 state effect log(d\'hi/d\'lo), TF', 1),
           ('b_inter', 'A3 interaction TF - direction (log ratio)', 1)]
GONLY = [('b_G_dir', 'A2 gain-only decoder d\', direction'), ('b_G_tf', 'A2 gain-only decoder d\', TF')]
SECOND = [('dR2_blk', 'A1 time-blocked CV', 100, 'base:dR2'), ('dR2_D', 'A1 drift-controlled INTD-MIXD', 100, 'base:dR2_D'),
          ('dR2_IQ', 'A1 beyond rate-nonlinear gain INTQ-MIXQ', 100, 'base:dR2_IQ'), ('dR2_Q', 'A1 MIX+mu^2 - MIX', 100, 'base:dR2_Q'),
          ('dR2_resid', 'A1 state residualised on running+time', 100, None), ('dR2_time', 'A1 session time in place of state', 100, None),
          ('r_gap_dir', 'A2 gap, random splits, direction', 1, 'base:r_gap_dir'), ('r_gap_tf', 'A2 gap, random splits, TF', 1, 'base:r_gap_tf'),
          ('r_inter', 'A3 interaction, random splits', 1, 'base:r_inter'), ('b_inter_abs', 'A3 interaction, absolute d\'', 1, 'base:b_inter_abs'),
          ('b_aucgap_tf', 'A2 gap TF, AUC-d\'', 1, 'base:b_aucgap_tf'),
          ('t_gap_dir', 'drift: early/late gap, direction', 1, 'base:t_gap_dir'), ('t_gap_tf', 'drift: early/late gap, TF', 1, 'base:t_gap_tf'),
          ('x_gap_dir', 'residual-state gap, direction', 1, None), ('x_gap_tf', 'residual-state gap, TF', 1, None),
          ('x_lr_tf', 'residual-state effect TF', 1, None), ('x_inter', 'residual-state interaction', 1, None)]
tab = []
for k, lab, sc in PRIMARY:
    re, ba = P['real'][k] * sc, P['base'][k] * sc
    d = re - ba
    row = dict(stat=lab, key=k, real_med=re.median(), real_ci=boot_ci(re), base_med=ba.median(), base_x_med=P['base_x'][k].median() * sc,
               diff_med=d.median(), diff_ci=boot_ci(d), n_real_gt_base=int((d > 0).sum()), p_real_vs_base=wil(d),
               p_base_vs0=wil(ba), pc05_med=P['pc05'][k].median() * sc, pc10_med=P['pc10'][k].median() * sc,
               p_pc05_vs_base=wil(P['pc05'][k] - P['base'][k]), p_pc10_vs_base=wil(P['pc10'][k] - P['base'][k]),
               p_real_vs_base_x=wil(P['real'][k] - P['base_x'][k]))
    tab.append(row)
for k, lab in GONLY:
    re = P['real'][k]
    tab.append(dict(stat=lab, key=k, real_med=re.median(), real_ci=boot_ci(re), base_med=P['base'][k].median(), diff_med=np.nan,
                    diff_ci=[np.nan, np.nan], n_real_gt_base=int((re > 0).sum()), p_real_vs_base=wil(re), p_base_vs0=wil(P['base'][k])))
# Holm across the primary family (10 real-vs-base tests + 2 gain-only vs 0)
ps = np.array([r['p_real_vs_base'] for r in tab]); order = np.argsort(ps); m_ = len(ps); adj = np.empty(m_); run = 0
for i, j in enumerate(order):
    run = max(run, min(1, (m_ - i) * ps[j])); adj[j] = run
for r, a in zip(tab, adj):
    r['p_holm'] = a
sec = []
for k, lab, sc, ref in SECOND:
    re = P['real'][k] * sc
    row = dict(stat=lab, key=k, real_med=re.median(), real_ci=boot_ci(re), p_real_vs0=wil(re))
    if ref:
        s_, kk = ref.split(':'); ba = P[s_][kk] * sc; d = re - ba
        row.update(base_med=ba.median(), diff_med=d.median(), diff_ci=boot_ci(d), p_real_vs_base=wil(d), n_real_gt_base=int((d > 0).sum()))
        if kk in P['pc10']:
            row.update(pc10_med=P['pc10'][kk].median() * sc, p_pc10_vs_base=wil(P['pc10'][kk] - P['base'][kk]))
    sec.append(row)
R = P['real']
conf = dict(n_mice=nm, s_run=R.s_run.median(), s_t0=R.s_t0.median(), s_autocorr1=R.s_autocorr1.median(),
            state_time_overlap=R.state_time_overlap.median(), s_stim_share=R.s_stim_share.median(),
            s_ghat_within=R.s_ghat_within.median(), gain_pupil=R.gain_pupil.median(), n_pupil=int(R.gain_pupil.notna().sum()),
            R2_MIX=R.R2_MIX.median(), drift_gain=R.drift_gain.median(), R2_MIX_resid=R.R2_MIX_resid.median(),
            ntrain_dir_blocked=R.b_ntrain_dir.median(), ntrain_tf_blocked=R.b_ntrain_tf.median(),
            within_dir=R.b_within_dir.median(), within_tf=R.b_within_tf.median(),
            excess_dR2_vs_s_run=spearmanr(R.dR2 - P['base'].dR2, R.s_run).correlation,
            excess_inter_vs_s_run=spearmanr(R.b_inter - P['base'].b_inter, R.s_run).correlation,
            excess_dR2_vs_gain_pupil=spearmanr((R.dR2 - P['base'].dR2)[R.gain_pupil.notna()], R.gain_pupil.dropna()).correlation)


def fmt(v, nd=3):
    if isinstance(v, (list, np.ndarray)):
        return '[%s, %s]' % (fmt(v[0], nd), fmt(v[1], nd))
    return '' if v is None or (isinstance(v, float) and np.isnan(v)) else (f'{v:.{nd}f}' if isinstance(v, (float, np.floating)) else str(v))


lines = ['| statistic | real median [95% CI] | gain-only sim | real − sim [95% CI] | real>sim | p | p Holm | pc0.5 | pc1.0 | p pc1.0 vs sim |',
         '|---|---|---|---|---|---|---|---|---|---|']
for r in tab:
    lines.append(f"| {r['stat']} | {fmt(r['real_med'])} {fmt(r['real_ci'])} | {fmt(r['base_med'])} | {fmt(r['diff_med'])} {fmt(r['diff_ci'])} | "
                 f"{r['n_real_gt_base']}/{nm} | {fmt(r['p_real_vs_base'], 4)} | {fmt(r['p_holm'], 4)} | {fmt(r.get('pc05_med'))} | "
                 f"{fmt(r.get('pc10_med'))} | {fmt(r.get('p_pc10_vs_base'), 4)} |")
lines += ['', '| secondary / control | real median [95% CI] | p vs 0 | sim | real − sim [95% CI] | p real vs sim | pc1.0 | p pc1.0 vs sim |', '|---|---|---|---|---|---|---|---|']
for r in sec:
    lines.append(f"| {r['stat']} | {fmt(r['real_med'])} {fmt(r['real_ci'])} | {fmt(r['p_real_vs0'], 4)} | {fmt(r.get('base_med'))} | "
                 f"{fmt(r.get('diff_med'))} {fmt(r.get('diff_ci', [np.nan, np.nan]))} | {fmt(r.get('p_real_vs_base'), 4)} | "
                 f"{fmt(r.get('pc10_med'))} | {fmt(r.get('p_pc10_vs_base'), 4)} |")
lines += ['', 'confounds / context (medians): ' + ', '.join(f'{k}={fmt(v)}' for k, v in conf.items())]
open(f'{OUT}/{PRE}table_state.md', 'w').write('\n'.join(lines) + '\n')
json.dump(dict(primary=tab, secondary=sec, confounds=conf), open(f'{OUT}/{PRE}summary_state.json', 'w'),
          default=lambda x: x.tolist() if isinstance(x, np.ndarray) else float(x))
print('\n'.join(lines))

# ------------------------------------------------------------------ figures
COL = dict(real='#1f5fbf', base='#7a7a7a', base_x='#b5b5b5', pc05='#f0a05a', pc10='#c0531a')
MK = dict(real='o', base='s', base_x='s', pc05='^', pc10='^')
LAB = dict(real='real V1', base='gain-only sim', base_x='gain-only sim, ρx', pc05='+ retuning 0.5', pc10='+ retuning 1.0')
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': .6})
jit = np.random.default_rng(1)


def strip(ax, key, srcs, sc=1, title='', ylabel=''):
    for j, s_ in enumerate(srcs):
        v = P[s_][key].values * sc
        ax.scatter(np.full(len(v), j) + jit.uniform(-.12, .12, len(v)), v, s=9, color=COL[s_], marker=MK[s_], alpha=.8, lw=0)
        ax.plot([j - .28, j + .28], [np.median(v)] * 2, color='k', lw=1.6)
    for s in P['real'].index:
        ax.plot([0, 1], [P['real'].loc[s, key] * sc, P[srcs[1]].loc[s, key] * sc], color='#d0d0d0', lw=.4, zorder=0)
    ax.axhline(0, color='k', lw=.5, ls=':')
    ax.set_xticks(range(len(srcs))); ax.set_xticklabels([LAB[s_] for s_ in srcs], rotation=30, ha='right')
    ax.set_title(title, fontsize=8); ax.set_ylabel(ylabel); ax.grid(axis='y', color='#eeeeee', lw=.5); ax.set_axisbelow(True)


ALL = ['real', 'base', 'base_x', 'pc05', 'pc10']
fig, ax = plt.subplots(1, 3, figsize=(10, 3.2), gridspec_kw=dict(width_ratios=[5, 5, 6]))
strip(ax[0], 'dR2', ALL, 100, 'A  extra stimulus × state terms\nR²(INT) − R²(MIX), held-out', 'ΔR² (% of within-condition variance)')
strip(ax[1], 'dR2_D', ALL, 100, 'B  same, drift-controlled\nR²(INTD) − R²(MIXD)', '')
ck = [('dR2', 'primary'), ('dR2_blk', 'time-blocked CV'), ('dR2_D', 'drift-controlled'), ('dR2_IQ', 'beyond MIX+μ²'),
      ('dR2_resid', 'state ⊥ running,time'), ('dR2_time', 'time as "state"')]
for j, (k, _) in enumerate(ck):
    v = R[k].values * 100
    ax[2].scatter(np.full(nm, j) + jit.uniform(-.12, .12, nm), v, s=9, color=COL['real'], alpha=.8, lw=0)
    ax[2].plot([j - .28, j + .28], [np.median(v)] * 2, color='k', lw=1.6)
ax[2].axhline(0, color='k', lw=.5, ls=':'); ax[2].set_xticks(range(len(ck))); ax[2].set_xticklabels([c for _, c in ck], rotation=30, ha='right')
ax[2].set_title('C  real V1: robustness of ΔR²', fontsize=8); ax[2].grid(axis='y', color='#eeeeee', lw=.5); ax[2].set_axisbelow(True)
fig.tight_layout(); fig.savefig(f'{OUT}/{PRE}fig_state_encoding.png', dpi=200); plt.close(fig)

fig, ax = plt.subplots(2, 5, figsize=(13, 5.6))
S3 = ['real', 'base', 'pc05', 'pc10']
for i, (t, tn) in enumerate((('dir', 'direction (45° pairs, TF balanced)'), ('tf', 'TF (adjacent pairs, direction balanced)'))):
    strip(ax[i, 0], f'b_gap_{t}', S3, 1, f'within − cross-state d′\n{tn}', 'Δd′ (decision value)')
    strip(ax[i, 1], f'b_SAP_{t}', S3, 1, 'state-aware − pooled decoder', '')
    strip(ax[i, 2], f'b_WP_{t}', S3, 1, 'within-state − pooled decoder', '')
    strip(ax[i, 3], f'b_lr_{t}', S3, 1, "state effect log(d′ high / d′ low)", '')
strip(ax[0, 4], 'b_inter', S3, 1, 'A3 interaction\nstate effect TF − direction (log)', '')
for j, t in enumerate(('dir', 'tf')):
    v = R[f'b_G_{t}'].values
    ax[1, 4].scatter(np.full(nm, j) + jit.uniform(-.12, .12, nm), v, s=9, color=COL['real'], alpha=.8, lw=0)
    ax[1, 4].plot([j - .28, j + .28], [np.median(v)] * 2, color='k', lw=1.6)
ax[1, 4].axhline(0, color='k', lw=.5, ls=':'); ax[1, 4].set_xticks([0, 1]); ax[1, 4].set_xticklabels(['direction', 'TF'])
ax[1, 4].set_title('gain-only decoder d′ (real)', fontsize=8); ax[1, 4].grid(axis='y', color='#eeeeee', lw=.5)
fig.suptitle('Decoding from raw V1 responses, time-blocked train/test, matched training size (exploratory)', fontsize=9)
fig.tight_layout(); fig.savefig(f'{OUT}/{PRE}fig_state_decoding.png', dpi=200); plt.close(fig)
print('figures saved')

# ------------------------------------------------------------------ POST HOC (after the frozen run; not part of the primary family)
pfiles = sorted(glob.glob(f'{OUT}/posthoc_*.json'))
if pfiles and not PRE:
    hr = []
    for f in pfiles:
        o = json.load(open(f)); sid = o['session']
        r = dict(session=sid, src='real', **dec_stats(o['real_tb'], 'tb_'), enc_dir=o['enc_dir']['dR2'], enc_tf=o['enc_tf']['dR2'],
                 tb_overlap_time=o['tb_overlap_time'], tb_overlap_state=o['tb_overlap_state'], lam_inf=o['corr_lam_inf_frac'])
        C = o['corr']
        r.update(I_ratio_int_mix=C['subINT']['I_end'] / C['subMIX']['I_end'], I10_ratio_int_mix=C['subINT']['I10'] / C['subMIX']['I10'],
                 dq_int_mix=(C['subINT']['q'] - C['subMIX']['q']) * 1e3, I_ratio_mix_sub10=C['subMIX']['I_end'] / C['sub10']['I_end'],
                 dq_mix_sub10=(C['subMIX']['q'] - C['sub10']['q']) * 1e3, I_ratio_int_sh=C['subINT_sh']['I_end'] / C['subMIX_sh']['I_end'],
                 I_ratio_mixsh_orig=C['subMIX_sh']['I_end'] / C['orig']['I_end'], I_ratio_int_orig=C['subINT']['I_end'] / C['orig']['I_end'],
                 q_orig=C['orig']['q'] * 1e3, q_subMIX=C['subMIX']['q'] * 1e3, q_subINT=C['subINT']['q'] * 1e3, q_sub10=C['sub10']['q'] * 1e3)
        hr.append(r)
        for sc in ('base', 'pc10'):
            reps = [dec_stats(x, 'tb_') for x in o['sim_tb'][sc]]
            hr.append(dict(session=sid, src=sc, **{k: float(np.mean([x[k] for x in reps])) for k in reps[0]}))
    H = pd.DataFrame(hr); H.to_csv(f'{OUT}/posthoc_per_mouse.csv', index=False)
    HP = {s: H[H.src == s].set_index('session').sort_index() for s in ('real', 'base', 'pc10')}
    hl = ['| post hoc | real median [95% CI] | gain-only sim | real − sim [95% CI] | real>sim | p real vs sim | pc1.0 | p pc1.0 vs sim |', '|---|---|---|---|---|---|---|---|']
    for k, lab in [('tb_gap_dir', 'time-balanced split: gap, direction'), ('tb_gap_tf', 'time-balanced split: gap, TF'),
                   ('tb_SAP_dir', 'time-balanced: state-aware − pooled, direction'), ('tb_SAP_tf', 'time-balanced: state-aware − pooled, TF'),
                   ('tb_WP_dir', 'time-balanced: within − pooled, direction'), ('tb_WP_tf', 'time-balanced: within − pooled, TF'),
                   ('tb_lr_dir', 'time-balanced: state effect, direction'), ('tb_lr_tf', 'time-balanced: state effect, TF'),
                   ('tb_inter', 'time-balanced: interaction TF − direction')]:
        re, ba, pc = HP['real'][k], HP['base'][k], HP['pc10'][k]; d = re - ba
        hl.append(f'| {lab} | {fmt(re.median())} {fmt(boot_ci(re))} | {fmt(ba.median())} | {fmt(d.median())} {fmt(boot_ci(d))} | '
                  f'{int((d > 0).sum())}/{len(d)} | {fmt(wil(d), 4)} | {fmt(pc.median())} | {fmt(wil(pc - ba), 4)} |')
    R_ = HP['real']
    hl += ['', '| post hoc (real only) | median [95% CI] | p vs null | mice > null |', '|---|---|---|---|']
    for k, lab, null, sc in [('enc_dir', 'ΔR² x100, direction harmonics only', 0, 100), ('enc_tf', 'ΔR² x100, TF contrasts only', 0, 100),
                             ('I_ratio_int_mix', 'I(N) INT-subtraction / MIX-subtraction', 1, 1), ('I10_ratio_int_mix', 'I(10) INT / MIX subtraction', 1, 1),
                             ('dq_int_mix', 'q(INT-sub) − q(MIX-sub) (x10⁻³)', 0, 1), ('I_ratio_int_sh', 'shuffled g: I(N) INT / MIX subtraction', 1, 1),
                             ('I_ratio_mixsh_orig', 'shuffled g: I(N) MIX-sub / original', 1, 1), ('I_ratio_mix_sub10', 'I(N) MIX-sub / published sub10', 1, 1),
                             ('dq_mix_sub10', 'q(MIX-sub) − q(sub10) (x10⁻³)', 0, 1), ('I_ratio_int_orig', 'I(N) INT-sub / original', 1, 1),
                             ('q_orig', 'q original (x10⁻³)', None, 1), ('q_sub10', 'q sub10', None, 1), ('q_subMIX', 'q MIX-sub', None, 1), ('q_subINT', 'q INT-sub', None, 1)]:
        v = R_[k] * sc
        hl.append(f'| {lab} | {fmt(v.median(), 4)} {fmt(boot_ci(v), 4)} | {fmt(wil(v - null), 4) if null is not None else ""} | '
                  f'{int((v > null).sum()) if null is not None else ""}/{len(v)} |')
    hl += ['', f"time-balanced split: overlap with early/late split {R_.tb_overlap_time.median():.3f}, with original state split {R_.tb_overlap_state.median():.3f}; "
           f"INT λ=∞ chosen in {R_.lam_inf.median():.2f} of folds (median)"]
    open(f'{OUT}/posthoc_table_state.md', 'w').write('\n'.join(hl) + '\n')
    print('\n'.join(hl))
    fig, ax = plt.subplots(1, 3, figsize=(10, 3.2), gridspec_kw=dict(width_ratios=[4, 4, 3]))
    PSAV = P
    P = HP
    strip(ax[0], 'tb_gap_dir', ['real', 'base', 'pc10'], 1, 'A  time-balanced state split\nwithin − cross-state d′, direction', 'Δd′ (decision value)')
    strip(ax[1], 'tb_gap_tf', ['real', 'base', 'pc10'], 1, 'B  time-balanced state split\nwithin − cross-state d′, TF', '')
    P = PSAV
    for j, (k, lab) in enumerate([('I_ratio_int_mix', 'real ĝ'), ('I_ratio_int_sh', 'ĝ shuffled\nwithin condition')]):
        v = (R_[k].values - 1) * 100
        ax[2].scatter(np.full(len(v), j) + jit.uniform(-.12, .12, len(v)), v, s=9, color=COL['real'] if j == 0 else COL['base'], alpha=.8, lw=0)
        ax[2].plot([j - .28, j + .28], [np.median(v)] * 2, color='k', lw=1.6)
    ax[2].axhline(0, color='k', lw=.5, ls=':'); ax[2].set_xticks([0, 1]); ax[2].set_xticklabels(['real ĝ', 'ĝ shuffled\nwithin condition'])
    ax[2].set_ylabel('% change in I(N)'); ax[2].grid(axis='y', color='#eeeeee', lw=.5); ax[2].set_axisbelow(True)
    ax[2].set_title('C  subtracting the extra terms:\nI(N), INT- vs MIX-based subtraction', fontsize=8)
    fig.suptitle('Post hoc checks (after the frozen analysis)', fontsize=9)
    fig.tight_layout(); fig.savefig(f'{OUT}/fig_state_posthoc.png', dpi=200); plt.close(fig)
