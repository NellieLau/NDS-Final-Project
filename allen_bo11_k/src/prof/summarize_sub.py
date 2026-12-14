"""Compare gain corrections against known ground truth (sim_mk + sim_sub, identical reps) and on real V1 (sub_real).
Part 1 (simulation) is run before any real-data saturation of the new method. Usage: python -I summarize_sub.py [sim|real]"""
import sys, json, glob
import numpy as np, pandas as pd
from scipy.stats import wilcoxon
K = 1e3
SESS = open('results/exp_factors/v1_sessions.txt').read().split()
rng = np.random.default_rng(4)
wp = lambda x: wilcoxon(x).pvalue if np.any(np.asarray(x) != 0) else 1.0


def boot_med(x, n=5000):
    x = np.asarray(x); return np.percentile([np.median(rng.choice(x, len(x))) for _ in range(n)], [2.5, 97.5])


A = {s: json.load(open(f'results/prof/mk/sim_mk_{s}.json')) for s in SESS}
B = {s: json.load(open(f'results/prof/mk/sim_sub_{s}.json')) for s in SESS}
C2 = {s: json.load(open(f'results/prof/mk/sim_sub2_{s}.json')) for s in SESS}
for s in SESS:
    assert np.allclose(C2[s]['q']['truth'], A[s]['q']['truth'])
for s in SESS:
    assert np.allclose(A[s]['q']['truth'], B[s]['q']['truth']) and np.allclose(A[s]['q']['P_truth'], B[s]['q']['P_truth'])


def met(nm):
    src = C2 if nm in C2[SESS[0]]['q'] else (B if nm in B[SESS[0]]['q'] else A)
    ref = 'P_truth' if nm.startswith('P_') else 'truth'
    rows = []
    for s in SESS:
        qe = np.array(src[s]['q'][nm]) - np.array(src[s]['q'][ref]); e = pd.DataFrame(src[s]['err'][nm])
        dg = (C2 if nm in C2[SESS[0]]['diag'] else B)[s]['diag'].get(nm, {})
        rows.append(dict(q=np.median(src[s]['q'][nm]) * K, qerr=np.median(qe) * K, aqerr=np.median(np.abs(qe)) * K,
                         bias=e.bias.median(), rms=e.rms.median(), end=e.end.median(),
                         sig=dg.get('signal_err', np.nan), vr=dg.get('var_ratio', np.nan)))
    return pd.DataFrame(rows, index=SESS)


L = []
if len(sys.argv) < 2 or sys.argv[1] == 'sim':
    al = pd.DataFrame([dict(**B[s]['alpha']) for s in SESS], index=SESS)
    ar = json.load(open('results/prof/mk/alpha_real.json'))
    al['real'] = [ar[s]['alpha'] for s in SESS]; al['null'] = [ar[s]['alpha_null'] for s in SESS]
    # per-mouse calibrated exponent: piecewise-linear map of sim alpha (G -> 0, P -> 1, M -> 2) applied to real alpha
    cal = [np.interp(r, [g, p, m], [0, 1, 2], left=np.nan, right=np.nan) if g < p < m else np.nan
           for r, g, p, m in zip(al.real, al.G, al.P, al.M)]
    L.append('NOISE-GAIN SCALING (variance ~ G^a; estimator calibrated in matched sims with known a)')
    L.append(f'  sim estimate: additive (a=0) {al.G.median():.2f}, Poisson-like (a=1) {al.P.median():.2f}, '
             f'fully multiplicative (a=2) {al.M.median():.2f}')
    L.append(f'  real V1: {al.real.median():.2f} [IQR {al.real.quantile(.25):.2f}, {al.real.quantile(.75):.2f}]; g_hat shuffled '
             f'{al.null.median():.2f}; calibrated a = {np.nanmedian(cal):.2f} [IQR {np.nanpercentile(cal, 25):.2f}, '
             f'{np.nanpercentile(cal, 75):.2f}] ({np.sum(np.isfinite(cal))}/30 mice in calibration range)')
    L.append(f'  real > sim Poisson in {(al.real > al.P).sum()}/30, real < sim multiplicative in {(al.real < al.M).sum()}/30')
    blocks = [('GAUSSIAN additive private noise (a=0)', ['truth', 'uncorr', 'div_true', 'reg_true', 'mko_true', 'mkf_true', 'subo_true',
               'subf_true', 'div_noisy', 'reg_noisy', 'mkf_noisy', 'subf_noisy', 'mixf_noisy', 'freef_noisy', 'div_cross',
               'reg_cross', 'mkf_cross', 'subf_cross', 'nogain_div_noisy', 'nogain_reg_noisy', 'nogain_mkf_noisy',
               'nogain_subf_noisy', 'nogain_mixf_noisy']),
              ('POISSON-like private noise (a=1)', ['P_truth', 'P_uncorr', 'P_div_true', 'P_reg_true', 'P_mko_true', 'P_mkf_true',
               'P_subo_true', 'P_subf_true', 'P_div_noisy', 'P_reg_noisy', 'P_mkf_noisy', 'P_subf_noisy', 'P_nogain_div_noisy',
               'P_nogain_reg_noisy', 'P_nogain_mkf_noisy', 'P_nogain_subf_noisy']),
              ('FULLY MULTIPLICATIVE noise Y = G(mu + eta) (a=2; division is exact here)', ['M_uncorr', 'M_div_true', 'M_mko_true',
               'M_subo_true', 'M_div_noisy', 'M_reg_noisy', 'M_mkf_noisy', 'M_subf_noisy'])]
    L.append('\nSIMULATION: medians across 30 matched mice (20 reps each); errors vs the paired gain-free truth, n >= 10;'
             ' signal = |f\'-f\'_truth|/|f\'_truth|; var = median per-neuron noise variance / truth')
    for title, names in blocks:
        L.append(f'\n  {title}')
        L.append('    condition              q(e-3)  q-truth |q-truth|  curve bias  curve rms  I(N) err  signal   var')
        for nm in names:
            m = met(nm)
            L.append(f'    {nm:21s} {m.q.median():7.2f} {m.qerr.median():+7.2f} {m.aqerr.median():8.2f}   {100 * m.bias.median():+7.1f}%  '
                     f'{100 * m.rms.median():7.1f}%  {100 * m.end.median():+7.1f}%  {m.sig.median():6.3f}  {m.vr.median():5.3f}')
    L.append('\n  IMPROVED ESTIMATION (10-fold cross-fitting; eb = empirical-Bayes shrinkage of k_i)')
    L.append('    condition              q(e-3)  q-truth |q-truth|  curve bias  curve rms  I(N) err  signal   var')
    for nm in ['sub10_true', 'sub10eb_true', 'div10eb_true', 'sub10_noisy', 'sub10eb_noisy', 'div10eb_noisy', 'sub10eb_cross',
               'div10eb_cross', 'nogain_sub10eb_noisy', 'nogain_div10eb_noisy', 'P_sub10eb_true', 'P_div10eb_true', 'P_sub10_noisy',
               'P_sub10eb_noisy', 'P_div10eb_noisy', 'P_nogain_sub10eb_noisy', 'M_sub10eb_noisy', 'M_div10eb_noisy']:
        m = met(nm)
        L.append(f'    {nm:21s} {m.q.median():7.2f} {m.qerr.median():+7.2f} {m.aqerr.median():8.2f}   {100 * m.bias.median():+7.1f}%  '
                 f'{100 * m.rms.median():7.1f}%  {100 * m.end.median():+7.1f}%  {m.sig.median():6.3f}  {m.vr.median():5.3f}')
    L.append('\n  PAIRED across mice: improved subtraction (sub10eb) vs each method (negative = sub10eb closer to truth)')
    for pre, gq in (('', 'noisy'), ('', 'true'), ('', 'cross'), ('P_', 'noisy'), ('P_', 'true'), ('M_', 'noisy')):
        for other in ('div', 'reg', 'mkf', 'div10eb', 'subf'):
            a_, b_ = f'{pre}sub10eb_{gq}', f'{pre}{other}_{gq}'
            try:
                ma, mb = met(a_), met(b_)
            except KeyError:
                continue
            parts = []
            for col, lab in (('rms', 'curve rms'), ('end', '|I(N)|'), ('aqerr', '|q err|')):
                x = np.abs(ma[col]) - np.abs(mb[col])
                parts.append(f'{lab} {np.median(x):+.3f} ({(x < 0).sum()}/30, p {wp(x):.1g})')
            L.append(f'    {a_:16s} vs {b_:15s} ' + '; '.join(parts))
    for nm in ('nogain_sub10eb_noisy', 'P_nogain_sub10eb_noisy', 'nogain_div10eb_noisy'):
        x = met(nm); lo, hi = boot_med(x.qerr)
        L.append(f'  no-gain control {nm}: dq {x.qerr.median():+.3f}e-3 [{lo:+.3f}, {hi:+.3f}], curve bias {100 * x.bias.median():+.2f}%, '
                 f'I(N) {100 * x.end.median():+.2f}%, var ratio {x.vr.median():.3f}')
    L.append('\n  PAIRED across mice, fitted subtraction vs each method (negative = subtraction closer to truth)')
    for pre, gq in (('', 'noisy'), ('', 'true'), ('', 'cross'), ('P_', 'noisy'), ('P_', 'true'), ('M_', 'noisy')):
        for other in ('div', 'reg', 'mkf'):
            a_, b_ = f'{pre}subf_{gq}', f'{pre}{other}_{gq}'
            try:
                ma, mb = met(a_), met(b_)
            except KeyError:
                continue
            parts = []
            for col, lab in (('rms', 'curve rms'), ('end', '|I(N)|'), ('aqerr', '|q err|')):
                x = np.abs(ma[col]) - np.abs(mb[col])
                parts.append(f'{lab} {np.median(x):+.3f} ({(x < 0).sum()}/30, p {wp(x):.1g})')
            L.append(f'    {a_:14s} vs {b_:14s} ' + '; '.join(parts))
    for nm in ('nogain_subf_noisy', 'P_nogain_subf_noisy', 'nogain_mixf_noisy'):
        x = met(nm); lo, hi = boot_med(x.qerr)
        L.append(f'  no-gain control {nm}: dq {x.qerr.median():+.3f}e-3 [{lo:+.3f}, {hi:+.3f}], curve bias {100 * x.bias.median():+.2f}%, '
                 f'I(N) {100 * x.end.median():+.2f}%, var ratio {x.vr.median():.3f}')
    txt = '\n'.join(L); open('results/prof/sub_sim_summary.txt', 'w').write(txt); print(txt)

if len(sys.argv) < 2 or sys.argv[1] == 'real':
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    R = {s: json.load(open(f'results/prof/mk/sub_real_{s}.json')) for s in SESS}
    MS = ['orig', 'div', 'reg', 'mk', 'sub2', 'sub10', 'sub10eb', 'div10eb']
    df = pd.DataFrame([{**{f'q_{a}': R[s]['q'][a] * K for a in MS}, **{f'sig_{a}': R[s]['signal_err'][a] for a in MS},
                        **{f'var_{a}': R[s]['var_ratio'][a] for a in MS},
                        **{f'shq_{a}': np.median(R[s]['shuf'][a]['q']) * K for a in MS[1:]},
                        **{f'shI_{a}': np.median(R[s]['shuf'][a]['I_end']) / R[s]['I_end']['orig'] - 1 for a in MS[1:]},
                        **{f'shI10_{a}': np.median(R[s]['shuf'][a]['I10']) / R[s]['curves']['orig'][9] - 1 for a in MS[1:]},
                        'sd_fold': np.std(R[s]['q_folds_sub10eb']) * K, 'q_foldmed': np.median(R[s]['q_folds_sub10eb']) * K,
                        'N': R[s]['N']} for s in SESS], index=SESS)
    df.to_csv('results/prof/sub_real_per_mouse.csv')
    L = [f'REAL V1, {len(SESS)} mice; identical Plan C inputs, 400 orderings, q fit (orig/div/reg verified = Plan C reproduction)',
         '  method   median q  IQR            dq vs orig [95% CI]       lower  Wilcoxon p   signal change  var ratio']
    for a in MS:
        x = df[f'q_{a}'] - df.q_orig
        lo, hi = boot_med(x) if a != 'orig' else (0, 0)
        L.append(f'  {a:8s} {df[f"q_{a}"].median():7.3f}  [{df[f"q_{a}"].quantile(.25):5.2f}, {df[f"q_{a}"].quantile(.75):5.2f}]   '
                 f'{x.median():+.3f} [{lo:+.2f}, {hi:+.2f}]   {(x < 0).sum():2d}/30   {wp(x) if a != "orig" else 1:.2g}      '
                 f'{df[f"sig_{a}"].median():.4f}        {df[f"var_{a}"].median():.3f}')
    L.append('  paired, improved subtraction (sub10eb) vs:')
    for b in ['mk', 'div', 'reg', 'sub2', 'sub10', 'div10eb']:
        x = df.q_sub10eb - df[f'q_{b}']; lo, hi = boot_med(x)
        L.append(f'    {b:8s} dq {x.median():+.3f} [{lo:+.2f}, {hi:+.2f}]  sub10eb lower in {(x < 0).sum()}/30  p {wp(x):.2g}')
    x = df.q_foldmed - df.q_orig
    L.append(f'  sub10eb median over 10 fold seeds: dq {x.median():+.3f} [{boot_med(x)[0]:+.2f}, {boot_med(x)[1]:+.2f}], lower {(x < 0).sum()}/30; '
             f'fold-to-fold SD of q {df.sd_fold.median():.3f}e-3')
    L.append('  SHUFFLED-g CONTROL (g_hat permuted within condition, 3 shuffles; any change from orig is artifact):')
    for a in MS[1:]:
        x = df[f'shq_{a}'] - df.q_orig
        L.append(f'    {a:8s} dq {x.median():+.3f} [{boot_med(x)[0]:+.2f}, {boot_med(x)[1]:+.2f}]  I(n=10) {100 * df[f"shI10_{a}"].median():+.1f}%  '
                 f'I(N) {100 * df[f"shI_{a}"].median():+.1f}%  (I(N) up in {(df[f"shI_{a}"] > 0).sum()}/30)')
    L.append('  information change vs orig (median across mice; mice with increase):')
    for a in ['div', 'reg', 'mk', 'sub10eb', 'div10eb']:
        rows = []
        for s in SESS:
            o, c = np.array(R[s]['curves']['orig']), np.array(R[s]['curves'][a])
            rows.append({n: c[n - 1] / o[n - 1] - 1 for n in (10, 20, 35)} | {'N': c[-1] / o[-1] - 1})
        t = pd.DataFrame(rows)
        L.append(f'    {a:8s} ' + '  '.join(f'n={c}: {100 * t[c].median():+.1f}% ({(t[c] > 0).sum()}/30)' for c in t))
    # simulation-calibrated expectation for the chosen method
    gain = met('truth').q - met('uncorr').q
    for nm, lab in (('sub10eb_noisy', 'Gaussian'), ('P_sub10eb_noisy', 'Poisson'), ('M_sub10eb_noisy', 'mult'), ('sub10eb_cross', 'cross')):
        m = met(nm); unc = met('P_uncorr' if nm.startswith('P_') else ('M_uncorr' if nm.startswith('M_') else 'uncorr'))
        L.append(f'  sim {lab:8s}: sub10eb recovers {100 * np.median((m.q - unc.q) / (met("P_truth" if nm.startswith("P_") else "truth").q - unc.q)):.0f}% '
                 f'of the gain-induced q change (q error {m.qerr.median():+.2f}e-3)')
    txt = '\n'.join(L); open('results/prof/sub_real_summary.txt', 'w').write(txt); print(txt)

    # ------------------------------------------------------------ figure
    col = dict(uncorr='#8a8a8a', div='#1f5fbf', reg='#c2410c', mk='#7b3fa0', sub10eb='#2e7d32', orig='#8a8a8a')
    lab = dict(uncorr='uncorrected', div='uniform division', reg='regression', mk='neuron-specific division',
               sub10eb='stimulus-dependent subtraction (10-fold)', orig='original')

    def med_curve(get, ref):
        A_ = np.full((30, 115), np.nan)
        for i, s in enumerate(SESS):
            c, o = np.array(get(s)), np.array(ref(s)); A_[i, :len(c)] = c / o
        ok = np.sum(np.isfinite(A_), 0) >= 15
        return np.arange(1, 116)[ok], np.nanmedian(A_, 0)[ok]

    def sim_curve(s, nm):
        for src in (C2, B, A):
            if nm in src[s]['curves']:
                return src[s]['curves'][nm]

    fig, ax = plt.subplots(1, 4, figsize=(18, 4.1))
    for nm, key in (('uncorr', 'P_uncorr'), ('div', 'P_div_noisy'), ('reg', 'P_reg_noisy'), ('mk', 'P_mkf_noisy'), ('sub10eb', 'P_sub10eb_noisy')):
        n, r = med_curve(lambda s: sim_curve(s, key), lambda s: sim_curve(s, 'P_truth'))
        ax[0].plot(n, 100 * (r - 1), color=col[nm], lw=1.8, label=lab[nm])
    n, r = med_curve(lambda s: sim_curve(s, 'P_nogain_sub10eb_noisy'), lambda s: sim_curve(s, 'P_truth'))
    ax[0].plot(n, 100 * (r - 1), ':', color=col['sub10eb'], lw=1.6, label='subtraction on gain-free data')
    ax[0].axhline(0, color='k', lw=.6)
    ax[0].set(xlabel='neurons n', ylabel='I(n) error vs gain-free truth (%)', title='A  sim, Poisson-like noise, noisy ĝ')
    ax[0].legend(frameon=False, fontsize=7.2, loc='lower left')
    scen = [('Gaussian', '', 'noisy'), ('Poisson-like', 'P_', 'noisy'), ('fully mult.', 'M_', 'noisy'), ('cross-area ĝ', '', 'cross')]
    meths = [('div', 'div'), ('mk', 'mkf'), ('sub10eb', 'sub10eb')]
    for j, (nm, key) in enumerate(meths):
        vals = [abs(met(f'{pre}{key}_{gq}').end.median()) * 100 for _, pre, gq in scen]
        ax[1].bar(np.arange(4) + (j - 1) * 0.26, vals, 0.24, color=col[nm], label=lab[nm])
    ax[1].set_xticks(range(4), [s_[0] for s_ in scen])
    ax[1].set(ylabel='|I(N) error| vs truth (%)', title='B  sim: error at largest N by noise model')
    ax[1].legend(frameon=False, fontsize=7.5)
    for a in ('div', 'reg', 'mk', 'sub10eb'):
        n, r = med_curve(lambda s: R[s]['curves'][a], lambda s: R[s]['curves']['orig'])
        ax[2].plot(n, 100 * (r - 1), color=col[a], lw=1.8, label=lab[a])
    ax[2].axhline(0, color='k', lw=.6)
    ax[2].set(xlabel='neurons n', ylabel='I(n) change vs original (%)', title='C  real V1: information change (median, 30 mice)')
    ax[2].legend(frameon=False, fontsize=7.5)
    order = ['orig', 'div', 'reg', 'mk', 'sub10eb']
    for j, a in enumerate(order):
        ax[3].scatter(np.full(30, j) + rng.uniform(-.08, .08, 30), df[f'q_{a}'], s=11, color=col[a], alpha=.8)
        ax[3].plot([j - .25, j + .25], [df[f'q_{a}'].median()] * 2, color='k', lw=2)
    for _, r_ in df.iterrows():
        ax[3].plot(range(5), [r_[f'q_{a}'] for a in order], color='#c8c8c8', lw=.5, zorder=0)
    ax[3].set_xticks(range(5), ['original', 'uniform\ndivision', 'regression', 'neuron-spec.\ndivision', 'subtraction\n(10-fold)'], fontsize=8)
    ax[3].set_ylim(-8, 12)
    ax[3].set(ylabel='q = 1/n½ (×10⁻³)', title='D  real V1: q per mouse (1 mouse >12 not shown)')
    for a_ in ax:
        a_.spines[['top', 'right']].set_visible(False)
    fig.tight_layout(); fig.savefig('results/prof/fig_sub.png', dpi=150)
