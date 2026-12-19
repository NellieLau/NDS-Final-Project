"""A (methods + validation) and F (gain model, SQ2, SQ2b) figures for the plan pages, matplotlib only.
Usage: .venv/bin/python -I src/nds/site/make_ana_figs.py [out_dir=docs/site/figs]
Writes <name>.png (300 dpi), <name>.svg, <name>.pdf and ana_numbers.json (every number quoted on the page).
Inputs (read-only):
  Nellie repo allen_bo11_k/results/prof/mk/{sim_mk,sim_sub,sim_sub2,sub_real}_<sid>.json   (simulation + real V1, Plan C)
  allen_bo11_k/results/prof/gainmodel_per_mouse.csv, gainmodel/gm_<sid>.json            (gain-model comparison)
  src/nds/site/main_data.json ['three']['fan']                                          (signal-axis fan, src/mech/fan.py)
Method keys (identical Plan C inputs in every file):
  reg   = 2-fold cross-fitted OLS of within-condition residuals on g_hat centred within condition (cv_ols_remove)
  div   = r / g_hat (no fitted parameters)
  nsdiv = r / max(1 + k_i (g_hat - mean g_train), 0.5), k_i 10-fold cross-fitted + EB shrinkage  ('div10eb')
  sub   = r - k_i mu_tr,i(s) (g_hat - gbar_s), same k_i and folds                               ('sub10eb')
"""
import json, os, sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'docs/site/figs'); OUT.mkdir(parents=True, exist_ok=True)
ROOT = HERE.parents[2]
NR = ROOT / 'results/prof' if (ROOT / 'results/prof').exists() else Path('/scratch/qt2113/nellie_repo/allen_bo11_k/results/prof')
SIDS = sorted(p.stem.split('_')[-1] for p in (NR / 'mk').glob('sub_real_*.json'))
NUM = {}

INK, MU, LINE = '#15222b', '#56666f', '#d3dcdf'
MC = {'orig': '#7f7f7f', 'reg': '#e07b00', 'div': '#1f6fd1', 'nsdiv': '#7b3fb5', 'sub': '#2e8b3a', 'truth': '#111111'}
ML = {'orig': 'original', 'uncorr': 'uncorrected', 'reg': 'regression', 'div': 'uniform ÷', 'nsdiv': 'neuron-specific ÷',
      'sub': 'stim.-dep. subtraction', 'truth': 'gain-free truth'}
SA, SB = '#c2185b', '#00838f'          # stimulus A / B (mechanism figure only)
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11, 'axes.titleweight': 'bold', 'axes.titlelocation': 'left',
    'axes.labelsize': 10, 'axes.labelcolor': INK, 'axes.edgecolor': MU, 'xtick.color': INK, 'ytick.color': INK,
    'axes.spines.top': False, 'axes.spines.right': False, 'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': LINE,
    'grid.linewidth': 0.7, 'legend.frameon': False, 'figure.facecolor': 'white', 'savefig.facecolor': 'white',
    'mathtext.fontset': 'dejavusans', 'svg.fonttype': 'none', 'lines.solid_capstyle': 'round'})


def save(fig, name, close=True):
    exts = (('png', dict(dpi=300)), ('svg', {}), ('pdf', {}))     # SVG/PDF requested by the author for the Typst paper
    for ext, kw in exts:
        fig.savefig(OUT / f'{name}.{ext}', bbox_inches='tight', pad_inches=0.06, **kw)
    if close:
        plt.close(fig)
    print('wrote', name)


def panel(ax, letter, title, dx=-40):
    """academic panel title (regular weight) with a separate bold lowercase letter"""
    ax.set_title(title, loc='left', fontsize=11, fontweight='normal', pad=8)
    if letter:
        ax.annotate(letter, xy=(0, 1), xycoords='axes fraction', xytext=(dx, 8), textcoords='offset points',
                    fontsize=13, fontweight='bold', va='bottom', ha='left')


def jl(p):
    return json.loads(Path(p).read_text())


def iqr(v):
    return np.percentile(v, [25, 50, 75])


def jit(n, w=0.16):
    return (((np.arange(n) * 37) % 11) / 10 - 0.5) * 2 * w


# =============================================================== A · mechanism (synthetic)
def mechanism():
    rng = np.random.default_rng(7)
    n = 160
    mu = {0: np.array([3.3, 1.35]), 1: np.array([1.45, 3.1])}
    k = np.array([1.45, 0.6])                       # heterogeneous gain sensitivity
    s = np.repeat([0, 1], n)
    g = np.clip(1 + 0.22 * rng.standard_normal(2 * n), 0.45, None)
    eta = 0.16 * rng.standard_normal((2 * n, 2))
    M = np.stack([mu[x] for x in s])
    r = (1 + np.outer(g - 1, k)) * M + eta
    truth = M + eta
    gs = np.array([g[s == x].mean() for x in s])      # condition mean of g (gbar_s)

    def fit_k(Y):                                    # mkcorr.fit_k
        num = np.zeros(2); den = np.zeros(2)
        for x in (0, 1):
            ix = s == x; m_ = Y[ix].mean(0); gg = g[ix] - g[ix].mean()
            num += ((Y[ix] - m_) * (m_[None] * gg[:, None])).sum(0); den += m_ ** 2 * (gg @ gg)
        return num / den

    kh = fit_k(r)
    R = r - np.stack([r[s == x].mean(0) for x in s]); dg = g - gs
    beta = R.T @ dg / (dg @ dg)                      # cv_ols_remove without the folds (illustration)
    muh = np.stack([r[s == x].mean(0) for x in s])
    meth = {
        'raw': lambda Y: Y,
        'reg': lambda Y: Y - np.outer(dg, beta),
        'div': lambda Y: Y / g[:, None],
        'nsdiv': lambda Y: Y / np.maximum(1 + np.outer(g - g.mean(), kh), 0.5),
        'sub': lambda Y: Y - (k_ := kh)[None] * muh * dg[:, None],
    }

    def stats(Z):
        m0, m1 = Z[s == 0].mean(0), Z[s == 1].mean(0)
        S = 0.5 * (np.cov(Z[s == 0].T) + np.cov(Z[s == 1].T)); d = m1 - m0; u = d / np.linalg.norm(d)
        return dict(d2=float(d @ np.linalg.solve(S, d)), spar=float(u @ S @ u), m=(m0, m1), C=(np.cov(Z[s == 0].T), np.cov(Z[s == 1].T)))

    T = stats(truth)
    info = {}
    titles = {'raw': ('Raw responses', r'$r_{ti}=[1+k_i(g_t-1)]\,\mu_{s,i}+\eta_{ti}$'),
              'reg': ('Additive regression', r'$r_{ti}-\hat\beta_i\,(\hat g_t-\bar g_s)$'),
              'div': ('Uniform division', r'$r_{ti}\,/\,\hat g_t$'),
              'nsdiv': ('Neuron-specific division', r'$r_{ti}\,/\,\max[1+\hat k_i(\hat g_t-\bar g),\,0.5]$'),
              'sub': ('Stimulus-dependent subtraction', r'$r_{ti}-\hat k_i\,\hat\mu_{s,i}\,(\hat g_t-\bar g_s)$')}
    notes = {'raw': 'gain stretches each stimulus\nalong its own direction $k\\odot\\mu_s$',
             'reg': 'one fixed vector $\\hat\\beta$ for both stimuli:\nshared stretch removed, the\nstimulus-specific part stays on $\\Delta\\mu$',
             'div': 'assumes $k_i=1$: with $k_1\\neq k_2$ part\nof the gain stays; private noise\nis divided by $\\hat g$ too',
             'nsdiv': 'uses each neuron\'s $\\hat k_i$: gain removed;\nprivate noise still rescaled\nby the denominator',
             'sub': 'removes $\\hat k_i\\,\\hat\\mu_{s,i}$ per stimulus:\ngain removed, private noise\nuntouched (needs label $s$)'}
    fig = plt.figure(figsize=(16.5, 5.4))
    gsp = fig.add_gridspec(2, 5, height_ratios=[1, 0.30], hspace=0.08, wspace=0.18)
    for j, key in enumerate(['raw', 'reg', 'div', 'nsdiv', 'sub']):
        ax = fig.add_subplot(gsp[0, j]); ax.grid(False)
        Z = meth[key](r); St = stats(Z)
        Zp = meth[key](r) - meth[key](M * (1 + np.outer(g - 1, k)))   # private part after the operation
        pn = float(np.sqrt((Zp ** 2).mean() / (eta ** 2).mean()))
        info[key] = dict(d2_rel=St['d2'] / T['d2'], spar_rel=St['spar'] / T['spar'], private=pn)
        for x, c in ((0, SA), (1, SB)):
            ax.scatter(Z[s == x, 0], Z[s == x, 1], s=6, color=c, alpha=.45, lw=0, zorder=2)
            for C, m_, ls, ec in ((T['C'][x], St['m'][x], (0, (2, 2)), MU), (St['C'][x], St['m'][x], '-', c)):
                w, V = np.linalg.eigh(C); ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
                ax.add_patch(Ellipse(m_, 2 * 2 * np.sqrt(w[1]), 2 * 2 * np.sqrt(w[0]), angle=ang, fill=False, ec=ec, lw=1.6 if ls == '-' else 1.1, ls=ls, zorder=3))
            ax.plot(*St['m'][x], 'o', mfc='white', mec=INK, mew=1.6, ms=6.5, zorder=5)
        m0, m1 = St['m']
        ax.annotate('', xy=m1, xytext=m0, arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.6, shrinkA=5, shrinkB=5), zorder=6)
        mid = (m0 + m1) / 2
        ax.text(mid[0] + 0.12, mid[1] + 0.12, r'$\Delta\mu$', fontsize=11, zorder=6)
        if key == 'raw':
            for x, c in ((0, SA), (1, SB)):
                d = k * mu[x]; d = d / np.linalg.norm(d); p0 = St['m'][x]
                ax.plot([p0[0] - 2.6 * d[0], p0[0] + 2.6 * d[0]], [p0[1] - 2.6 * d[1], p0[1] + 2.6 * d[1]], ls=(0, (5, 4)), color=c, lw=1.2, zorder=1)
        if key == 'reg':
            d = beta / np.linalg.norm(beta)
            ax.plot([mid[0] - 2.4 * d[0], mid[0] + 2.4 * d[0]], [mid[1] - 2.4 * d[1], mid[1] + 2.4 * d[1]], ls=(0, (5, 4)), color=MC['reg'], lw=1.3, zorder=1)
            ax.text(mid[0] + 2.0 * d[0] + 0.1, mid[1] + 2.0 * d[1] - 0.1, r'$\hat\beta$', color=MC['reg'], fontsize=11)
        ax.set_xlim(0, 5); ax.set_ylim(0, 5); ax.set_aspect('equal'); ax.set_xticks([0, 2.5, 5]); ax.set_yticks([0, 2.5, 5])
        ax.set_xlabel('Neuron 1 response'); ax.set_ylabel('Neuron 2 response' if j == 0 else '')
        if j:
            ax.set_yticklabels([])
        ax.set_title(f'{"abcde"[j]}  {titles[key][0]}', fontsize=10.5, color=INK if key == 'raw' else MC[key], pad=22)
        ax.text(0.0, 1.025, titles[key][1], transform=ax.transAxes, ha='left', va='bottom', fontsize=9.3, color=INK)
        tx = fig.add_subplot(gsp[1, j]); tx.axis('off')
        tx.text(0, 1, notes[key], va='top', fontsize=9, color=INK, linespacing=1.35)
        tx.text(0, 0.30, f'noise along $\\Delta\\mu$: ×{info[key]["spar_rel"]:.2f}   $d\'^2$: {100 * info[key]["d2_rel"]:.0f}%\n'
                f'private noise scale: ×{info[key]["private"]:.2f}', va='top', fontsize=9, color=MU, linespacing=1.35)
    hd = [Line2D([], [], ls='', marker='o', ms=5, color=SA), Line2D([], [], ls='', marker='o', ms=5, color=SB),
          Line2D([], [], ls='', marker='o', ms=7, mfc='white', mec=INK, mew=1.6), Line2D([], [], color=INK, lw=1.6, marker='>', ms=5),
          Line2D([], [], color=MU, ls=(0, (2, 2))), Line2D([], [], color=MU, ls=(0, (5, 4)))]
    fig.legend(hd, ['stimulus A trial', 'stimulus B trial', 'mean response vector', r'signal direction $\Delta\mu$ (length = mean difference)',
                    'gain-free truth (2-SD)', r'gain direction $k\odot\mu_s$ (a) / fixed $\hat\beta$ (b)'], loc='lower center', ncol=6,
               bbox_to_anchor=(0.5, 0.0), fontsize=8.8, handlelength=1.8, columnspacing=1.4)
    fig.text(0.125, -0.035, 'Synthetic illustration (2 neurons, 2 stimuli, 160 trials each, seed 7; $k=(1.45, 0.6)$, sd($g$) = 0.22, private sd 0.16; '
             '$\\hat g=g$, parameters fitted in-sample). Not data. Dashed grey ellipses = gain-free truth; solid = 2-SD covariance after the operation. '
             'Numbers are relative to the gain-free truth.', fontsize=8.5, color=MU)
    save(fig, 'A_mechanism')
    NUM['mechanism'] = info


# =============================================================== A · validation (simulation + null controls)
def sim_load():
    S = {}
    for sid in SIDS:
        a, b, c = (jl(NR / 'mk' / f'{f}_{sid}.json') for f in ('sim_mk', 'sim_sub', 'sim_sub2'))
        assert np.allclose(a['q']['truth'], c['q']['truth']) and np.allclose(a['q']['truth'], b['q']['truth'])
        S[sid] = (a, b, c)
    return S


def validation():
    S = sim_load()
    src = {  # condition -> (file index, key) ; 0 sim_mk, 1 sim_sub, 2 sim_sub2
        'truth': (0, 'truth'), 'uncorr': (0, 'uncorr'), 'reg': (0, 'reg_noisy'), 'div': (0, 'div_noisy'), 'nsdiv': (2, 'div10eb_noisy'), 'sub': (2, 'sub10eb_noisy')}
    get = lambda sid, fk, field: S[sid][fk[0]][field][fk[1]]
    fig = plt.figure(figsize=(14.2, 9.0))
    gs = fig.add_gridspec(2, 2, hspace=0.45, wspace=0.42, width_ratios=[1, 1.08])
    # a: information recovery curve
    ax = fig.add_subplot(gs[0, 0])
    nn = np.arange(5, 36)
    out = {}
    ax.axhline(1, color=INK, lw=2)
    for m in ['uncorr', 'reg', 'div', 'nsdiv', 'sub']:
        rat = np.array([np.array(get(sid, src[m], 'curves'))[nn - 1] / np.array(get(sid, src['truth'], 'curves'))[nn - 1] for sid in SIDS])
        med = np.median(rat, 0); lo, hi = np.percentile(rat, [25, 75], 0)
        c = MC['orig'] if m == 'uncorr' else MC[m]
        ax.fill_between(nn, lo, hi, color=c, alpha=.12, lw=0); ax.plot(nn, med, color=c, lw=2.4)
        out[m] = float(med[-1])
        ax.plot([], [], color=c, lw=2.4, label=f'{ML[m]}: {100 * med[-1]:.0f}% at $n=35$')
    ax.legend(loc='lower left', fontsize=8.8, handlelength=1.6)
    ax.text(5.3, 1.012, 'gain-free truth', fontsize=9)
    ax.set_xlim(5, 35); ax.set_ylim(0.55, 1.06); ax.set_xticks([5, 15, 25, 35])
    ax.yaxis.set_major_formatter(lambda v, _: f'{100 * v:.0f}%')
    ax.set_xlabel('neurons $n$'); ax.set_ylabel(r'$I(n)\,/\,I_{\rm truth}(n)$')
    ax.set_title('a  Recovery accuracy: information (closer to 100% = better)', loc='left')
    NUM['sim_curve_n35'] = out
    # b: q recovery
    ax = fig.add_subplot(gs[0, 1])
    keys = ['truth', 'uncorr', 'reg', 'div', 'nsdiv', 'sub']
    Q = {m: np.array([np.mean(get(sid, src[m], 'q')) * 1e3 for sid in SIDS]) for m in keys}
    QE = {}
    qt = np.median(Q['truth']); ax.axhline(qt, color=INK, ls=(0, (2, 3)), lw=1.1)
    for j, m in enumerate(keys):
        c = MC['truth'] if m == 'truth' else (MC['orig'] if m == 'uncorr' else MC[m])
        ax.scatter(j + jit(len(Q[m])), Q[m], s=12, color=c, alpha=.6, lw=0)
        l, md, h = iqr(Q[m]); ax.plot([j - .28, j + .28], [md, md], color=INK, lw=3); ax.plot([j, j], [l, h], color=INK, lw=1.2)
        ae = np.median([np.mean(np.abs(np.array(get(sid, src[m], 'q')) - np.array(get(sid, src['truth'], 'q')))) * 1e3 for sid in SIDS])
        QE[m] = float(ae)
        ax.text(j, 10.0, f'{md:.2f}' + ('' if m == 'truth' else f'\n|err| {ae:.2f}'), ha='center', fontsize=8.6, fontweight='bold', va='bottom' if m == 'truth' else 'center')
    ax.set_xticks(range(len(keys))); ax.set_xticklabels(['truth', 'uncorr.', 'regress.', 'uniform ÷', 'neuron-\nspecific ÷', 'stim.-dep.\nsubtract.'], fontsize=9)
    ax.grid(False, axis='x'); ax.set_ylim(-3, 11.2); ax.set_ylabel(r'$q$ $(\times10^{-3})$ per simulated mouse')
    ax.set_title(r'b  Recovery of $q$ (closer to the dotted truth = better)', loc='left')
    NUM['sim_q'] = {m: float(np.median(Q[m])) for m in keys}; NUM['sim_q_abserr'] = QE
    # c: null controls
    ax = fig.add_subplot(gs[1, 0])
    nul = {'reg': (0, 'nogain_reg_noisy'), 'div': (0, 'nogain_div_noisy'), 'nsdiv': (2, 'nogain_div10eb_noisy'), 'sub': (2, 'nogain_sub10eb_noisy')}
    tru = {sid: np.array(S[sid][0]['q']['truth']) for sid in SIDS}
    A = {m: np.array([np.mean((np.array(get(sid, nul[m], 'q')) - tru[sid])) * 1e3 for sid in SIDS]) for m in nul}
    real = {sid: jl(NR / 'mk' / f'sub_real_{sid}.json') for sid in SIDS}
    rk = {'reg': 'reg', 'div': 'div', 'nsdiv': 'div10eb', 'sub': 'sub10eb'}
    B = {m: np.array([(np.mean(real[sid]['shuf'][rk[m]]['q']) - real[sid]['q']['orig']) * 1e3 for sid in SIDS]) for m in rk}
    ax.axhline(0, color=INK, lw=1)
    for grp, (D, x0) in enumerate(((A, 0), (B, 5))):
        for j, m in enumerate(['reg', 'div', 'nsdiv', 'sub']):
            x = x0 + j
            ax.scatter(x + jit(len(D[m])), D[m], s=12, color=MC[m], alpha=.6, lw=0)
            md = np.median(D[m]); ax.plot([x - .28, x + .28], [md, md], color=INK, lw=3)
            ax.text(x, 10.3, f'{md:+.2f}', ha='center', fontsize=9, fontweight='bold')
    ax.axvline(4, color=LINE, lw=1)
    ax.set_xticks([0, 1, 2, 3, 5, 6, 7, 8]); ax.set_xticklabels(['regr.', 'unif.\n÷', 'neur.-\nsp. ÷', 'subtr.'] * 2, fontsize=8.6); ax.grid(False, axis='x')
    ax.text(1.5, -1.9, 'simulation: data with no gain', ha='center', fontsize=9, color=MU)
    ax.text(6.5, -1.9, 'real V1: $\\hat g$ shuffled in condition', ha='center', fontsize=9, color=MU)
    ax.set_ylim(-2.6, 11); ax.set_ylabel(r'$\Delta q$ when no real gain link $(\times10^{-3})$')
    ax.set_title('c  Null controls: should not change $q$', loc='left')
    NUM['null_sim'] = {m: float(np.median(A[m])) for m in A}; NUM['null_real_shuffle'] = {m: float(np.median(B[m])) for m in B}
    # d: robustness heatmap (I(N) error at the largest N, %)
    ax = fig.add_subplot(gs[1, 1]); ax.grid(False)
    rows = [('Gaussian · true $g$', {'uncorr': (0, 'uncorr'), 'reg': (0, 'reg_true'), 'div': (0, 'div_true'), 'nsdiv': (2, 'div10eb_true'), 'sub': (2, 'sub10eb_true')}),
            (r'Gaussian · measured $\hat g$', {'uncorr': (0, 'uncorr'), 'reg': (0, 'reg_noisy'), 'div': (0, 'div_noisy'), 'nsdiv': (2, 'div10eb_noisy'), 'sub': (2, 'sub10eb_noisy')}),
            (r'Poisson-like · measured $\hat g$', {'uncorr': (0, 'P_uncorr'), 'reg': (0, 'P_reg_noisy'), 'div': (0, 'P_div_noisy'), 'nsdiv': (2, 'P_div10eb_noisy'), 'sub': (2, 'P_sub10eb_noisy')}),
            (r'fully mult. · measured $\hat g$', {'uncorr': (1, 'M_uncorr'), 'reg': (1, 'M_reg_noisy'), 'div': (1, 'M_div_noisy'), 'nsdiv': (2, 'M_div10eb_noisy'), 'sub': (2, 'M_sub10eb_noisy')}),
            (r'Gaussian · cross-area $\hat g$' + '\n(lower reliability)', {'uncorr': (0, 'uncorr'), 'reg': (0, 'reg_cross'), 'div': (0, 'div_cross'), 'nsdiv': (2, 'div10eb_cross'), 'sub': (2, 'sub10eb_cross')})]
    cols = ['uncorr', 'reg', 'div', 'nsdiv', 'sub']
    H = np.array([[np.median([np.mean([e['end'] for e in get(sid, fk[m], 'err')]) for sid in SIDS]) * 100 for m in cols] for _, fk in rows])
    im = ax.imshow(H, cmap='RdBu', norm=TwoSlopeNorm(vcenter=0, vmin=-45, vmax=10), aspect='auto')
    for i in range(H.shape[0]):
        for j in range(H.shape[1]):
            ax.text(j, i, '0%' if abs(H[i, j]) < 0.5 else f'{H[i, j]:+.0f}%', ha='center', va='center', fontsize=9.5, color='white' if abs(H[i, j]) > 25 else INK, fontweight='bold')
    ax.set_xticks(range(5)); ax.set_xticklabels(['uncorr.', 'regress.', 'uniform ÷', 'neuron-\nspecific ÷', 'stim.-dep.\nsubtract.'], fontsize=9)
    for t, m in zip(ax.get_xticklabels(), cols):
        t.set_color(MC['orig'] if m == 'uncorr' else MC[m])
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows], fontsize=9)
    ax.axhline(3.5, color='white', lw=4)
    ax.tick_params(length=0); [sp.set_visible(False) for sp in ax.spines.values()]
    ax.set_title(r'd  Robustness: $I(N)$ error at the largest $N$', loc='left')
    cb = fig.colorbar(im, ax=ax, fraction=0.035, pad=0.03); cb.set_label('error vs gain-free truth', fontsize=8.5); cb.ax.tick_params(labelsize=8)
    NUM['robust'] = {r[0]: dict(zip(cols, map(float, h))) for r, h in zip(rows, H)}
    fig.text(0.07, -0.02, 'Matched simulation (professor\'s design): 30 template mice × 20 repetitions; gain-free truth known. Lines / bars = median over mice; shading, whiskers = IQR. '
             r'Measured $\hat g$ = noise matched to the within-area reliability; cross-area $\hat g$ = lower reliability. '
             'Neuron-specific ÷ and subtraction: 10-fold cross-fitting, same $\\hat k_i$; regression: 2-fold. (c) right: real V1, 30 mice, 3 shuffles. (d) rows 2–4 change the private-noise model; rows 1, 2, 5 change the reliability of $\\hat g$.', fontsize=8.5, color=MU, wrap=True)
    save(fig, 'A_validation')


# =============================================================== F · gain model (real V1)
def gainmodel():
    """SQ2b: (a) cross-validated R^2 of five gain models per mouse, (b) stimulus-specific gain slope vs condition rate,
    real V1 (mean ± s.e.m. over mice) against matched simulations of additive and multiplicative gain (Nellie, results/prof)."""
    df = pd.read_csv(NR / 'gainmodel_per_mouse.csv')
    order = ['ADD', 'K1', 'KC', 'MULT', 'MIX']
    lab = ['Additive\n($\\beta_i$)', 'Uniform\n($k_i=1$)', 'Common\n($k$)', 'Neuron-\nspecific ($k_i$)', 'Mixed\n($k_i+\\beta_i$)']
    colr = [MC['reg'], MC['div'], '#6f9fd8', MC['nsdiv'], INK]
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.3), gridspec_kw=dict(width_ratios=[1.12, 1], wspace=0.32))
    for ax in axs:
        ax.grid(False)
    ax = axs[0]
    V = df[order].to_numpy()
    for row in V:
        ax.plot(range(5), row, color=LINE, lw=1, zorder=1)
    for j in range(5):
        ax.scatter(np.full(len(V), j), V[:, j], s=16, color=colr[j], alpha=.8, lw=0, zorder=2)
        md = np.median(V[:, j]); ax.plot([j - .26, j + .26], [md, md], color=INK, lw=2.6, zorder=3)
        ax.text(j, 0.465, f'{md:.2f}', ha='center', fontsize=10, color=INK)
    sh = df[[f'shuf_{m}' for m in order]].median().to_numpy()
    ax.plot(range(5), sh, 'x', color=MU, ms=7, mew=1.6, zorder=3)
    ax.text(4.35, sh[-1] + 0.035, 'shuffled $\\hat g$', color=MU, fontsize=9.5, ha='right')
    ax.set_xticks(range(5)); ax.set_xticklabels(lab, fontsize=10)
    ax.set_xlim(-0.5, 4.5); ax.set_ylim(-0.06, 0.45); ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4])
    ax.set_ylabel('Cross-validated $R^2$\n(within-condition variability)')
    ax.set_title('Gain model comparison', loc='left', fontsize=11.5, fontweight='normal', pad=22)
    ax.text(-0.13, 1.1, 'a', transform=ax.transAxes, fontsize=13, fontweight='bold', va='bottom')
    d1 = df.MULT - df.ADD; d2 = df.MIX - df.MULT; d3 = df.MULT - df.K1
    NUM['gm'] = dict(med={m: float(df[m].median()) for m in order}, mult_gt_add=int((d1 > 0).sum()), p_mult_add=float(wilcoxon(d1).pvalue),
                     dR2_mult_add=float(d1.median()), mix_gt_mult=int((d2 > 0).sum()), dR2_mix_mult=float(d2.median()),
                     mult_gt_k1=int((d3 > 0).sum()), k1_gt_add=int((df.K1 > df.ADD).sum()),
                     rho_pos=int((df.rho_b_mu > 0).sum()), rho_med=float(df.rho_b_mu.median()), p_rho=float(wilcoxon(df.rho_b_mu).pvalue),
                     dbdmu=float(df.dbdmu.median()), k_med=float(df.k_median.median()), rel_k=float(df.rel_k.median()))
    ax = axs[1]
    G = [jl(NR / 'gainmodel' / f'gm_{sid}.json') for sid in df.session.astype(str)]
    cr = np.array([g['curve_b_mu'] for g in G])                          # mice x 5 quintiles x (mu, b)
    xr, yr = cr[:, :, 0].mean(0), cr[:, :, 1].mean(0); se = cr[:, :, 1].std(0, ddof=1) / np.sqrt(len(cr))
    for key, c, lb, mk in (('ADD', MC['reg'], 'simulated additive', 's'), ('MULT', MC['nsdiv'], 'simulated multiplicative ($k_i$)', 'D')):
        cs = np.array([g['sim']['rel'][key]['curve_b_mu'] for g in G])
        ax.plot(cs[:, :, 0].mean(0), cs[:, :, 1].mean(0), ls=(0, (4, 2.5)), marker=mk, color=c, lw=1.6, ms=7, mfc=c, mec=c, label=lb, zorder=3)
    ax.fill_between(xr, yr - se, yr + se, color='#d9dcde', lw=0, zorder=1)
    ax.plot(xr, yr, 'o-', color=INK, lw=2.4, ms=7.5, label='real V1 (mean ± s.e.m.)', zorder=4)
    ax.set_xlabel(r'Condition mean rate $\mu_i(s)$ (Hz)'); ax.set_ylabel(r'Gain slope $b_i(s)$ (Hz per unit $\hat g$)')
    ax.legend(loc='upper left', fontsize=10, frameon=False, handlelength=2.6)
    ax.set_title('Gain slope versus firing rate', loc='left', fontsize=11.5, fontweight='normal', pad=22)
    ax.text(-0.15, 1.1, 'b', transform=ax.transAxes, fontsize=13, fontweight='bold', va='bottom')
    ax.text(0.98, 0.05, f'within-neuron $\\rho(b,\\mu)>0$ in {NUM["gm"]["rho_pos"]}/30 mice\nmedian $\\rho$ = {NUM["gm"]["rho_med"]:.2f}',
            transform=ax.transAxes, ha='right', fontsize=10, color=INK)
    save(fig, 'F_sq2b_mechanism')
    print('CAPTION F_sq2b_mechanism: (a) Cross-validated R² of within-condition variability for five models of how ĝ acts on each neuron '
          '(10-fold condition-stratified CV × 3, identical folds); one line per mouse, bar = median, × = median with ĝ shuffled within condition. '
          '(b) Stimulus-specific gain slope b_i(s) against the condition mean rate μ_i(s), within-neuron quintiles, μ and b from different trial halves; '
          'real V1 mean ± s.e.m. over 30 mice; simulated curves = matched simulations with the measured ĝ reliability.')


# =============================================================== F · SQ2 (selected method) and SQ2b (all methods, real V1)
RK = {'orig': 'orig', 'reg': 'reg', 'div': 'div', 'nsdiv': 'div10eb', 'sub': 'sub10eb'}


def real_load():
    return {sid: jl(NR / 'mk' / f'sub_real_{sid}.json') for sid in SIDS}


def fit_sat(n, I):
    A = np.c_[np.ones_like(n, dtype=float), 1 / n]
    a, b = np.linalg.lstsq(A, 1 / I, rcond=None)[0]
    return a, b                         # 1/I = a + b/n ; c = 1/b ; n_half = b/a


def sq2(Rl):
    """SQ3 a-b: (a) I(N) original vs subtraction with the saturation model, (b) per-mouse q with the shuffled-g null.
    Panel c is sq3_decomp(). All interpretation, statistics and n_half values go to the caption (printed)."""
    fig = plt.figure(figsize=(12.0, 5.3))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1], wspace=0.3)
    PT = 36                                                               # one marker area for every point type
    # ---------------- a
    ax = fig.add_subplot(gs[0])
    sel = [sid for sid in SIDS if Rl[sid]['N'] >= 50]
    n = np.arange(1, 51); xs = np.geomspace(50, 5000, 60)
    ax.axvspan(1, 50, color='#eef3f2', lw=0, zorder=0)
    res = {}
    boot = np.random.default_rng(0).integers(0, len(SIDS), (10000, len(SIDS)))
    for m in ('orig', 'sub'):
        C = np.array([Rl[sid]['curves'][RK[m]][:50] for sid in sel])
        l, md, h = np.percentile(C, [25, 50, 75], 0)
        ax.fill_between(n, l, h, color=MC[m], alpha=.15, lw=0); ax.plot(n, md, color=MC[m], lw=2.8)
        qv = np.array([Rl[sid]['q'][RK[m]] for sid in SIDS]); qm = float(np.median(qv))
        qb = np.percentile(np.median(qv[boot], 1), [2.5, 97.5])
        ci = (float(1 / qb[1]), float(1 / qb[0]) if qb[0] > 0 else None)
        x = 1 / n[9:] + qm; ic = float((x * (1 / md[9:])).sum() / (x * x).sum())     # 1/I = (1/I0)(1/N + q), I0 fitted with q fixed
        res[m] = dict(q_med=qm, nhalf=1 / qm, ci=ci, c=1 / ic)
        ax.plot(xs, (1 / ic) * xs / (1 + qm * xs), color=MC[m], ls=(0, (6, 4)), lw=1.8)
        nh = 1 / qm; yh = 0.5 * (1 / ic) / qm
        ax.plot(nh, yh, 'o', color=MC[m], ms=7, zorder=5)
        ax.plot([nh, nh], [2, yh], color=MC[m], ls=(0, (2, 2)), lw=1.3, zorder=4)
        ax.text(nh * (0.93 if m == 'orig' else 1.07), 2.7, r'$n_{1/2}\approx$' + f'{nh:,.0f}', ha='right' if m == 'orig' else 'left', va='bottom',
                fontsize=9.5, color=MC[m], zorder=6)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1, 5000); ax.set_ylim(2, 6000)
    ax.set_xlabel(r'Number of neurons $N$'); ax.set_ylabel(r'Fisher information $I(N)$ (rad$^{-2}$)')
    panel(ax, 'a', r'Fisher information $I(N)$: original vs. subtraction')
    from matplotlib.patches import Patch
    o_, s_ = res['orig'], res['sub']
    ax.legend([Line2D([], [], color=MC['orig'], lw=2.8), Line2D([], [], color=MC['sub'], lw=2.8), Patch(fc=MU, alpha=.2),
               Line2D([], [], color=MU, lw=1.8, ls=(0, (6, 4))), Line2D([], [], ls='', marker='o', ms=7, color=MU), Patch(fc='#eef3f2')],
              ['original, median', 'subtraction, median', 'IQR', r'model, $n_{1/2}=1/\mathrm{median}\,q$', r'$n_{1/2}$ (extrapolated)', r'recorded range ($N\leq50$)'],
              loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=9, handlelength=2.0)
    ax.text(1.0, -0.47, r'$n_{1/2}$ (95% CI): original ' + f'{o_["nhalf"]:,.0f} ({o_["ci"][0]:,.0f}–{o_["ci"][1]:,.0f}),  subtraction {s_["nhalf"]:,.0f} (> {s_["ci"][0]:,.0f})',
            transform=ax.transAxes, fontsize=9, va='top', ha='right', color=INK)
    NUM['sq2_fit'] = res; NUM['sq2_k50'] = len(sel)
    # ---------------- b
    ax = fig.add_subplot(gs[1]); ax.grid(True, axis='both')
    q0 = np.array([Rl[sid]['q']['orig'] for sid in SIDS]) * 1e3; q1 = np.array([Rl[sid]['q']['sub10eb'] for sid in SIDS]) * 1e3
    qn = q0 + np.array([(np.mean(Rl[sid]['shuf']['sub10eb']['q']) - Rl[sid]['q']['orig']) * 1e3 for sid in SIDS])
    lo, hi = -8, 12
    ax.plot([lo, hi], [lo, hi], color=INK, lw=1.1); ax.axhline(0, color=MU, lw=.8, ls=(0, (2, 3))); ax.axvline(0, color=MU, lw=.8, ls=(0, (2, 3)))
    inn = (qn >= lo) & (qn <= hi) & (q0 >= lo) & (q0 <= hi)
    ax.scatter(q0[inn], qn[inn], s=PT, marker='D', color=MU, alpha=.6, lw=0, zorder=3)
    inr = (q0 >= lo) & (q0 <= hi) & (q1 >= lo) & (q1 <= hi)
    ax.scatter(q0[inr], q1[inr], s=PT, color=MC['sub'], alpha=.8, lw=0, zorder=4)
    ax.scatter(np.clip(q0[~inr], lo, hi), np.clip(q1[~inr], lo, hi), s=PT, facecolor='white', edgecolor=MC['sub'], lw=1.4, zorder=4, clip_on=False)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_xticks([-5, 0, 5, 10]); ax.set_yticks([-5, 0, 5, 10])
    ax.set_xlabel(r'$q$, original $(\times10^{-3})$'); ax.set_ylabel(r'$q$, after subtraction $(\times10^{-3})$')
    panel(ax, 'b', r'Per-mouse $q$: original vs. subtraction')
    ax.legend([Line2D([], [], ls='', marker='o', ms=6, color=MC['sub']), Line2D([], [], ls='', marker='D', ms=5.4, color=MU, alpha=.7),
               Line2D([], [], ls='', marker='o', ms=6, mfc='white', mec=MC['sub'], mew=1.4), Line2D([], [], color=INK, lw=1.1)],
              [r'mouse, real $\hat g$', r'mouse, $\hat g$ shuffled (null)', 'outside axis range', 'identity'],
              loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=9)
    p = wilcoxon(q1 - q0).pvalue
    dq_real = q1 - q0; dq_null = qn - q0
    i_real = np.array([Rl[sid]['I_end']['sub10eb'] / Rl[sid]['I_end']['orig'] for sid in SIDS])
    i_null = np.array([np.mean(Rl[sid]['shuf']['sub10eb']['I_end']) / Rl[sid]['I_end']['orig'] for sid in SIDS])
    pn = wilcoxon(dq_real - dq_null).pvalue
    NUM['sq3_null'] = dict(dq_real=float(np.median(dq_real)), dq_null=float(np.median(dq_null)), real_lt_null=int((dq_real < dq_null).sum()), p=float(pn),
                           info_real=float(np.median(i_real)), info_null=float(np.median(i_null)), info_null_up=int((i_null > 1).sum()))
    NUM['sq2_q'] = dict(orig=float(np.median(q0)), sub=float(np.median(q1)), below=int((q1 < q0).sum()), p=float(p), dq=float(np.median(q1 - q0)),
                        sub_pos=int((q1 > 0).sum()), orig_pos=int((q0 > 0).sum()), off=[float(x) for x in q0 if x > hi or x < lo])
    save(fig, 'F_sq3_ab')
    print('CAPTION F_sq3_ab: Real V1, 30 mice. (a) Median I(N) of the 23 mice with N ≥ 50 (log–log; shading = IQR); dashed = saturation model '
          f'I0N/(1+qN) with q = median of the per-mouse q, I0 fitted to the median curve over N = 10–50, extrapolated; dots = n½: original '
          f'{o_["nhalf"]:,.0f} (95% CI {o_["ci"][0]:,.0f}–{o_["ci"][1]:,.0f}), subtraction {s_["nhalf"]:,.0f} (95% CI > {s_["ci"][0]:,.0f}); bootstrap over mice. '
          f'(b) Per-mouse q; below the identity line = weaker saturation: {NUM["sq2_q"]["below"]}/30, median {NUM["sq2_q"]["orig"]:.2f} → {NUM["sq2_q"]["sub"]:.2f} '
          f'(Wilcoxon p = {p:.1e}); diamonds = the same subtraction with ĝ shuffled within condition (mean of 3 shuffles; median Δq {NUM["sq3_null"]["dq_null"]:+.2f}).')


def sq3_decomp(Rl):
    """SQ3 geometry + shares. Left: median ĝ-driven displacement in the (m_hat, u_hat) plane split into its part along the
    mean-response axis and along the signal axis (src/mech/plane.py). Middle: noise variance along u_hat at the full
    recorded N, independent (u'S_diag u) vs correlated (u'(S - S_diag)u). Right: the correlated part, ĝ-driven (removed by
    stimulus-dependent subtraction) vs the rest, with the drop in q (src/mech/geom_eps.py, sub_real). Medians over 30 mice."""
    from matplotlib.patches import Ellipse, FancyArrowPatch, Wedge, ConnectionPatch
    import glob as _g
    MECH = ROOT / 'results' / 'mech' if (ROOT / 'results' / 'mech' / 'geom').exists() else Path('/scratch/qt2113/NeuralDataScience/results/mech')
    G = {jl(f)['session']: jl(f) for f in sorted(_g.glob(str(MECH / 'geom' / 'geom_*.json')))}
    P = [jl(f)['real'] for f in sorted(_g.glob(str(MECH / 'plane' / 'plane_*.json')))]
    ids = [s for s in SIDS if s in G]
    tp = np.array([G[s]['orig']['sig_par'][-1] for s in ids]); ti = np.array([G[s]['orig']['sig_ind'][-1] for s in ids])
    c0 = tp - ti; c1 = np.array([G[s]['sub']['sig_par'][-1] - G[s]['sub']['sig_ind'][-1] for s in ids])
    ind, gsh = ti / tp, (c0 - c1) / c0
    q0 = np.array([Rl[s]['q']['orig'] for s in ids]); q1 = np.array([Rl[s]['q']['sub10eb'] for s in ids])
    upar = np.array([r[k]['gain_cov'][1][1] / (r[k]['gain_cov'][0][0] + r[k]['gain_cov'][1][1]) for r in P for k in ('-1', '1')])
    B = np.random.default_rng(0).integers(0, len(ids), (10000, len(ids)))
    S0, S1, S2, S3 = float(np.median(upar)), float(np.median(ind)), float(np.median(gsh)), float(1 - np.median(q1) / np.median(q0))
    C1, C2 = (np.percentile(np.median(v[B], 1), [2.5, 97.5]) for v in (ind, gsh))
    C3 = np.percentile(1 - np.median(q1[B], 1) / np.median(q0[B], 1), [2.5, 97.5])
    LIGHT, DARK, RED_, STA, STB = '#d5dcdf', '#56666f', '#b4432f', '#a6761d', '#1b7f8a'
    fig = plt.figure(figsize=(11.6, 3.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.2, 1, 1], wspace=0.12)
    # ---- left: geometry (same axes as SQ1 d: x = mean-response axis, y = signal axis)
    ax = fig.add_subplot(gs[0]); ax.grid(False); ax.set_aspect('equal'); ax.axis('off')
    h = float(np.median([r['h'] for r in P])); sd = float(np.median([r['1']['sd_dg'] for r in P]))
    for s, col in (('-1', STA), ('1', STB)):
        c = np.array([0, int(s) * h]); C = np.median([r[s]['cov'] for r in P], 0)
        w, V = np.linalg.eigh(C); ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
        ax.add_patch(Ellipse(c, 4 * np.sqrt(w[1]), 4 * np.sqrt(w[0]), angle=ang, fc=col, alpha=.13, ec=col, lw=1.0, zorder=1))
        ax.plot(*c, 'o', color=col, ms=6, zorder=6)
    ax.add_patch(FancyArrowPatch((0, -h), (0, h), arrowstyle='<|-|>', mutation_scale=11, color=INK, lw=1.2, shrinkA=6, shrinkB=6, zorder=5))
    ax.text(-0.03, 0, r'$\Delta\mu$', ha='right', va='center', fontsize=11)
    v = np.median([r['1']['push'] for r in P], 0) * 2 * sd; cB = np.array([0, h])
    ax.add_patch(FancyArrowPatch(cB - v, cB + v, arrowstyle='<|-|>', mutation_scale=12, color=INK, lw=1.6, shrinkA=0, shrinkB=0, zorder=5))
    ax.add_patch(FancyArrowPatch(cB, cB + [v[0], 0], arrowstyle='-|>', mutation_scale=12, color='#9aa6ab', lw=3.2, shrinkA=0, shrinkB=0, zorder=4))
    ax.add_patch(FancyArrowPatch(cB + [v[0], 0], cB + v, arrowstyle='-|>', mutation_scale=10, color=RED_, lw=3.2, shrinkA=0, shrinkB=0, zorder=4))
    ax.text(cB[0] + v[0] / 2, cB[1] - 0.045, f'{100 * (1 - S0):.0f}%', ha='center', va='top', fontsize=12, color=DARK, fontweight='bold')
    ax.text(cB[0] + v[0] + 0.07, cB[1] + v[1] / 2 - 0.01, f'{100 * S0:.0f}%', ha='left', va='center', fontsize=12, color=RED_, fontweight='bold')
    ax.text(cB[0] + v[0] - 0.02, cB[1] + v[1] + 0.035, r'$\hat g$', ha='center', va='bottom', fontsize=11)
    o = np.array([-0.66, -0.52])
    ax.add_patch(FancyArrowPatch(o, o + [0.22, 0], arrowstyle='-|>', mutation_scale=9, color=MU, lw=1.0, shrinkA=0, shrinkB=0))
    ax.add_patch(FancyArrowPatch(o, o + [0, 0.22], arrowstyle='-|>', mutation_scale=9, color=MU, lw=1.0, shrinkA=0, shrinkB=0))
    ax.text(o[0] + 0.24, o[1], r'$\hat m$', va='center', fontsize=10, color=MU); ax.text(o[0], o[1] + 0.24, r'$\hat u$', ha='center', va='bottom', fontsize=10, color=MU)
    ax.set_xlim(-0.72, 0.66); ax.set_ylim(-0.56, 0.56)
    # ---- middle and right: donuts
    def donut(ax, parts, start, R=1.0, W=0.38):
        th = start
        for frac, col in parts:
            ax.add_patch(Wedge((0, 0), R, th, th + 360 * frac, width=W, fc=col, ec='white', lw=1.5)); th += 360 * frac
        ax.set_xlim(-1.3, 1.3); ax.set_ylim(-1.3, 1.3); ax.set_aspect('equal'); ax.axis('off')
    cor = 1 - S1; ha_ = 180 * cor                                                   # correlated wedge centred at 0 deg
    ax2 = fig.add_subplot(gs[1])
    donut(ax2, [(cor * S2, RED_), (cor * (1 - S2), DARK), (S1, LIGHT)], -ha_)
    ax2.text(-0.0, 0.0, f'{100 * S1:.0f}%', ha='center', va='center', fontsize=12, color=MU, fontweight='bold')
    ax2.text(0, -0.16, 'independent', ha='center', va='top', fontsize=9.5, color=MU)
    ax2.text(1.07 * np.cos(np.radians(ha_ + 8)), 1.07 * np.sin(np.radians(ha_ + 8)), f'{100 * cor:.0f}%  correlated', ha='left', va='bottom',
             fontsize=10, color=DARK, fontweight='bold')
    ax3 = fig.add_subplot(gs[2])
    donut(ax3, [(S2, RED_), (1 - S2, DARK)], 270 - 180 * S2)
    ax3.text(0, -0.81, f'{100 * S2:.0f}%', ha='center', va='center', fontsize=12.5, color='white', fontweight='bold')
    ax3.text(0, 0.81, f'{100 * (1 - S2):.0f}%', ha='center', va='center', fontsize=12.5, color='white', fontweight='bold')
    ax3.text(0.86, -0.86, r'$\hat g$', ha='left', va='top', fontsize=12, color=RED_)
    ax3.text(0.86, 0.86, 'other', ha='left', va='bottom', fontsize=10.5, color=DARK)
    ax3.text(0, 0.06, r'$q$', ha='center', va='center', fontsize=12, color=INK)
    ax3.text(0, -0.16, f'−{100 * S3:.0f}%', ha='center', va='center', fontsize=12, color=RED_, fontweight='bold')
    for a_, t_ in ((ax, r'Direction of $\hat g$'), (ax2, r'Noise along $\hat u$'), (ax3, r'Correlated noise along $\hat u$')):
        bb = a_.get_position(); fig.text((bb.x0 + bb.x1) / 2, 0.95, t_, ha='center', va='bottom', fontsize=11)
    fig.text(ax.get_position().x0 - 0.01, 0.95, 'c', ha='left', va='bottom', fontsize=13, fontweight='bold')
    for sg in (1, -1):
        a_ = np.radians(sg * ha_)
        fig.add_artist(ConnectionPatch((np.cos(a_), np.sin(a_)), (-np.sin(np.radians(25)) * 1.0, sg * np.cos(np.radians(25))), 'data', 'data',
                                       axesA=ax2, axesB=ax3, color=MU, lw=0.8, ls=(0, (3, 3))))
    save(fig, 'F_sq3_decomp')
    NUM['sq3_decomp'] = dict(gain_along_u=S0, indep=S1, indep_ci=C1.tolist(), gain_of_corr=S2, gain_ci=C2.tolist(), q_drop=S3, q_drop_ci=C3.tolist())
    print('CAPTION F_sq3_decomp: (c) Left: median ĝ-driven displacement (±2 SD of ĝ) at stimulus B in the plane of the mean-response axis m̂ and the '
          f'signal axis û (as in Fig. SQ1 d); {100 * (1 - S0):.0f}% of its variance lies along m̂ and {100 * S0:.0f}% along û. Middle: noise variance along û at '
          f'the full recorded N: {100 * S1:.0f}% (95% CI {100 * C1[0]:.0f}–{100 * C1[1]:.0f}%) is independent across neurons (û′Σ_diag û) and averages out as N grows; '
          f'{100 * cor:.0f}% is correlated (û′(Σ−Σ_diag)û) and sets q. Right: stimulus-dependent subtraction removes {100 * S2:.0f}% '
          f'(95% CI {100 * C2[0]:.0f}–{100 * C2[1]:.0f}%) of the correlated part (red, ĝ-driven); the median q drops by {100 * S3:.0f}% '
          f'(95% CI {100 * C3[0]:.0f}–{100 * C3[1]:.0f}%). 30 mice, medians; CIs bootstrap over mice.')


def sq2b(Rl):
    fig = plt.figure(figsize=(11.6, 4.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.1, 1.2], wspace=0.3)
    keys = ['orig', 'reg', 'div', 'nsdiv', 'sub']
    names = ['original', 'regression', 'uniform\n÷', 'neuron-\nspec. ÷', 'stim.-dep.\nsubtr.']
    # A: q per mouse
    ax = fig.add_subplot(gs[0])
    Q = np.array([[Rl[sid]['q'][RK[m]] for m in keys] for sid in SIDS]) * 1e3
    lo, hi = -8, 12
    for row in Q:
        ax.plot(range(5), np.clip(row, lo, hi), color=LINE, lw=1, zorder=1)
    st = {}
    for j, m in enumerate(keys):
        v = Q[:, j]; inr = (v >= lo) & (v <= hi)
        ax.scatter(np.full(inr.sum(), j), v[inr], s=13, color=MC[m], alpha=.75, lw=0, zorder=2)
        ax.scatter(np.full((~inr).sum(), j), np.clip(v[~inr], lo, hi), s=24, facecolor='white', edgecolor=MC[m], lw=1.3, zorder=2, clip_on=False)
        l, md, h = iqr(v); ax.plot([j - .27, j + .27], [md, md], color=INK, lw=3, zorder=3); ax.plot([j + .32] * 2, [l, h], color=INK, lw=1.4)
        if m != 'orig':
            d = v - Q[:, 0]; p = wilcoxon(d).pvalue
            st[m] = dict(med=float(md), lower=int((d < 0).sum()), p=float(p), dq=float(np.median(d)))
            ax.text(j, hi + 0.5, f'{md:.2f}\n{(d < 0).sum()}/30 ↓', ha='center', fontsize=8.6, color=MC[m], fontweight='bold')
        else:
            st[m] = dict(med=float(md)); ax.text(j, hi + 0.5, f'{md:.2f}\n', ha='center', fontsize=8.6, color=MC[m], fontweight='bold')
    ax.axhline(0, color=MU, lw=.8)
    ax.set_xticks(range(5)); ax.set_xticklabels(names, fontsize=8.8); ax.grid(False, axis='x'); ax.set_xlim(-0.5, 4.6)
    for t, m in zip(ax.get_xticklabels(), keys):
        t.set_color(MC[m])
    ax.set_ylim(lo, hi); ax.set_ylabel(r'$q=1/n_{1/2}$ $(\times10^{-3})$')
    ax.set_title('a  Saturation strength after gain removal', loc='left', fontsize=10.5, pad=30)
    ax.text(-0.4, lo + 0.6, 'lower $q$ = weaker saturation', fontsize=8.6, color=INK, style='italic')
    NUM['sq2b_q'] = st
    # B: information ratio vs n
    ax = fig.add_subplot(gs[1])
    nn = np.arange(1, 36)
    ax.axhline(1, color=INK, lw=1.2)
    inf = {}
    for m in ['reg', 'div', 'nsdiv', 'sub']:
        Rr = np.array([np.array(Rl[sid]['curves'][RK[m]])[:35] / np.array(Rl[sid]['curves']['orig'])[:35] for sid in SIDS])
        l, md, h = np.percentile(Rr, [25, 50, 75], 0)
        ax.fill_between(nn, l, h, color=MC[m], alpha=.13, lw=0); ax.plot(nn, md, color=MC[m], lw=2.4)
        end = np.array([Rl[sid]['I_end'][RK[m]] / Rl[sid]['I_end']['orig'] for sid in SIDS])
        inf[m] = dict(n10=float(md[9]), n35=float(md[34]), fullN=float(np.median(end)), up=int((end > 1).sum()))
        ax.plot([], [], color=MC[m], lw=2.4, label=f'{ML[m]}: ×{md[34]:.2f} at $n$=35; full $N$ ×{np.median(end):.2f} ({(end > 1).sum()}/30 ↑)')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.17), fontsize=8.4, handlelength=1.4)
    ax.set_xlim(1, 35); ax.set_ylim(0.95, 1.5); ax.set_xticks([1, 10, 20, 30, 35])
    ax.yaxis.set_major_formatter(lambda t, _: f'×{t:.1f}')
    ax.set_xlabel('neurons $n$'); ax.set_ylabel(r'$I_{\rm corrected}(n)\,/\,I_{\rm original}(n)$')
    ax.set_title('b  Population information after gain removal', loc='left', fontsize=10.5, pad=30)
    ax.text(1.5, 1.475, 'higher = more encoded information', fontsize=8.6, color=INK, style='italic', va='top')
    NUM['sq2b_info'] = inf
    fig.text(0.07, -0.3, 'Real V1, 30 mice, identical Plan C inputs for every method. (a) one line per mouse; bar = median, whisker = IQR; k/30 ↓ = mice with lower $q$ than original. '
             '(b) median over mice, shading = IQR, $n\\leq35$ (smallest $N$); full-$N$ ratio per mouse in the labels. '
             'Regression: 2-fold; neuron-specific ÷ and subtraction: 10-fold with the same $\\hat k_i$.', fontsize=8.5, color=MU, wrap=True)
    save(fig, 'F_sq3_methods')


def fan_fig():
    fig, axs = plt.subplots(1, 1, figsize=(4.6, 4.0)); axs = [None, None, axs]
    ax = axs[2]
    F = json.loads((HERE / 'main_data.json').read_text())['three']['fan']
    fk = ['raw', 'reg', 'div', 'sub']; fc = [MC['orig'], MC['reg'], MC['div'], MC['sub']]
    V = np.array([F[k] for k in fk]).T
    for row in V:
        ax.plot(range(4), row, color=LINE, lw=1, zorder=1)
    for j in range(4):
        ax.scatter(np.full(len(V), j), V[:, j], s=12, color=fc[j], alpha=.75, lw=0, zorder=2)
        md = np.median(V[:, j]); ax.plot([j - .26, j + .26], [md, md], color=INK, lw=3, zorder=3)
        ax.text(j, 2.5, f'{md:+.2f}', ha='center', fontsize=8.8, fontweight='bold', color=fc[j])
    ax.axhline(1, color=MU, ls=(0, (4, 4)), lw=1); ax.axhline(0, color=MU, lw=.8)
    ax.text(3.45, 1.04, 'pure multiplicative', fontsize=8, color=MU, ha='right'); ax.text(3.45, 0.04, 'no stretch', fontsize=8, color=MU, ha='right')
    ax.set_xticks(range(4)); ax.set_xticklabels(['orig.', 'regr.', 'unif.\n÷', 'subtr.\n(2-fold)'], fontsize=8.6); ax.grid(False, axis='x')
    for t, c in zip(ax.get_xticklabels(), fc):
        t.set_color(c)
    ax.set_ylim(-0.6, 2.75); ax.set_ylabel('gain stretch along $\\Delta\\mu$ ("fan")')
    ax.set_title('c  Regression leaves the stretch along $\\Delta\\mu$', loc='left', fontsize=10.5)
    NUM['fan'] = {k: float(np.median(F[k])) for k in fk}
    ax.set_title('Regression leaves the stretch along $\\Delta\\mu$', loc='left', fontsize=10.5)
    fig.text(0.02, -0.06, 'Real V1, 30 mice; per stimulus pair, slope of the gain-driven spread along $\\Delta\\mu$ (1 = pure multiplicative stretch; src/mech/fan.py).', fontsize=8.3, color=MU, wrap=True)
    save(fig, 'S_fan')


def sq2c():
    S = sim_load()
    get = lambda sid, fk: S[sid][fk[0]]['err'][fk[1]]
    conds = [('Gaussian', {'div': (0, 'div_noisy'), 'nsdiv': (2, 'div10eb_noisy'), 'sub': (2, 'sub10eb_noisy')}),
             ('Poisson-like', {'div': (0, 'P_div_noisy'), 'nsdiv': (2, 'P_div10eb_noisy'), 'sub': (2, 'P_sub10eb_noisy')}),
             ('Fully\nmultiplicative', {'div': (1, 'M_div_noisy'), 'nsdiv': (2, 'M_div10eb_noisy'), 'sub': (2, 'M_sub10eb_noisy')}),
             ('Gaussian,\ncross-area $\\hat g$', {'div': (0, 'div_cross'), 'nsdiv': (2, 'div10eb_cross'), 'sub': (2, 'sub10eb_cross')})]
    meth = [('div', 'Uniform division'), ('nsdiv', 'Neuron-specific division'), ('sub', 'Stimulus-dependent subtraction')]
    E = np.array([[abs(np.median([np.mean([e['end'] for e in get(sid, fk[m])]) for sid in SIDS])) * 100 for m, _ in meth] for _, fk in conds])
    fig, ax = plt.subplots(figsize=(9.2, 4.2))
    ax.axvspan(0.5, 1.5, color='#fff3d6', lw=0, zorder=0)
    ax.axvline(2.5, color=LINE, lw=1.2, ls=(0, (3, 3)))
    w = 0.26
    for j, (m, lab) in enumerate(meth):
        x = np.arange(4) + (j - 1) * w
        ax.bar(x, E[:, j], width=w * 0.92, color=MC[m], label=lab, zorder=2)
        for xi, v in zip(x, E[:, j]):
            ax.text(xi, v + 0.6, f'{v:.0f}%', ha='center', va='bottom', fontsize=8.8, fontweight='bold', color=MC[m])
    ax.set_xticks(range(4)); ax.set_xticklabels([c[0] for c in conds], fontsize=9.5); ax.grid(False, axis='x')
    ax.get_xticklabels()[1].set_fontweight('bold')
    ax.set_ylim(0, 42); ax.set_ylabel('Information recovery error (%)'); ax.set_xlabel('Simulated private-noise model')
    ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.1), ncol=3, fontsize=9.5)
    panel(ax, '', 'Information recovery error by noise model and method')
    NUM['sq2c'] = {c[0].replace('\n', ' '): dict(zip([m for m, _ in meth], map(float, e))) for c, e in zip(conds, E)}
    save(fig, 'F_sq2c_robust')


def sq2a(Rl):
    keys = ['orig', 'reg', 'div']
    Q = np.array([[Rl[sid]['q'][RK[m]] for m in keys] for sid in SIDS]) * 1e3
    lo, hi = -8, 12
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    for row in Q:
        ax.plot(range(3), np.clip(row, lo, hi), color=LINE, lw=1, zorder=1)
    for j, m in enumerate(keys):
        v = Q[:, j]; inr = (v >= lo) & (v <= hi)
        ax.scatter(np.full(inr.sum(), j), v[inr], s=14, color=MC[m], alpha=.8, lw=0, zorder=2)
        ax.scatter(np.full((~inr).sum(), j), np.clip(v[~inr], lo, hi), s=26, facecolor='white', edgecolor=MC[m], lw=1.3, zorder=2, clip_on=False)
        md = np.median(v); ax.plot([j - .25, j + .25], [md, md], color=INK, lw=3, zorder=3)
    up = int((Q[:, 1] > Q[:, 0]).sum()); dn = int((Q[:, 2] < Q[:, 0]).sum())
    ax.axhline(0, color=MU, lw=.8)
    ax.set_xticks(range(3)); ax.set_xticklabels(['original', 'regression', 'uniform division']); ax.grid(False, axis='x')
    for t, m in zip(ax.get_xticklabels(), keys):
        t.set_color(MC[m])
    ax.set_xlim(-0.5, 2.5); ax.set_ylim(lo, hi); ax.set_ylabel(r'$q=1/n_{1/2}$ $(\times10^{-3})$')
    panel(ax, '', r'Per-mouse $q$: original, regression and uniform division')
    ax.legend([Line2D([], [], color=LINE, lw=1), Line2D([], [], color=INK, lw=3), Line2D([], [], ls='', marker='o', ms=6, mfc='white', mec=MU, mew=1.3)],
              ['one mouse', 'median', 'outside axis range'], loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=3, fontsize=9)
    NUM['sq2a'] = dict(reg_up=up, div_down=dn)
    save(fig, 'F_sq2a_contra')


def key_c(Rl):
    q0 = np.array([Rl[sid]['q']['orig'] for sid in SIDS]) * 1e3; q1 = np.array([Rl[sid]['q']['sub10eb'] for sid in SIDS]) * 1e3
    r = np.array([Rl[sid]['I_end']['sub10eb'] / Rl[sid]['I_end']['orig'] for sid in SIDS])
    fit = NUM.get('sq2_fit') or {}
    fig, axs = plt.subplots(1, 3, figsize=(12.4, 3.6), gridspec_kw=dict(wspace=0.42, width_ratios=[1, 0.8, 1]))
    ax = axs[0]
    for a_, b_ in zip(q0, q1):
        ax.plot([0, 1], np.clip([a_, b_], -8, 12), color=LINE, lw=1)
    for j, (v, m) in enumerate(((q0, 'orig'), (q1, 'sub'))):
        ax.scatter(np.full(len(v), j), np.clip(v, -8, 12), s=14, color=MC[m], alpha=.8, lw=0, zorder=2)
        ax.plot([j - .22, j + .22], [np.median(v)] * 2, color=INK, lw=3, zorder=3)
    ax.text(0.5, 10.6, f'{np.median(q0):.2f} → {np.median(q1):.2f}\n({100 * (np.median(q1) / np.median(q0) - 1):.0f}%, {(q1 < q0).sum()}/30 lower)', ha='center', fontsize=9.5, fontweight='bold', color=MC['sub'])
    ax.set_xticks([0, 1]); ax.set_xticklabels(['original', 'gain removed']); ax.grid(False, axis='x'); ax.set_xlim(-0.5, 1.5); ax.set_ylim(-8, 13.5)
    ax.set_ylabel(r'$q$ $(\times10^{-3})$'); ax.set_title('a  Saturation strength $q$', loc='left', fontsize=10.5)
    ax.text(1.45, -7.4, 'lower = weaker saturation', ha='right', fontsize=8.3, style='italic')
    ax = axs[1]
    nh = [fit['orig']['nhalf'], fit['sub']['nhalf']]; cis = [fit['orig']['ci'], fit['sub']['ci']]
    ax.bar([0, 1], nh, color=[MC['orig'], MC['sub']], width=0.55, hatch='//', edgecolor='white', alpha=.9)
    for j, (v, ci) in enumerate(zip(nh, cis)):
        top = ci[1] if ci[1] else 1750
        ax.plot([j, j], [ci[0], min(top, 1750)], color=INK, lw=1.4)
        ax.plot([j - .08, j + .08], [ci[0]] * 2, color=INK, lw=1.4)
        if ci[1]:
            ax.plot([j - .08, j + .08], [ci[1]] * 2, color=INK, lw=1.4)
        else:
            ax.annotate('', xy=(j, 1790), xytext=(j, 1650), arrowprops=dict(arrowstyle='-|>', color=INK, lw=1.4))
        ax.text(j + 0.32, v, f'{v:,.0f}', ha='left', va='center', fontsize=10, fontweight='bold', color=[MC['orig'], MC['sub']][j])
    ax.set_xticks([0, 1]); ax.set_xticklabels(['original', 'gain removed']); ax.grid(False, axis='x'); ax.set_ylim(0, 1850); ax.set_xlim(-0.5, 1.75)
    ax.set_ylabel(r'$n_{1/2}=1/\mathrm{median}\ q$ (neurons)'); ax.set_title(r'b  $n_{1/2}$, model extrapolation', loc='left', fontsize=10.5)
    ax.text(0.02, 0.97, 'whisker = 95% CI (bootstrap);\narrow = upper bound open', transform=ax.transAxes, ha='left', va='top', fontsize=8.0, style='italic', color=MU)
    ax = axs[2]
    ax.axvline(1, color=INK, lw=1.2)
    ax.scatter(r, jit(len(r), 0.25), s=16, color=MC['sub'], alpha=.8, lw=0)
    ax.plot([np.median(r)] * 2, [-0.35, 0.35], color=INK, lw=3)
    ax.text(np.median(r), 0.48, f'×{np.median(r):.2f} ({(r > 1).sum()}/30 higher)', ha='center', fontsize=9.5, fontweight='bold', color=MC['sub'])
    ax.set_xlim(min(0.95, r.min() - 0.05), r.max() + 0.08); ax.set_yticks([]); ax.set_ylim(-0.6, 0.7); ax.grid(True, axis='x'); ax.grid(False, axis='y'); ax.spines['left'].set_visible(False)
    ax.set_xlabel(r'$I_{\rm gain\ removed}\,/\,I_{\rm original}$ at the full recorded $N$')
    ax.set_title('c  Population information', loc='left', fontsize=10.5)
    ax.text(0.99, 0.03, 'higher = more encoded information', transform=ax.transAxes, ha='right', fontsize=8.3, style='italic')
    fig.text(0.02, -0.08, 'Real V1, 30 mice, Plan C inputs; gain removed by stimulus-dependent subtraction (validated in A4). (b) $n_{1/2}$ = 1 / median of the per-mouse $q$, extrapolated beyond the recorded $N$ (35–113 neurons).',
             fontsize=8.3, color=MU, wrap=True)
    save(fig, 'key_c')


if __name__ == '__main__':
    ONLY = sys.argv[2].split(',') if len(sys.argv) > 2 else None      # optional: redraw only these parts (numbers file not rewritten)
    if ONLY:
        RL = ('sq2', 'sq2b', 'sq2a', 'key_c', 'sq3_decomp')
        Rl = real_load() if set(RL) & set(ONLY) else None
        if 'key_c' in ONLY and 'sq2' not in ONLY:
            NUM.update(json.loads((OUT / 'ana_numbers.json').read_text()))
        for f in ONLY:
            globals()[f](Rl) if f in RL else globals()[f]()
        nf = OUT / 'ana_numbers.json'                                   # merge the redrawn parts' numbers into the existing file
        if nf.exists():
            nf.write_text(json.dumps({**json.loads(nf.read_text()), **NUM}, indent=1, default=float))
        sys.exit()
    mechanism(); validation(); gainmodel(); fan_fig(); sq2c()
    Rl = real_load(); sq2(Rl); sq3_decomp(Rl); sq2b(Rl); sq2a(Rl); key_c(Rl)
    (OUT / 'ana_numbers.json').write_text(json.dumps(NUM, indent=1, default=float))
    print(json.dumps(NUM, indent=1, default=float)[:6000])
