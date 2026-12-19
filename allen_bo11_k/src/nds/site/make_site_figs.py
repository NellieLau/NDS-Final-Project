"""Draw the prerequisite, SQ1, schematic and supplement figures of the plan pages with matplotlib (PNG/SVG/PDF).
Usage: .venv/bin/python -I src/nds/site/make_site_figs.py [out_dir=docs/site/figs]
Inputs: src/nds/site/main_data.json (built by add_three_data.py), results/mech/plane/plane_*.json (SQ1 d-e).
"""
import json, os, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullLocator, FixedLocator

HERE = Path(__file__).resolve().parent
OUT = Path(sys.argv[1] if len(sys.argv) > 1 else 'docs/site/figs')
OUT.mkdir(parents=True, exist_ok=True)
D = json.loads((HERE / 'main_data.json').read_text())

INK, MU, LINE, SOFT = '#15222b', '#56666f', '#d3dcdf', '#e7efed'
V1C, PMC, AMC, RED = '#0d6b66', '#6a4fc0', '#bf6410', '#b4432f'
STIM_A, STIM_B = '#a6761d', '#1b7f8a'          # stimulus A / B in every schematic (ochre / dark cyan)
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11, 'axes.titleweight': 'normal',
    'axes.titlelocation': 'left', 'axes.labelsize': 10, 'axes.labelcolor': INK, 'axes.edgecolor': MU,
    'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': LINE, 'grid.linewidth': 0.7,
    'legend.frameon': False, 'svg.fonttype': 'none', 'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    'mathtext.fontset': 'dejavusans', 'lines.solid_capstyle': 'round'})


def save(fig, name):
    exts = (('png', dict(dpi=300)), ('svg', {}), ('pdf', {}))     # SVG/PDF requested by the author for the Typst paper
    for ext, kw in exts:
        fig.savefig(OUT / f'{name}.{ext}', bbox_inches='tight', pad_inches=0.08, **kw)
    plt.close(fig)
    print('wrote', OUT / f'{name}.png')


def pc(t, _=None):
    if t == 0:
        return '0%'
    if t < 0.1:
        return f'{t * 100:.{1 if t < 0.01 else 0}f}%'
    return f'{round(t * 100)}%'


def panel(ax, letter, title, dx=-38):
    """academic panel title (regular weight) with a separate bold lowercase letter"""
    ax.set_title(title, loc='left', fontsize=11, fontweight='normal', pad=8)
    if letter:
        ax.annotate(letter, xy=(0, 1), xycoords='axes fraction', xytext=(dx, 8), textcoords='offset points',
                    fontsize=13, fontweight='bold', va='bottom', ha='left')


def jit(k):
    return ((k * 37) % 11 - 5) * 0.018


Q3 = r'q $(\times 10^{-3})$'

# ---------------------------------------------------------------- gain schematic (Q section)
def gain_schematic():
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    ax.grid(False)
    ax.set_xlim(0, 10); ax.set_ylim(0, 7.5); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel('neuron 1'); ax.set_ylabel('neuron 2')
    ax.plot([0, 9.5], [0, 6.1], ls=(0, (4, 4)), color=MU, lw=1)
    ax.text(9.6, 6.6, 'gain direction', ha='right', color=MU)
    from matplotlib.patches import Ellipse
    for (cx, cy), c, lab, (tx, ty) in [((3.9, 2.5), V1C, 'stimulus A', (1.6, 0.9)), ((6.0, 3.4), AMC, 'stimulus B', (6.4, 2.1))]:
        ax.add_patch(Ellipse((cx, cy), 4.2, 0.95, angle=33, fc=c, alpha=.22, ec=c))
        ax.text(tx, ty, lab, color=c, fontsize=10.5)
    ax.annotate('', xy=(5.95, 3.35), xytext=(3.95, 2.55), arrowprops=dict(arrowstyle='-|>', color=RED, lw=2.2))
    ax.text(4.6, 3.35, r'$\Delta$', color=RED, fontsize=13, fontweight='bold')
    save(fig, 'gain_schematic')


# ---------------------------------------------------------------- detection power (D section)
def power():
    xs = [138, 256, 486, 943, 1841, 3854]
    P = {'V1': [100, 100, 100, 100, 100, 50], 'PM': [100, 100, 100, 100, 55, 15], 'AM': [100, 100, 100, 100, 90, 40]}
    fig, ax = plt.subplots(figsize=(6.4, 2.8))
    for a, c in [('V1', V1C), ('PM', PMC), ('AM', AMC)]:
        ax.plot(xs, P[a], '-o', color=c, lw=2.2, ms=4.5, label=a)
        ax.text(xs[-1] * 1.08, P[a][-1] + {'V1': -3, 'PM': 0, 'AM': 3}[a], a, color=c, fontweight='bold', va='center')
    ax.axhline(5, color=RED, ls=(0, (2, 4)), lw=1); ax.text(110, 9, 'false positives ≈ 5%', color=RED)
    ax.axvline(500, color=MU, ls=(0, (5, 4)), lw=1); ax.text(530, 62, r'papers: $n_{1/2}\approx 500$', color=MU)
    ax.set_xscale('log'); ax.set_xlim(100, 5000)
    ax.xaxis.set_major_locator(FixedLocator([100, 200, 500, 1000, 2000, 5000])); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v):,}'))
    ax.set_yticks([0, 25, 50, 80, 100]); ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v)}%'))
    ax.set_ylim(0, 104)
    ax.set_xlabel(r'true $n_{1/2}$ set in the synthetic data (further right = weaker saturation)'); ax.set_ylabel('detection rate')
    save(fig, 'power')


# ---------------------------------------------------------------- A: how the figures are drawn
def howdrawn():
    nh, c = 40, 1
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.6, 2.9))
    for ax in (a1, a2):
        ax.grid(False); ax.set_xticks([]); ax.set_yticks([])
    x = np.linspace(0, 0.1, 20)
    a1.plot(x, (x + 1 / nh) / c, color=V1C, lw=2.2)
    a1.set_xlim(0, 0.1); a1.set_ylim(0, 0.13); a1.set_xlabel(r'$1/N$'); a1.set_ylabel(r'$1/I(N)$')
    a1.plot(0, 1 / nh, 'o', color=RED, ms=7, clip_on=False)
    a1.annotate(r'$b_0 = 1/I_\infty = 1/(2\,I(n_{1/2}))$', (0, 1 / nh), (6, -14), textcoords='offset points', color=RED, fontsize=9.5)
    a1.plot(1 / nh, 2 / nh, 'o', color=INK, ms=5)
    a1.annotate(r'$N = n_{1/2}$:  $1/I = 2b_0$', (1 / nh, 2 / nh), (8, -14), textcoords='offset points', fontsize=9.5)
    a1.text(0.098, 0.093, r'slope $= 1/c$', ha='right', color=V1C, fontsize=9.5)
    a1.text(0.098, 0.008, r'$q = b_0/\mathrm{slope} = 1/n_{1/2}$', ha='right', fontsize=9.5)
    panel(a1, 'a', r'$1/I$ against $1/N$')
    n = np.linspace(-nh, 120, 20)
    a2.plot(n, (1 + n / nh) / c, color=V1C, lw=2.2)
    a2.axvline(0, color=MU, ls=(0, (3, 3)), lw=1); a2.axhline(0, color=MU, lw=0.8)
    a2.set_xlim(-50, 120); a2.set_ylim(-0.9, 5); a2.set_xlabel(r'$N$'); a2.set_ylabel(r'$N/I(N)$')
    a2.plot(-nh, 0, 'o', color=RED, ms=7)
    a2.annotate(r'$a_0 = -n_{1/2}$', (-nh, 0), (2, -16), textcoords='offset points', color=RED, fontsize=9.5)
    a2.plot(0, 1 / c, 'o', color=INK, ms=5)
    a2.annotate(r'$1/c$', (0, 1 / c), (8, -14), textcoords='offset points', fontsize=9.5)
    panel(a2, 'b', r'$N/I$ against $N$')
    fig.tight_layout(w_pad=2.5)
    save(fig, 'howdrawn_ab')


# ---------------------------------------------------------------- F: baseline I(N) per area
def fig2():
    """Prerequisite: I(N) with the saturation fit and its extrapolation (a-c), the same data as I0*N/I(N) = 1 + qN (d-f),
    and the per-mouse saturation strength q in all eight areas (g). Interpretation and statistics are in the caption."""
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    NC = D['NC']; NX = 200
    fig = plt.figure(figsize=(15.2, 7.0))
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.15], hspace=0.5, wspace=0.42)
    n = np.arange(1, NC + 1); xs = np.linspace(1, NX, 200)
    LS_FIT, LS_SH, LS_LIN = (0, (5, 3)), (0, (2, 2)), (0, (1, 2.5))
    for j, (a, col) in enumerate([('V1', V1C), ('PM', PMC), ('AM', AMC)]):
        d = D[a]; b0, sl = d['fit_real']; c = 1 / sl; q = max(b0, 0) / sl
        ax = fig.add_subplot(gs[0, j])
        ax.axvspan(NC, NX, color='#eef2f4', lw=0, zorder=0)
        for cv in d['curves']:
            ax.plot(n, cv, color=col, lw=0.7, alpha=.22)
        ax.plot(n, d['meds'], color=MU, lw=2.0, ls=LS_SH)
        ax.plot(xs, c * xs, color=INK, lw=1.2, ls=LS_LIN)
        ax.plot(n, d['med'], color=col, lw=3)
        if q > 0:
            ax.plot(xs, c * xs / (1 + q * xs), color=col, lw=2, ls=LS_FIT)
        ax.set_xlim(0, NX); ax.set_ylim(0, c * NX * 1.05)
        ax.set_xlabel(r'Number of neurons $N$'); ax.set_ylabel(r'Fisher information $I(N)$ (rad$^{-2}$)' if j == 0 else '')
        panel(ax, 'abc'[j], a)
        ax.title.set_color(col)
        # bottom: I0*N / I(N) = 1 + qN, I0 from each mouse's own fit of 1/I vs 1/N over N >= 10
        ax = fig.add_subplot(gs[1, j]); ax.grid(True, axis='both')
        m = n >= 10; R = []
        for cv in d['curves']:
            cv = np.array(cv); sl_m = np.linalg.lstsq(np.c_[np.ones(m.sum()), 1 / n[m]], 1 / cv[m], rcond=None)[0][1]
            R.append((n / sl_m) / cv)
        R = np.array(R); md = np.median(R, 0); lo_, hi_ = np.percentile(R, [25, 75], 0)
        S_ = np.array(d['meds']); sls = np.linalg.lstsq(np.c_[np.ones(m.sum()), 1 / n[m]], 1 / S_[m], rcond=None)[0][1]
        ax.axhline(1, color=INK, lw=1.2)
        ax.fill_between(n[m], lo_[m], hi_[m], color=col, alpha=.12, lw=0)
        ax.plot(n[m], (n / sls / S_)[m], color=MU, lw=1.8, ls=LS_SH)
        ax.plot(n[m], 1 + (b0 / sl) * n[m], color=col, lw=1.8, ls=LS_FIT)
        ax.plot(n[m], md[m], color=col, lw=2.6)
        ax.set_xlim(10, NC); ax.set_ylim(0.85, 1.25); ax.set_xticks([10, 20, 30, 40, 50])
        ax.set_xlabel(r'Number of neurons $N$')
        ax.set_ylabel(r'$I_0N\,/\,I(N)$' if j == 0 else '')
        panel(ax, 'def'[j], r'$I_0N/I(N)=1+qN$')
    # g: per-mouse q in all 8 areas
    ax = fig.add_subplot(gs[:, 3]); ax.grid(True, axis='x'); ax.grid(False, axis='y')
    rows = D['res']['base']; cmap = {'V1': V1C, 'PM': PMC, 'AM': AMC}
    for i, r in enumerate(rows):
        v = np.array(r['vals']); y = -i; c_ = cmap.get(r['a'], MU)
        jy = (((np.arange(len(v)) * 37) % 11) / 10 - 0.5) * 0.45
        inr = (v >= -10) & (v <= 10)
        ax.scatter(v[inr], (y + jy)[inr], s=16, color=c_, alpha=.65, lw=0)
        ax.scatter(np.clip(v[~inr], -10, 10), (y + jy)[~inr], s=16, facecolor='white', edgecolor=c_, lw=1.2, clip_on=False)
        ax.plot([r['med']] * 2, [y - .35, y + .35], color=INK, lw=3)
        ax.text(1.03, y, f"{r['pos']}/{r['n']}", transform=ax.get_yaxis_transform(), va='center', fontsize=9.5, color=c_,
                fontweight='bold' if r['a'] in cmap else 'normal')
    ax.text(1.03, 0.75, '$q>0$', transform=ax.get_yaxis_transform(), va='center', fontsize=9.5, color=INK)
    ax.axvline(0, color=INK, lw=1.2)
    ax.set_yticks([-i for i in range(len(rows))]); ax.set_yticklabels([r['a'] for r in rows])
    for t, r in zip(ax.get_yticklabels(), rows):
        t.set_color(cmap.get(r['a'], INK)); t.set_fontweight('bold' if r['a'] in cmap else 'normal')
    ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
    ax.set_xlim(-10, 10); ax.set_ylim(-len(rows) + 0.4, 1.2); ax.set_xticks([-10, -5, 0, 5, 10])
    ax.set_xlabel(r'Saturation strength $q$ per mouse $(\times10^{-3})$')
    panel(ax, 'g', 'Per-mouse $q$ in eight areas', dx=-46)
    H = [Line2D([], [], color=INK, lw=3), Line2D([], [], color=MU, lw=0.8, alpha=.6), Line2D([], [], color=MU, lw=2, ls=LS_SH),
         Line2D([], [], color=INK, lw=1.2, ls=LS_LIN), Line2D([], [], color=INK, lw=2, ls=LS_FIT), Patch(fc=MU, alpha=.25), Patch(fc='#eef2f4'),
         Line2D([], [], ls='', marker='o', ms=5, mfc='white', mec=INK)]
    L = ['real, median', 'single mouse', 'shuffle (independent neurons)', r'no saturation, $I_0N$', r'fit $I_0N/(1+qN)$', 'IQR',
         r'extrapolation ($N>50$)', 'outside axis range']
    fig.legend(H, L, loc='upper center', bbox_to_anchor=(0.45, 1.0), ncol=8, fontsize=9, handlelength=2.2, columnspacing=1.2)
    save(fig, 'fig2_areas')


def nhalf():
    rows = [('Ours · V1 (Neuropixels)', 370, 220, 830, V1C, False), ('Rumyantsev 2020 (calcium)', 530, 385, 830, AMC, False),
            ('Kafashan 2021 (calcium)', None, 500, 2600, PMC, True)]
    fig, ax = plt.subplots(figsize=(5.4, 2.3))
    ax.grid(True, axis='x'); ax.grid(False, axis='y')
    ax.spines['left'].set_visible(False); ax.set_yticks([])
    for i, (lab, v, lo, hi, c, dash) in enumerate(rows):
        y = -i
        ax.plot([lo, hi], [y, y], color=c, lw=3 if dash else 2.5, ls=(0, (1, 2)) if dash else '-')
        ax.text(lo, y + 0.22, lab, fontsize=10)
        if v:
            ax.plot(v, y, 'o', color=c, ms=8)
        ax.text(hi * 1.07, y, f'≈ {v}' if v else '~500–2,600', color=c, fontweight='bold', va='center')
    ax.set_xscale('log'); ax.set_xlim(100, 5000); ax.set_ylim(-2.5, 0.6)
    ax.xaxis.set_major_locator(FixedLocator([100, 200, 500, 1000, 2000, 5000])); ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{int(v):,}'))
    ax.set_xlabel(r'$n_{1/2}$ (neurons, log scale)')
    save(fig, 'nhalf')


# ---------------------------------------------------------------- SQ1
def sq1():
    from matplotlib.lines import Line2D
    G = D['fig']; sp = G['spec_orig']
    fig, axs = plt.subplots(1, 3, figsize=(12.4, 3.5), gridspec_kw=dict(width_ratios=[1, 1, 1.15]))
    K = len(sp['lam'][1]); rk = np.arange(1, K + 1)
    ax = axs[0]
    ax.fill_between(rk, sp['lam'][0], sp['lam'][2], color=V1C, alpha=.18, lw=0); ax.plot(rk, sp['lam'][1], color=V1C, lw=2.2)
    ax.plot(1, sp['lam'][1][0], 'o', color=RED, ms=8, zorder=5)
    ax.set_yscale('log'); ax.set_ylim(0.004, 0.7); ax.set_xlim(0.5, K)
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.03, 0.1, 0.3])); ax.yaxis.set_minor_locator(NullLocator()); ax.yaxis.set_major_formatter(FuncFormatter(pc))
    ax.set_xticks([1, 10, 20, 30]); ax.set_xlabel(r'Mode index $\alpha$'); ax.set_ylabel(r'Variance share $\lambda_\alpha/\mathrm{tr}\,\Sigma$')
    panel(ax, 'a', 'Noise eigenvalue spectrum')
    ax = axs[1]
    ax.axhline(0.46, color=MU, ls=(0, (5, 4)), lw=1.3)
    ax.fill_between(rk, sp['cos'][0], sp['cos'][2], color=V1C, alpha=.18, lw=0); ax.plot(rk, sp['cos'][1], color=V1C, lw=2.2)
    ax.plot(1, sp['cos'][1][0], 'o', color=RED, ms=8, zorder=5)
    ax.set_ylim(0, 1); ax.set_xlim(0.5, K); ax.set_yticks([0, .25, .5, .75, 1]); ax.set_xticks([1, 10, 20, 30])
    ax.set_xlabel(r'Mode index $\alpha$'); ax.set_ylabel(r'$|\cos(e_\alpha, \beta)|$')
    panel(ax, 'b', r'Cosine between noise modes and $\beta$')
    ax = axs[2]
    S = np.array(G['scatter'], dtype=float)
    o = S[:, 2] == 0
    ax.scatter(S[o, 0], S[o, 1], s=10, color=MU, alpha=.45, lw=0)
    ax.scatter(S[~o, 0], S[~o, 1], s=10, color=RED, alpha=.85, lw=0)
    ax.set_yscale('log'); ax.set_ylim(0.003, 0.8); ax.set_xlim(0, 0.35)
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.03, 0.1, 0.3])); ax.yaxis.set_minor_locator(NullLocator()); ax.yaxis.set_major_formatter(FuncFormatter(pc))
    ax.set_xticks([0, .1, .2, .3]); ax.xaxis.set_major_formatter(FuncFormatter(pc))
    ax.set_xlabel(r'Signal share $\cos^2(e_\alpha,\Delta\mu)$'); ax.set_ylabel(r'Variance share $\lambda_\alpha/\mathrm{tr}\,\Sigma$')
    panel(ax, 'c', 'Variance share vs. signal share of noise modes')
    H = [Line2D([], [], color=V1C, lw=2.2), Line2D([], [], ls='', marker='o', ms=7, color=RED), Line2D([], [], ls='', marker='o', ms=4, color=MU, alpha=.6),
         Line2D([], [], color=MU, lw=1.3, ls=(0, (5, 4)))]
    fig.legend(H, ['median over mice (IQR shaded)', r'first mode $e_1$', r'modes $e_2$–$e_{15}$ (c)', r'null for $e_1$, $\hat g$ shuffled (b)'],
               loc='upper center', bbox_to_anchor=(0.5, 1.07), ncol=4, fontsize=9.5)
    fig.tight_layout(w_pad=2.2)
    save(fig, 'sq1')


def sq1_plane():
    """SQ1 d, e: real V1 noise in the plane of the mean-response axis m_hat and the signal axis s_hat (src/mech/plane.py).
    Every mark is in data coordinates (1 = size of the mean response). Writes sq1_plane.png (300 dpi) and .pdf."""
    from matplotlib.patches import Ellipse, FancyArrowPatch
    from mpl_toolkits.axes_grid1.inset_locator import mark_inset
    R = [json.loads(f.read_text()) for f in sorted((HERE.parents[2] / 'results' / 'mech' / 'plane').glob('plane_*.json'))]
    med = lambda k: float(np.median([r['real'][k] for r in R]))
    h, a = med('h'), med('a')
    S = {s: dict(cov=np.median([r['real'][s]['cov'] for r in R], 0), push=np.median([r['real'][s]['push'] for r in R], 0),
                 sd=float(np.median([r['real'][s]['sd_dg'] for r in R]))) for s in ('-1', '1')}
    shm = float(np.median([[r['real'][s]['gain_cov'][0][0] / r['real'][s]['cov'][0][0] for s in ('-1', '1')] for r in R]))
    shs = float(np.median([[r['real'][s]['gain_cov'][1][1] / r['real'][s]['cov'][1][1] for s in ('-1', '1')] for r in R]))
    nul = {k: float(np.median([[np.median([n[s][k] ** 2 for n in r['null_push']]) * r['real'][s]['sd_dg'] ** 2 / r['real'][s]['cov'][k][k]
                                for s in ('-1', '1')] for r in R])) for k in (0, 1)}
    CA, CB, GREY, REDC = STIM_A, STIM_B, '#8a969c', '#b4432f'           # stimulus colours never reuse a method colour
    cen = {s: np.array([1 + int(s) * a, int(s) * h]) for s in ('-1', '1')}
    vec = {s: S[s]['push'] * 2 * S[s]['sd'] for s in ('-1', '1')}            # displacement on a +2 SD gain trial
    DEC = '1'                                                                  # stimulus that carries the decomposition (B)
    corner = np.array([cen[DEC][0] + vec[DEC][0], cen[DEC][1]]); tip = cen[DEC] + vec[DEC]

    def marks(ax, lw_dec=2.8, ra=0.012):
        for s, col in (('-1', CA), ('1', CB)):
            c = cen[s]
            ax.plot([0, 1.62], [0, c[1] / c[0] * 1.62], ls=(0, (5, 4)), color=col, lw=1, alpha=.8, zorder=1)
            w, V = np.linalg.eigh(S[s]['cov']); ang = np.degrees(np.arctan2(V[1, 1], V[0, 1]))
            ax.add_patch(Ellipse(c, 4 * np.sqrt(w[1]), 4 * np.sqrt(w[0]), angle=ang, fc=col, alpha=.14, ec=col, lw=1.3, zorder=2))
            for sg in (1, -1):                                         # patches are clipped to the axes (also in the inset)
                ax.add_patch(FancyArrowPatch(c, c + sg * vec[s], arrowstyle='-|>', mutation_scale=12, color=INK, lw=1.5, shrinkA=0, shrinkB=0, zorder=5))
            ax.plot(*c, 'o', mfc='white', mec=INK, mew=1.5, ms=6.5, zorder=6)
        c = cen[DEC]
        ax.plot([c[0], corner[0]], [c[1], c[1]], color=GREY, lw=lw_dec, solid_capstyle='butt', zorder=4)
        ax.plot([corner[0], corner[0]], [corner[1], tip[1]], color=REDC, lw=lw_dec, solid_capstyle='butt', zorder=4)
        sgn = np.sign(tip[1] - corner[1])
        ax.plot([corner[0] - ra, corner[0] - ra, corner[0]], [corner[1], corner[1] + sgn * ra, corner[1] + sgn * ra], color=INK, lw=0.8, zorder=4)

    fig = plt.figure(figsize=(11.2, 5.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[3.4, 1], wspace=0.16)
    ax = fig.add_subplot(gs[0])
    marks(ax)
    ax.annotate('', xy=cen['1'], xytext=cen['-1'], arrowprops=dict(arrowstyle='<|-|>', color=INK, lw=1.3, shrinkA=6, shrinkB=6), zorder=5)
    ax.text(cen['1'][0] + 0.02, 0.0, r'signal $\Delta\mu$', fontsize=9.5, va='center', color=INK)
    ax.plot(0, 0, 'o', color=INK, ms=4.5, zorder=6, clip_on=False)
    ax.text(-0.02, 0.05, '0', fontsize=10, color=INK, ha='right', va='bottom')
    ray_x = 0.3; slope_a = cen['-1'][1] / cen['-1'][0]
    ax.text(ray_x, slope_a * ray_x - 0.025, 'gain direction', fontsize=8.8, color=MU, rotation=np.degrees(np.arctan(slope_a)),
            rotation_mode='anchor', va='top')
    ax.text(1.47, 0.17, 'stimulus B', color=CB, fontweight='bold', fontsize=10)
    ax.text(cen['-1'][0] - 0.36, cen['-1'][1] - 0.22, 'stimulus A', color=CA, fontweight='bold', fontsize=10)
    e = cen['-1'] + vec['-1']
    ax.annotate('gain push\n(±2 SD of $\\hat g$)', xy=e, xytext=(e[0] + 0.12, e[1] - 0.12), fontsize=8.8, color=INK,
                arrowprops=dict(arrowstyle='-', color=MU, lw=0.8))
    ax.set_aspect('equal'); ax.set_xlim(-0.06, 1.66); ax.set_ylim(-0.56, 0.56)
    ax.set_xticks([0, 0.5, 1.0, 1.5]); ax.set_yticks([-0.4, 0, 0.4]); ax.grid(False)
    ax.set_xlabel(r'Mean-response axis $\hat m$  (1 = norm of the mean response)'); ax.set_ylabel(r'Signal axis $\hat u$')
    panel(ax, 'd', r'Noise covariance and $\hat g$-driven displacement in the $(\hat m,\hat u)$ plane')
    # inset: zoom on the decomposition, same data coordinates
    zx = (corner[0] - 0.15, corner[0] + 0.05); zy = (corner[1] - 0.06, tip[1] + 0.025)
    ins = ax.inset_axes([0.035, 0.6, 0.33, 0.37])
    marks(ins, lw_dec=4.2, ra=0.006)
    ins.set_xlim(*zx); ins.set_ylim(*zy); ins.set_aspect('equal'); ins.set_xticks([]); ins.set_yticks([]); ins.grid(False)
    for sp in ins.spines.values():
        sp.set_visible(True); sp.set_color(MU); sp.set_linewidth(0.8)
    ins.text(corner[0] - 0.08, corner[1] - 0.008, r'along $\hat m$', color=GREY, fontsize=9, ha='center', va='top', fontweight='bold')
    ins.text(corner[0] - 0.008, (corner[1] + tip[1]) / 2 - 0.004, r'along $\hat u$', color=REDC, fontsize=9, ha='right', va='center', fontweight='bold')
    mark_inset(ax, ins, loc1=1, loc2=3, fc='none', ec=MU, lw=0.7)
    fig.canvas.draw()
    pm, pi = ax.get_window_extent(), ins.get_window_extent()
    mag = (pi.width / (ins.get_xlim()[1] - ins.get_xlim()[0])) / (pm.width / (ax.get_xlim()[1] - ax.get_xlim()[0]))
    ins.set_title(f'zoom ×{mag:.1f}', fontsize=8.5, color=MU, loc='left', pad=2)
    # e: share of the noise explained by the gain
    ax = fig.add_subplot(gs[1])
    rows = [(r'along $\hat m$', shm, nul[0], GREY), (r'along $\hat u$', shs, nul[1], REDC)]
    for i, (lab, v, n, c) in enumerate(rows):
        ax.barh(i, v, color=c, height=.45)
        ax.text(v + 0.012, i, f'{100 * v:.0f}%', va='center', fontsize=11, fontweight='bold', color=c)
        ax.plot([n, n], [i - .3, i + .3], color=INK, lw=1.2)
        ax.text(n + 0.01, i - .3, f'null {100 * n:.1f}%', fontsize=7.8, color=INK, va='bottom')
    ax.set_yticks([0, 1]); ax.set_yticklabels([r[0] for r in rows]); ax.set_ylim(1.6, -0.6); ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False); ax.grid(False)
    ax.set_xlim(0, 0.5); ax.set_xticks([0, 0.25, 0.5]); ax.xaxis.set_major_formatter(FuncFormatter(lambda t, _: f'{100 * t:.0f}%'))
    ax.set_xlabel(r'Noise variance explained by $\hat g$')
    panel(ax, 'e', r'Variance explained by $\hat g$, by axis', dx=-60)
    for ext, kw in (('png', dict(dpi=300)), ('svg', {}), ('pdf', {})):
        fig.savefig(OUT / f'sq1_plane.{ext}', bbox_inches='tight', pad_inches=0.06, **kw)
    plt.close(fig); print('wrote', OUT / 'sq1_plane.png/.pdf')
    print('CAPTION: (d) Real V1 noise in the plane of the mean-response axis m̂ and the signal axis û of adjacent direction pairs '
          '(median over 30 mice and all pairs; 1 = size of the mean response). Ellipses: 2 SD of the trial-to-trial noise around each '
          'stimulus mean. Black arrows: displacement on trials with ĝ ±2 SD from its condition mean. Dashed lines: directions from zero response '
          f'through each mean. On stimulus B the push is split into its component along m̂ (grey) and along û (red); inset ×{mag:.1f}. '
          f'(e) Share of the noise variance explained by the gain: {100 * shm:.0f}% along m̂, {100 * shs:.0f}% along û; black ticks = the same '
          f'with ĝ shuffled within condition (null, 20 shuffles per mouse: {100 * nul[0]:.1f}%, {100 * nul[1]:.1f}%).')


# ---------------------------------------------------------------- SQ2
def sq2():
    G = D['fig']; cv = G['curves']
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.6))
    n = np.arange(1, 51); xs = np.geomspace(50, 3000, 40)
    for ax, (pl, ttl, key, skey, m) in zip(axs[:2], [('a', 'Raw', 'orig', 'shuf', cv['model']['orig']),
                                                    ('b', r'After dividing by $\hat g$', 'norm', 'shufn', cv['model']['norm'])]):
        ax.axvspan(1, 50, color=SOFT, lw=0, zorder=0)
        ax.text(7, 6500, 'measured range', ha='center', color=MU, fontsize=9)
        Iinf = m['c'] * m['nh']
        ax.axhline(Iinf, color=INK, ls=(0, (2, 4)), lw=1.2); ax.text(1.3, Iinf * 1.25, r'$I_\infty \approx$' + f' {round(Iinf):,}', fontsize=9.5)
        ax.fill_between(n, cv[skey]['q'][0], cv[skey]['q'][2], color=RED, alpha=.15, lw=0); ax.plot(n, cv[skey]['q'][1], color=RED, lw=2)
        ax.plot(xs, m['cs'] * xs, color=RED, ls=(0, (6, 4)), lw=1.8)
        ax.fill_between(n, cv[key]['q'][0], cv[key]['q'][2], color=INK, alpha=.12, lw=0); ax.plot(n, cv[key]['q'][1], color=INK, lw=2.6)
        ax.plot(xs, m['c'] * xs / (1 + xs / m['nh']), color=INK, ls=(0, (6, 4)), lw=2.2)
        ax.plot(m['nh'], Iinf / 2, 'o', color=V1C, ms=8, zorder=5)
        ax.annotate(r'$n_{1/2} \approx$' + f' {round(m["nh"])}', (m['nh'], Iinf / 2), (4, -8), textcoords='offset points', ha='left', va='top', color=V1C, fontweight='bold')
        from matplotlib.lines import Line2D
        ax.legend([Line2D([], [], color=INK, lw=2.6), Line2D([], [], color=RED, lw=2), Line2D([], [], color=MU, lw=1.8, ls=(0, (6, 4)))],
                  ['measured', 'shuffle', 'model extrapolation'], loc='lower right', fontsize=8.5, handlelength=2.2)
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1, 3000); ax.set_ylim(1, 12000)
        ax.yaxis.set_major_formatter(FuncFormatter(lambda t, _: f'{int(t / 1000)}k' if t >= 1000 else f'{int(t)}'))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda t, _: f'{int(t)}'))
        ax.set_xlabel(r'$N$ (neurons)'); ax.set_ylabel(r'Fisher information $I$ (rad$^{-2}$)')
        panel(ax, pl, ttl)
    ax = axs[2]
    ax.grid(True, axis='both')
    ax.plot([-4, 8], [-4, 8], color=MU, lw=1.2); ax.axhline(0, color=MU, lw=.8, ls=(0, (2, 3))); ax.axvline(0, color=MU, lw=.8, ls=(0, (2, 3)))
    R = [r for r in D['res']['sq2']]
    below = 0
    for r in R:
        b = r[1] < r[0]; below += b
        x, y = np.clip(r[0], -4, 8), np.clip(r[1], -4, 8)
        clip = (x, y) != (r[0], r[1])
        ax.plot(x, y, 'o', ms=6.5 if clip else 6, mfc='white' if clip else (V1C if b else MU), mec=V1C if b else MU, alpha=1 if clip else .8, mew=1.3, clip_on=False)
    ax.text(7.6, -2.6, f'{below}/{len(R)} below the diagonal', ha='right', color=V1C, fontweight='bold')
    ax.text(7.6, -3.5, 'paired p = 0.002', ha='right', color=V1C)
    ax.text(-3.6, 7, 'stronger saturation', color=MU, fontsize=9.5)
    ax.set_xlim(-4, 8); ax.set_ylim(-4, 8); ax.set_xticks([-4, 0, 4, 8]); ax.set_yticks([-4, 0, 4, 8])
    ax.set_xlabel(r'raw $q$ $(\times 10^{-3})$'); ax.set_ylabel(r'$q$ after $\div\,\hat g$ $(\times 10^{-3})$')
    panel(ax, 'c', r'Per mouse: saturation strength $q$')
    fig.tight_layout(w_pad=2)
    save(fig, 'sq2')


# ---------------------------------------------------------------- SQ2b: three ways to remove the gain
def sq3():
    G = D['fig']; c = G['cum']; x = np.array(c['x'])
    fig = plt.figure(figsize=(11.4, 3.9))
    gs = fig.add_gridspec(2, 6, width_ratios=[2.3, 0.35, 1, 1, 1, 1], hspace=0.55, wspace=0.18)
    ax = fig.add_subplot(gs[:, 0])
    ax.plot([0, 1], [0, 1], color=MU, lw=1, ls=(0, (2, 4)))
    ax.fill_between(x, c['var'][0], c['var'][2], color=MU, alpha=.18, lw=0); ax.plot(x, c['var'][1], color=MU, lw=2.6)
    ax.fill_between(x, c['info'][0], c['info'][2], color=V1C, alpha=.18, lw=0); ax.plot(x, c['info'][1], color=V1C, lw=2.6)
    ax.axvline(0.1, color=RED, lw=1.2, ls=(0, (4, 3)))
    ax.text(0.13, 0.64, 'noise variance ' + pc(c['var'][1][4]), color=INK, fontweight='bold', fontsize=9.5)
    ax.text(0.13, c['info'][1][4] + 0.03, 'information ' + pc(c['info'][1][4]), color=V1C, fontweight='bold', fontsize=9.5)
    ax.text(0.62, 0.40, 'information', color=V1C, fontweight='bold')
    for f in (ax.xaxis, ax.yaxis):
        f.set_major_locator(FixedLocator([0, .25, .5, .75, 1])); f.set_major_formatter(FuncFormatter(pc))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_xlabel('fraction of modes, sorted by variance'); ax.set_ylabel('cumulative share')
    panel(ax, 'a', 'Variance early, information late')
    pmap = {r['a']: r for r in D['res']['par']}
    first = None
    for i, a in enumerate(G['par_curves']):
        sa = fig.add_subplot(gs[i // 4, 2 + i % 4], sharey=first)
        first = first or sa
        isv = a['a'] == 'V1'; col = V1C if isv else INK
        sa.plot(a['grid'], a['shuf'], color=RED, lw=1.8, ls=(0, (5, 4)))
        sa.plot(a['grid'], a['real'], color=col, lw=2.8 if isv else 2.2)
        sa.axhline(1, color=MU, lw=.8)
        st = pmap[a['a']]
        sa.set_title(a['a'], color=col, fontsize=10.5, loc='left')
        sa.text(1, 1.04, f"{st['pos']}/{st['n']}" + (' *' if st['p'] < 0.05 else ''), transform=sa.transAxes, ha='right', fontsize=8.5, color=MU)
        sa.set_xlim(10, 60); sa.set_ylim(0.9, 2.0); sa.set_xticks([10, 60]); sa.set_yticks([1, 1.5, 2])
        if i % 4:
            plt.setp(sa.get_yticklabels(), visible=False)
        if isv:
            for sp in sa.spines.values():
                sp.set_visible(True); sp.set_color(V1C); sp.set_linewidth(1.5)
        if i == 4:
            sa.set_ylabel(r'$\sigma^2_\parallel(N) / \sigma^2_\parallel(10)$', y=1.15)
    fig.text(0.68, -0.02, r'$N$ (neurons)   ·   solid = measured, dashed red = shuffle   ·   k/n = mice faster than shuffle', ha='center', color=MU, fontsize=9.5)
    fig.text(0.40, 0.95, 'b', fontsize=11, fontweight='bold')
    fig.text(0.42, 0.95, r'Noise along the signal grows with $N$', fontsize=11, fontweight='bold')
    save(fig, 'sq3')


def key():
    q0, q1 = 1.83, 0.86
    cols = [('Raw V1', 0, q0, INK, '1.83', r'$n_{1/2} \approx 417$'), ('Shared modulation', q1, q0, V1C, '−53%', 'removed by\n' + r'$\div\,\hat g$ (SQ1–2)'),
            ('Remainder', 0, q1, AMC, '0.86', 'signal-aligned\nnoise (SQ3)'), ('shuffle', 0, 0.03, MU, '≈ 0', 'independent\nneurons')]
    fig, ax = plt.subplots(figsize=(7.4, 3.5))
    for i, (lab, lo, hi, c, v, sub) in enumerate(cols):
        ax.bar(i, hi - lo, bottom=lo, width=0.6, color=c, alpha=.85 if i == 1 else 1)
        if i == 1:
            ax.text(i, (lo + hi) / 2, v, ha='center', va='center', color='white', fontsize=14, fontweight='bold')
        else:
            ax.text(i, hi + 0.05, v, ha='center', va='bottom', color=c, fontsize=13, fontweight='bold')
        if i < 2:
            ax.plot([i + .3, i + .7], [q0 if i == 0 else q1] * 2, color=MU, ls=(0, (4, 3)), lw=1)
    ax.set_xticks(range(4)); ax.set_xticklabels([f'{c[0]}\n{c[5]}' for c in cols], fontsize=9.5); ax.grid(False, axis='x')
    for t, c in zip(ax.get_xticklabels(), cols):
        t.set_color(INK)
    ax.set_ylim(0, 2.2); ax.set_yticks([0, .5, 1, 1.5, 2]); ax.set_ylabel(r'saturation strength $q$ $(\times 10^{-3})$')
    ax.set_title(r'median of $q = 1/n_{1/2}$ over 30 mice; $q$ decreases in 23/30 mice, paired p = 0.002', fontsize=9.5, fontweight='normal', color=MU)
    save(fig, 'key')


if __name__ == '__main__':
    gain_schematic(); power(); howdrawn(); fig2(); nhalf(); sq1(); sq1_plane(); sq2(); sq3(); key()
