"""Draw every figure of the plan / comparison pages with matplotlib (PNG only).
Usage: .venv/bin/python -I src/nds/site/make_site_figs.py [out_dir=docs/site/figs]
Inputs: src/nds/site/main_data.json (plan pages), src/nds/site/results_abc.json (comparison pages).
Ports the former inline-SVG charts (charts.js + page templates) one to one; labels in English, math via mathtext.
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
ABC = json.loads((HERE / 'results_abc.json').read_text())

INK, MU, LINE, SOFT = '#15222b', '#56666f', '#d3dcdf', '#e7efed'
V1C, PMC, AMC, RED = '#0d6b66', '#6a4fc0', '#bf6410', '#b4432f'
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 10, 'axes.titlesize': 11, 'axes.titleweight': 'bold',
    'axes.titlelocation': 'left', 'axes.labelsize': 10, 'axes.labelcolor': MU, 'axes.edgecolor': MU,
    'xtick.color': MU, 'ytick.color': MU, 'axes.spines.top': False, 'axes.spines.right': False,
    'axes.grid': True, 'axes.grid.axis': 'y', 'grid.color': LINE, 'grid.linewidth': 0.7,
    'legend.frameon': False, 'svg.fonttype': 'none', 'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    'mathtext.fontset': 'dejavusans', 'lines.solid_capstyle': 'round'})


def save(fig, name):
    exts = (('png', dict(dpi=300)),) + ((('svg', {}), ('pdf', {})) if os.environ.get('NDS_VECTOR') else ())   # repo AGENTS.md: PNG only by default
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


def panel(ax, letter, title):
    ax.set_title(f'{letter}   {title}' if letter else title)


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

    rng = np.random.default_rng(11)
    muA, muB = np.array([3.1, 1.15]), np.array([1.2, 3.0])
    mm = (muA + muB) / 2
    s = np.arange(140) % 2
    g = 1 + 0.22 * rng.standard_normal(140)
    e = 0.17 * rng.standard_normal((140, 2))
    mu = np.where(s[:, None] == 1, muB, muA)
    X = g[:, None] * mu + e
    maps = [X, X - (g[:, None] - 1) * mm, X / g[:, None]]
    titles = ['Raw: gain pushes along each mean', 'Subtract one fixed vector', r'$\div\,\hat g$, or subtract $k_i\,\mu_i(s)\,\hat g$']
    fig, axs = plt.subplots(1, 3, figsize=(10.2, 3.2))
    for j, (ax, Z, ttl) in enumerate(zip(axs, maps, titles)):
        ax.grid(False); ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlim(0, 5); ax.set_ylim(-0.9, 5)
        ax.set_xlabel('neuron 1 response'); ax.set_ylabel('neuron 2 response')
        def ray(m, col):
            t = min(5 / m[0], 5 / m[1]); ax.plot([0, m[0] * t], [0, m[1] * t], ls=(0, (5, 4)), color=col, lw=1.3)
        if j == 0:
            ray(muA, AMC); ray(muB, PMC)
            ax.text(4.9, -0.65, 'each stimulus has its own gain line', ha='right', color=MU, fontsize=9)
        elif j == 1:
            ray(mm, MU)
            d = (muA - muB) / 2
            ax.plot([muA[0] + 1.1 * d[0], muB[0] - 1.1 * d[0]], [muA[1] + 1.1 * d[1], muB[1] - 1.1 * d[1]], ls=(0, (1.5, 3.5)), color=INK, lw=1.3)
            ax.text(0.15, 4.7, r'fixed direction $\beta$ (dashed)', ha='left', color=MU, fontsize=9)
            ax.text(4.9, -0.65, 'stretch left along A–B = signal', ha='right', color=RED, fontsize=9)
        else:
            ax.text(4.9, -0.65, 'both round again', ha='right', color=MU, fontsize=9)
        for k, col in [(0, AMC), (1, PMC)]:
            ax.scatter(Z[s == k, 0], Z[s == k, 1], s=7, color=col, alpha=.6, lw=0)
        for m, lab, col, off in [(muA, 'A', AMC, (8, -12)), (muB, 'B', PMC, (-14, 2))]:
            ax.plot(*m, 'o', mfc='white', mec=INK, mew=1.8, ms=7)
            ax.annotate(lab, m, off, textcoords='offset points', color=col, fontweight='bold')
        panel(ax, 'cde'[j], ttl)
    fig.tight_layout(w_pad=1.5)
    save(fig, 'howdrawn_cde')


# ---------------------------------------------------------------- F: baseline I(N) per area
def fig2():
    """Prerequisite: Rumyantsev 3f-style I(N) with fit + extrapolation (top), Kafashan 4b-style 1/I vs 1/N zoomed on the
    intercept (bottom), and the per-mouse saturation strength q in all 8 areas (right)."""
    NC = D['NC']; NX = 200
    fig = plt.figure(figsize=(15.2, 7.2))
    gs = fig.add_gridspec(2, 4, width_ratios=[1, 1, 1, 1.15], hspace=0.62, wspace=0.42)
    n = np.arange(1, NC + 1); xs = np.linspace(1, NX, 200)
    for j, (a, col) in enumerate([('V1', V1C), ('PM', PMC), ('AM', AMC)]):
        d = D[a]; b0, sl = d['fit_real']; c = 1 / sl; eps = max(b0, 0) / sl
        ax = fig.add_subplot(gs[0, j])
        ax.axvspan(NC, NX, color='#eef2f4', lw=0, zorder=0)
        for cv in d['curves']:
            ax.plot(n, cv, color=col, lw=0.7, alpha=.22)
        ax.plot(n, d['meds'], color=MU, lw=2.2, ls=(0, (6, 4)), label='shuffle (independent neurons)')
        ax.plot(xs, c * xs, color=INK, lw=1.2, ls=(0, (1.5, 2.5)), label=r'no saturation: $I_0N$')
        ax.plot(n, d['med'], color=col, lw=3, label='real (median)')
        if eps > 0:
            ax.plot(xs, c * xs / (1 + eps * xs), color=col, lw=2, ls=(0, (5, 3)), label=r'fit $I_0N/(1+\varepsilon N)$')
            ax.annotate('', xy=(NX, c * NX / (1 + eps * NX)), xytext=(NX, c * NX), arrowprops=dict(arrowstyle='<->', color=col, lw=1.4))
            ax.text(NX - 4, (c * NX + c * NX / (1 + eps * NX)) / 2, f'saturation\n−{100 * (1 - 1 / (1 + eps * NX)):.0f}% at N = {NX}', ha='right', va='center', fontsize=8.5, color=col, fontweight='bold')
        else:
            ax.text(NX - 4, c * NX * 0.55, 'no saturation\ndetected', ha='right', va='center', fontsize=8.8, color=col, fontweight='bold')
        ax.text(NC + 4, 0.04, 'extrapolation', transform=ax.get_xaxis_transform(), fontsize=8.5, color=MU)
        ax.set_xlim(0, NX); ax.set_ylim(0, c * NX * 1.05)
        ax.set_xlabel(r'number of neurons $N$'); ax.set_ylabel(r'Fisher information $I(N)$ (rad$^{-2}$)')
        ax.set_title(a, color=col, loc='center', fontsize=12)
        if j == 0:
            fig.legend(*ax.get_legend_handles_labels(), loc='upper center', bbox_to_anchor=(0.4, 0.955), ncol=4, fontsize=9, handlelength=2.4)
        # bottom: I0*N / I(N) = 1 + eps*N  (slope = eps = q); I0 from each mouse's own fit of 1/I vs 1/N over N >= 10
        ax = fig.add_subplot(gs[1, j]); ax.grid(True, axis='both')
        m = n >= 10; R = []
        for cv in d['curves']:
            cv = np.array(cv); sl_m = np.linalg.lstsq(np.c_[np.ones(m.sum()), 1 / n[m]], 1 / cv[m], rcond=None)[0][1]
            R.append((n / sl_m) / cv)
        R = np.array(R); md = np.median(R, 0); lo_, hi_ = np.percentile(R, [25, 75], 0)
        S_ = np.array(d['meds']); sls = np.linalg.lstsq(np.c_[np.ones(m.sum()), 1 / n[m]], 1 / S_[m], rcond=None)[0][1]
        ax.axhline(1, color=INK, lw=1.2)
        ax.fill_between(n[m], lo_[m], hi_[m], color=col, alpha=.12, lw=0)
        ax.plot(n[m], (n / sls / S_)[m], color=MU, lw=1.8, ls=(0, (6, 4)))
        ax.plot(n[m], 1 + (b0 / sl) * n[m], color=col, lw=1.6, ls=(0, (1.5, 2)))
        ax.plot(n[m], md[m], color=col, lw=2.6)
        e = b0 / sl
        ax.text(0.05, 0.93, f'$\\varepsilon$ = {e * 1e3:+.1f}' + r'$\times10^{-3}$', transform=ax.transAxes, va='top', fontsize=10, color=col, fontweight='bold')
        ax.set_xlim(10, NC); ax.set_ylim(0.85, 1.25); ax.set_xticks([10, 20, 30, 40, 50])
        ax.set_xlabel(r'number of neurons $N$')
        ax.set_ylabel(r'$I_0N\,/\,I(N)$' if j == 0 else '')
        nh = f'≈ {d["nhalf"]}' if d['nhalf'] else '∞'
        ax.text(0.5, -0.42, f'{d["posfull"]}/{d["kfull"]} mice intercept > 0 · p = {d["pfull"]:.3f}\n' + r'$n_{1/2}$ ' + nh + ' (1/mean $q$)',
                transform=ax.transAxes, ha='center', va='top', fontsize=8.8, color=INK)
    # right: per-mouse q in all 8 areas
    ax = fig.add_subplot(gs[:, 3]); ax.grid(True, axis='x'); ax.grid(False, axis='y')
    rows = D['res']['base']; cmap = {'V1': V1C, 'PM': PMC, 'AM': AMC}
    for i, r in enumerate(rows):
        v = np.array(r['vals']); y = -i; c_ = cmap.get(r['a'], MU)
        jy = (((np.arange(len(v)) * 37) % 11) / 10 - 0.5) * 0.45
        inr = (v >= -10) & (v <= 10)
        ax.scatter(np.clip(v, -10, 10), y + jy, s=14, color=c_, alpha=.6 if inr.all() else .6, lw=0)
        ax.plot([r['med']] * 2, [y - .35, y + .35], color=INK, lw=3)
        ax.text(10.6, y, f"{r['pos']}/{r['n']}", va='center', fontsize=9, color=c_, fontweight='bold' if r['a'] in cmap else 'normal')
    ax.axvline(0, color=INK, lw=1.2)
    ax.axvspan(0, 10, color='#fbe9e4', lw=0, zorder=0)
    ax.text(5, 0.75, 'q > 0: saturates', ha='center', fontsize=9, color=RED, fontweight='bold')
    ax.set_yticks([-i for i in range(len(rows))]); ax.set_yticklabels([r['a'] for r in rows])
    for t, r in zip(ax.get_yticklabels(), rows):
        t.set_color(cmap.get(r['a'], MU)); t.set_fontweight('bold' if r['a'] in cmap else 'normal')
    ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
    ax.set_xlim(-10, 10); ax.set_ylim(-len(rows) + 0.4, 1.2); ax.set_xticks([-10, -5, 0, 5, 10])
    ax.set_xlabel('saturation strength per mouse\n' + r'$q=\varepsilon=b_0/\mathrm{slope}=1/n_{1/2}$  $(\times10^{-3})$')
    ax.set_title('All 8 areas: only V1 is consistently > 0', loc='left', fontsize=10.5)
    ax.text(1.0, -0.17, 'k/n = mice with q > 0; bar = median', transform=ax.transAxes, ha='right', fontsize=8.5, color=MU)
    fig.text(0.07, 0.985, 'Top: I(N) with saturation fit (grey = extrapolation).   Bottom: I₀N / I(N) = 1 + εN (flat = no saturation).   Right: ε per mouse.', fontsize=10.5, fontweight='bold')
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
    G = D['fig']; sp = G['spec_orig']
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.4))
    K = len(sp['lam'][1]); rk = np.arange(1, K + 1)
    ax = axs[0]
    ax.fill_between(rk, sp['lam'][0], sp['lam'][2], color=V1C, alpha=.18, lw=0); ax.plot(rk, sp['lam'][1], color=V1C, lw=2.2)
    ax.plot(1, sp['lam'][1][0], 'o', color=RED, ms=8)
    ax.annotate(r'$e_1$ holds ' + pc(sp['lam'][1][0]), (1, sp['lam'][1][0]), (9, -4), textcoords='offset points', color=RED, fontweight='bold')
    ax.set_yscale('log'); ax.set_ylim(0.004, 0.7); ax.set_xlim(1, K)
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.03, 0.1, 0.3])); ax.yaxis.set_minor_locator(NullLocator()); ax.yaxis.set_major_formatter(FuncFormatter(pc))
    ax.set_xticks([1, 10, 20, 30]); ax.set_xlabel(r'mode index $\alpha$'); ax.set_ylabel(r'variance share $\lambda_\alpha \,/\, \Sigma_\beta\, \lambda_\beta$')
    panel(ax, 'a', 'Noise eigenvalue spectrum')
    ax = axs[1]
    ax.axhline(0.46, color=MU, ls=(0, (5, 4)), lw=1.3); ax.text(K, 0.49, r'null ($e_1$)', ha='right', color=MU)
    ax.fill_between(rk, sp['cos'][0], sp['cos'][2], color=V1C, alpha=.18, lw=0); ax.plot(rk, sp['cos'][1], color=V1C, lw=2.2)
    ax.plot(1, sp['cos'][1][0], 'o', color=RED, ms=8)
    ax.annotate(r'$e_1$: ' + f"{sp['cos'][1][0]:.2f}", (1, sp['cos'][1][0]), (9, -4), textcoords='offset points', color=RED, fontweight='bold')
    ax.annotate(r'$e_2$: ' + f"{sp['cos'][1][1]:.2f}", (2, sp['cos'][1][1]), (8, 6), textcoords='offset points', color=V1C)
    ax.set_ylim(0, 1); ax.set_xlim(1, K); ax.set_yticks([0, .25, .5, .75, 1]); ax.set_xticks([1, 10, 20, 30])
    ax.set_xlabel(r'mode index $\alpha$'); ax.set_ylabel(r'$|\cos(e_\alpha, \beta)|$')
    panel(ax, 'b', r'Alignment with gain coupling $\beta$')
    ax = axs[2]
    S = np.array(G['scatter'], dtype=float)
    o = S[:, 2] == 0
    ax.scatter(S[o, 0], S[o, 1], s=8, color=MU, alpha=.45, lw=0, label=r'$e_2$–$e_{15}$')
    ax.scatter(S[~o, 0], S[~o, 1], s=16, color=RED, alpha=.85, lw=0, label=r'$e_1$ (30 mice)')
    ax.set_yscale('log'); ax.set_ylim(0.003, 0.8); ax.set_xlim(0, 0.35)
    ax.yaxis.set_major_locator(FixedLocator([0.01, 0.03, 0.1, 0.3])); ax.yaxis.set_minor_locator(NullLocator()); ax.yaxis.set_major_formatter(FuncFormatter(pc))
    ax.set_xticks([0, .1, .2, .3]); ax.xaxis.set_major_formatter(FuncFormatter(pc))
    ax.set_xlabel(r'signal share $(e_\alpha^\top \Delta\mu)^2 / \|\Delta\mu\|^2$'); ax.set_ylabel(r'variance share $\lambda_\alpha \,/\, \Sigma_\beta\, \lambda_\beta$')
    ax.legend(loc='lower right', handletextpad=0.2, fontsize=9)
    panel(ax, 'c', r'High variance $\neq$ signal')
    fig.tight_layout(w_pad=2)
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
    CA, CB, GREY, REDC = '#4a7ab0', '#8c76b0', '#8a969c', '#b4432f'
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
    ax.text(0.02, -0.045, '0 (no response)', fontsize=9, color=INK, va='top')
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
    ax.set_xlabel(r'mean-response axis $\hat m$  (1 = size of the mean response)'); ax.set_ylabel(r'signal axis $\hat s$')
    ax.set_title('d  Gain noise mostly moves responses along the mean axis,\n     not along the signal axis', loc='left', fontsize=11, fontweight='bold')
    # inset: zoom on the decomposition, same data coordinates
    zx = (corner[0] - 0.15, corner[0] + 0.05); zy = (corner[1] - 0.06, tip[1] + 0.025)
    ins = ax.inset_axes([0.035, 0.6, 0.33, 0.37])
    marks(ins, lw_dec=4.2, ra=0.006)
    ins.set_xlim(*zx); ins.set_ylim(*zy); ins.set_aspect('equal'); ins.set_xticks([]); ins.set_yticks([]); ins.grid(False)
    for sp in ins.spines.values():
        sp.set_visible(True); sp.set_color(MU); sp.set_linewidth(0.8)
    ins.text(corner[0] - 0.08, corner[1] - 0.008, 'along mean axis\n(harmless)', color=GREY, fontsize=8, ha='center', va='top', fontweight='bold')
    ins.text(corner[0] - 0.008, (corner[1] + tip[1]) / 2 - 0.006, 'along signal axis\n(limits information)', color=REDC, fontsize=8, ha='right', va='center', fontweight='bold')
    mark_inset(ax, ins, loc1=1, loc2=3, fc='none', ec=MU, lw=0.7)
    fig.canvas.draw()
    pm, pi = ax.get_window_extent(), ins.get_window_extent()
    mag = (pi.width / (ins.get_xlim()[1] - ins.get_xlim()[0])) / (pm.width / (ax.get_xlim()[1] - ax.get_xlim()[0]))
    ins.set_title(f'zoom ×{mag:.1f}', fontsize=8.5, color=MU, loc='left', pad=2)
    # e: share of the noise explained by the gain
    ax = fig.add_subplot(gs[1])
    rows = [('along\nmean axis', shm, nul[0], GREY), ('along\nsignal axis', shs, nul[1], REDC)]
    for i, (lab, v, n, c) in enumerate(rows):
        ax.barh(i, v, color=c, height=.45)
        ax.text(v + 0.012, i, f'{100 * v:.0f}%', va='center', fontsize=11, fontweight='bold', color=c)
        ax.plot([n, n], [i - .3, i + .3], color=INK, lw=1.2)
        ax.text(n + 0.01, i - .3, f'null {100 * n:.1f}%', fontsize=7.8, color=INK, va='bottom')
    ax.set_yticks([0, 1]); ax.set_yticklabels([r[0] for r in rows]); ax.set_ylim(1.6, -0.6); ax.tick_params(axis='y', length=0)
    ax.spines['left'].set_visible(False); ax.grid(False)
    ax.set_xlim(0, 0.5); ax.set_xticks([0, 0.25, 0.5]); ax.xaxis.set_major_formatter(FuncFormatter(lambda t, _: f'{100 * t:.0f}%'))
    ax.set_xlabel('noise variance explained\nby the gain')
    ax.set_title('e  Share of the noise', loc='left', fontsize=11, fontweight='bold')
    for ext, kw in (('png', dict(dpi=300)), ('pdf', {})):
        fig.savefig(OUT / f'sq1_plane.{ext}', bbox_inches='tight', pad_inches=0.06, **kw)
    plt.close(fig); print('wrote', OUT / 'sq1_plane.png/.pdf')
    print('CAPTION: (d) Real V1 noise in the plane of the mean-response axis m̂ and the signal axis ŝ of adjacent direction pairs '
          '(median over 30 mice and all pairs; 1 = size of the mean response). Ellipses: 2 SD of the trial-to-trial noise around each '
          'stimulus mean. Black arrows: displacement on trials with ĝ ±2 SD from its condition mean. Dashed lines: directions from zero response '
          f'through each mean. On stimulus B the push is split into its component along m̂ (grey) and along ŝ (red); inset ×{mag:.1f}. '
          f'(e) Share of the noise variance explained by the gain: {100 * shm:.0f}% along m̂, {100 * shs:.0f}% along ŝ; black ticks = the same '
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
def sq2b():
    T = D['three']; nn = np.array(T['n'])
    CR, CD, CS, CU = RED, PMC, V1C, MU
    med = lambda v: float(np.median(v))
    fig, axs = plt.subplots(2, 3, figsize=(11, 7.0))
    ax = axs[0, 0]; sc = T['sim_curves']
    ax.axhline(1, color=INK, lw=2); ax.plot(nn, sc['uncorr'], color=CU, lw=2)
    for k, c in [('reg', CR), ('div', CD), ('sub', CS)]:
        ax.plot(nn, sc[k + '_true'], color=c, lw=2.2); ax.plot(nn, sc[k + '_noisy'], color=c, lw=2.2, ls=(0, (6, 4)))
    ax.text(11, 1.008, 'truth', fontsize=9.5)
    for lab, y, c, dy in [('subtract', sc['sub_noisy'][12], CS, -0.035), ('divide', sc['div_true'][12], CD, 0.012),
                          ('regress', sc['reg_true'][12], CR, 0.012), ('uncorrected', sc['uncorr'][12], CU, -0.035)]:
        ax.text(22, y + dy, lab, color=c, fontweight='bold' if lab != 'uncorrected' else 'normal', fontsize=9.5)
    ax.text(10.5, 0.565, r'solid = true $g$ · dashed = noisy $\hat g$', color=MU, fontsize=9)
    ax.set_xlim(10, 35); ax.set_ylim(0.55, 1.06); ax.set_xticks([10, 20, 30]); ax.set_yticks([.6, .7, .8, .9, 1])
    ax.yaxis.set_major_formatter(FuncFormatter(pc)); ax.set_xlabel('neurons $n$'); ax.set_ylabel(r'$I(n) / I_{\mathrm{truth}}(n)$')
    panel(ax, 'a', 'Recovery of the information curve')

    def strip(ax, cols, vals, meds=None, names=None):
        for j, (c, v) in enumerate(zip(cols, vals)):
            ax.scatter([j + jit(i) for i in range(len(v))], v, s=11, color=c, alpha=.6, lw=0)
            m = med(v); ax.plot([j - .28, j + .28], [m, m], color=INK, lw=3)
            if meds and meds[j] is not None:
                ax.plot(j + .36, meds[j], 'D', mfc='white', mec=c, mew=1.8, ms=6)
        ax.set_xticks(range(len(names))); ax.set_xticklabels(names, fontsize=9 if len(names) > 3 else 10); ax.grid(False, axis='x')
        ax.set_xlim(-0.6, len(names) - 0.4)

    ax = axs[0, 1]; sq = T['sim_q']
    ax.axhline(med(sq['truth']), color=INK, ls=(0, (2, 3)), lw=1.2)
    strip(ax, [INK, CU, CR, CD, CS], [sq['truth'], sq['uncorr'], sq['reg_noisy'], sq['div_noisy'], sq['sub_noisy']],
          [None, None, med(sq['reg_true']), med(sq['div_true']), med(sq['sub_true'])], ['truth', 'uncorr.', 'regress', 'divide', 'subtract'])
    ax.set_ylim(-3, 11); ax.set_yticks([0, 4, 8]); ax.set_ylabel(Q3)
    ax.text(-0.5, 10.2, r'◇ = median with true $g$', color=MU, fontsize=9)
    panel(ax, 'b', r'Saturation $q$ (noisy $\hat g$)')
    ax = axs[0, 2]; ng = T['sim_ng']
    ax.axhline(0, color=INK, lw=1.2)
    strip(ax, [CR, CD, CS], [ng['reg'], ng['div'], ng['sub']], names=['regress', 'divide', 'subtract'])
    for j, v in enumerate([ng['reg'], ng['div'], ng['sub']]):
        m = med(v); ax.text(j, 8.8, '0.00' if abs(m) < 0.005 else ('+' if m >= 0 else '−') + f'{abs(m):.2f}', ha='center', fontweight='bold')
    ax.set_ylim(-1.5, 9.5); ax.set_yticks([0, 2, 4, 6, 8]); ax.set_ylabel(r'$q - q_{\mathrm{truth}}$ $(\times 10^{-3})$')
    panel(ax, 'c', 'Control: data with no gain')

    ax = axs[1, 0]; rc = T['real_curves']
    ax.axhline(1, color=INK, lw=1.2)
    for k, c in [('reg', CR), ('div', CD), ('sub', CS)]:
        ax.fill_between(nn, rc[k]['lo'], rc[k]['hi'], color=c, alpha=.15, lw=0); ax.plot(nn, rc[k]['med'], color=c, lw=2.4)
    for lab, k, c, dy in [('subtract', 'sub', CS, 0.02), ('divide', 'div', CD, -0.045), ('regress', 'reg', CR, 0.02)]:
        ax.text(34.6, rc[k]['med'][25] + dy, lab, ha='right', color=c, fontweight='bold', fontsize=9.5)
    ax.set_xlim(10, 35); ax.set_ylim(0.95, 1.5); ax.set_xticks([10, 20, 30])
    ax.set_yticks([1, 1.1, 1.2, 1.3, 1.4, 1.5]); ax.yaxis.set_major_formatter(FuncFormatter(lambda t, _: f'×{t:.1f}'))
    ax.set_xlabel('neurons $n$'); ax.set_ylabel(r'$I_{\mathrm{corr}}(n) / I_{\mathrm{raw}}(n)$')
    panel(ax, 'd', 'Information after correction')

    def pstrip(ax, top, keys, lo, hi, ticks, ylab, ref, show_med):
        cols = [CU, CR, CD, CS]
        V = [np.array(T[top][k], dtype=float) for k in keys]
        ax.axhline(0, color=MU, lw=1)
        if ref is not None:
            ax.axhline(ref, color=MU, lw=1, ls=(0, (4, 4)))
        for i in range(len(V[0])):
            ax.plot(range(len(V)), np.clip([v[i] for v in V], lo, hi), color=LINE, lw=1, zorder=1)
        for j, v in enumerate(V):
            inr = (v >= lo) & (v <= hi)
            ax.scatter(np.full(inr.sum(), j), v[inr], s=11, color=cols[j], alpha=.75, lw=0, zorder=3)
            if (~inr).any():
                ax.scatter(np.full((~inr).sum(), j), np.clip(v[~inr], lo, hi), s=22, facecolor='white', edgecolor=cols[j], lw=1.3, zorder=3, clip_on=False)
            m = med(v); ax.plot([j - .26, j + .26], [m, m], color=INK, lw=3, zorder=4)
        meds = [med(v) for v in V]
        names = ['raw', 'regress', 'divide', 'subtract']
        ax.set_xticks(range(4)); ax.grid(False, axis='x')
        ax.set_xticklabels([f'{n}\n{m:.2f}' for n, m in zip(names, meds)] if show_med else names)
        ax.set_xlim(-0.5, 3.5); ax.set_ylim(lo, hi); ax.set_yticks(ticks); ax.set_ylabel(ylab)

    pstrip(axs[1, 1], 'real_q', ['orig', 'reg', 'div', 'sub'], -8, 16, [-5, 0, 5, 10, 15], Q3, None, True)
    panel(axs[1, 1], 'e', r'Saturation $q$ per mouse')
    pstrip(axs[1, 2], 'fan', ['raw', 'reg', 'div', 'sub'], -0.6, 2.4, [0, 1, 2], 'fan (1 = full multiplicative)', 1, False)
    panel(axs[1, 2], 'f', 'Fan on the signal axis')
    fig.text(0.01, 1.0, 'Simulation (matched populations with / without gain; 30 template mice × 20 repetitions)', fontsize=10, color=MU, va='bottom')
    fig.text(0.01, 0.495, 'Real V1, 30 mice (plan C pipeline)', fontsize=10, color=MU, va='bottom')
    fig.tight_layout(h_pad=3.2, w_pad=2)
    save(fig, 'sq2b')


# ---------------------------------------------------------------- SQ3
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


# ---------------------------------------------------------------- comparison page strips
def strip_h(rows, lo, hi, ticks, xlab, name, w=5.6, notew=1.4, labw=0.9):
    h = 0.42 * len(rows) + 0.9
    fig, ax = plt.subplots(figsize=(w, h))
    ax.grid(True, axis='x'); ax.grid(False, axis='y'); ax.spines['left'].set_visible(False)
    ax.axvline(0, color=MU, lw=1)
    for i, r in enumerate(rows):
        y = -i; c = r.get('col') or MU
        v = np.array(r['vals'], dtype=float)
        jy = np.array([((k * 37) % 11) / 10 - 0.5 for k in range(len(v))]) * 0.4
        inr = (v >= lo) & (v <= hi)
        ax.scatter(v[inr], y + jy[inr], s=12, color=c, alpha=.5, lw=0)
        if (~inr).any():
            ax.scatter(np.clip(v[~inr], lo, hi), y + jy[~inr], s=20, facecolor='white', edgecolor=c, lw=1.2, clip_on=False)
        if r.get('med') is not None:
            ax.plot([r['med']] * 2, [y - .36, y + .36], color=INK, lw=3)
        if r.get('note'):
            ax.text(1.02, y, r['note'], transform=ax.get_yaxis_transform(), va='center', fontsize=9.5,
                    color=INK if r.get('col') else MU, fontweight='bold' if r.get('col') else 'normal')
    ax.set_yticks([-i for i in range(len(rows))]); ax.set_yticklabels([r['a'] for r in rows])
    for t, r in zip(ax.get_yticklabels(), rows):
        if r.get('col'):
            t.set_color(r['col']); t.set_fontweight('bold')
        else:
            t.set_color(MU)
    ax.tick_params(axis='y', length=0)
    ax.set_xlim(lo, hi); ax.set_ylim(-len(rows) + 0.4, 0.6); ax.set_xticks(ticks); ax.set_xlabel(xlab)
    save(fig, name)


def cmp():
    A = ABC
    colr = lambda a: V1C if a == 'V1' else (PMC if a == 'PM' else None)
    strip_h([{'a': r['a'], 'vals': r['vals'], 'med': r['med'], 'col': colr(r['a']), 'note': f"{r['pos']}/{r['n']}"} for r in A['base']],
            -10, 10, [-10, -5, 0, 5, 10], Q3, 'cmp_base', w=4.6)
    fp = lambda p: f'{p:.3f}' if p >= 0.001 else f'{p:.0e}'
    strip_h([{'a': r['a'], 'vals': r['slope'], 'med': r['med'], 'col': colr(r['a']), 'note': f"{r['pos']} · p {fp(r['pw'])}"} for r in A['B']],
            -8, 12, [-8, -4, 0, 4, 8, 12], r'slope of $1/R$ vs $N$ $(\times 10^{-3})$', 'cmp_slope', w=4.6)
    EN = {'÷ ĝ（除法）': r'$\div\,\hat g$ (division)', 'ĝ 回归': r'regress $\hat g$', '跑速回归': 'regress speed', '慢漂移': 'slow drift',
          '瞳孔回归': 'regress pupil', 'LGd 输入回归': 'regress LGd input'}
    rows = [{'a': r'A · $\div\,\hat g$', 'vals': A['dA']['norm'], 'col': V1C}, {'a': 'A · stationary only', 'vals': A['dA']['stat'], 'col': V1C}]
    rows += [{'a': 'C · ' + EN.get(c['f'], c['f']), 'vals': c['vals'], 'col': AMC} for c in A['C']]
    for r in rows:
        r['med'] = float(np.median(r['vals'])); r['note'] = f"{'+' if r['med'] > 0 else ''}{r['med']:.2f} ({len(r['vals'])} mice)"
    strip_h(rows, -8, 8, [-8, -4, 0, 4, 8], r'$\Delta q = q(\mathrm{after\ removal}) - q(\mathrm{raw})$, $\times 10^{-3}$;  < 0 = weaker saturation', 'cmp_remove', w=7.4)


if __name__ == '__main__':
    gain_schematic(); power(); howdrawn(); fig2(); nhalf(); sq1(); sq1_plane(); sq2(); sq2b(); sq3(); key(); cmp()
