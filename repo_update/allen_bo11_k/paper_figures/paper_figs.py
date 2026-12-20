"""Paper figures 2-6 (QDAFI paper, Typst), redrawn to journal standards.

Usage (from the repo root, allen_bo11_k/):
    python paper_figs.py [out_dir]          # default out_dir = paper_figs/
Writes fig2_noise_mode.svg ... fig6_saturation.svg (vector, text as outlines, so the
look does not depend on installed fonts).

Final sizes are the sizes used in the paper, so nothing is scaled down in Typst:
    full width (outside #columns):  7.2 in  -> Fig 2, Fig 4, Fig 6
    one column (inside #columns):   3.5 in  -> Fig 3, Fig 5
Text: 8 pt labels, 7 pt ticks/legends/annotations, 9 pt bold lowercase panel letters.
Font: Arial (Liberation Sans if Arial is absent; same metrics) to match the cetz Fig 1.
Colours (Okabe-Ito, colour-blind safe), one colour per correction across all figures:
    original grey, regression vermillion, uniform division blue,
    neuron-specific division reddish purple, stimulus-dependent subtraction bluish green.

Inputs (read-only, same files as src/nds/site/make_site_figs.py and make_ana_figs.py):
    src/nds/site/main_data.json                    Fig 2
    results/prof/mk/sub_real_<sid>.json            Fig 3, Fig 6
    results/prof/gainmodel_per_mouse.csv, results/prof/gainmodel/gm_<sid>.json   Fig 4
    results/prof/mk/{sim_mk,sim_sub,sim_sub2}_<sid>.json                         Fig 5
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parent
if not (ROOT / "results/prof").exists():          # allow running from anywhere inside the repo
    ROOT = Path.cwd()
NR = ROOT / "results/prof"
SITE = ROOT / "src/nds/site"

FULL, COL = 7.2, 3.5                                # inches
INK, MUTE, GRID = "#000000", "#555555", "#E3E3E3"
C = {"orig": "#7A7A7A", "reg": "#D55E00", "div": "#0072B2", "nsdiv": "#CC79A7",
     "sub": "#009E73", "mode": "#333333"}
EDGE_NSDIV = "#8A4A72"                              # darker outline so the pale purple reaches 3:1

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic",
    "mathtext.bf": "sans:bold", "mathtext.sf": "sans",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "axes.titleweight": "normal",
    "axes.titlelocation": "left", "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.direction": "out", "ytick.direction": "out",
    "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": INK,
    "legend.frameon": False, "lines.linewidth": 1.0, "lines.solid_capstyle": "round",
    "svg.fonttype": "path", "pdf.fonttype": 42, "savefig.dpi": 600,
    "savefig.bbox": "tight", "hatch.color": "white", "hatch.linewidth": 0.5, "savefig.pad_inches": 0.02, "figure.dpi": 150,
})
ANN = 7                                              # annotation size (one step below 8)


def letter(ax, s, dx=-0.16, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


def jl(p):
    return json.loads(Path(p).read_text())


def pct(v, _=None):
    return f"{v * 100:g}%"


def fmt_p(p):
    m, e = f"{p:.1e}".split("e")
    return rf"$P = {m}\times10^{{{int(e)}}}$" if p < 1e-3 else f"$P = {p:.3f}$"


SIDS = sorted(p.stem.split("_")[-1] for p in (NR / "mk").glob("sub_real_*.json"))
QK = {"orig": "orig", "reg": "reg", "div": "div", "nsdiv": "div10eb", "sub": "sub10eb"}
Q_LABEL = "(10$^{-3}$ neuron$^{-1}$)"


def real_load():
    return {s: jl(NR / "mk" / f"sub_real_{s}.json") for s in SIDS}


# ---------------------------------------------------------------- Fig 2: dominant noise mode
def fig2():
    D = jl(SITE / "main_data.json")
    sp = D["fig"]["spec_orig"]; res = D["res"]["sq1"]
    lam, cos = np.array(sp["lam"]), np.array(sp["cos"])      # rows: 25th, 50th, 75th percentile over 30 mice
    nul = np.array(res["null"]); K = lam.shape[1]; k = np.arange(1, K + 1)
    fig, axs = plt.subplots(1, 3, figsize=(FULL, 2.15), gridspec_kw=dict(wspace=0.42))

    ax = axs[0]
    ax.fill_between(k, lam[0], lam[2], color=C["mode"], alpha=.18, lw=0)
    ax.plot(k, lam[1], color=C["mode"], lw=1.3)
    ax.plot(1, lam[1, 0], "o", color=INK, ms=4, zorder=5, clip_on=False)
    ax.annotate(f"$e_1$: {lam[1, 0] * 100:.0f}%", (1, lam[1, 0]), (6, -1), textcoords="offset points", fontsize=ANN, va="center")
    ax.set_yscale("log"); ax.set_ylim(0.002, 1.0); ax.set_xlim(0.5, K + 0.5)
    ax.yaxis.set_major_locator(FixedLocator([0.003, 0.01, 0.03, 0.1, 0.3])); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(pct)); ax.set_xticks([1, 10, 20, 30])
    ax.set_xlabel(r"Noise mode $\alpha$"); ax.set_ylabel("Share of noise variance")
    ax.set_title("Noise eigenvalue spectrum"); letter(ax, "a", dx=-0.3)

    ax = axs[1]
    nq = np.percentile(nul, [25, 50, 75])
    ax.axhspan(nq[0], nq[2], color="#BDBDBD", alpha=.35, lw=0)
    ax.axhline(nq[1], color=MUTE, lw=0.9, ls=(0, (4, 3)))
    ax.text(K, nq[2] + 0.02, f"shuffled $\\hat g$: {nq[1]:.2f}", ha="right", va="bottom", fontsize=ANN, color=MUTE)
    ax.fill_between(k, cos[0], cos[2], color=C["mode"], alpha=.18, lw=0)
    ax.plot(k, cos[1], color=C["mode"], lw=1.3)
    ax.plot(1, cos[1, 0], "o", color=INK, ms=4, zorder=5, clip_on=False)
    ax.annotate(f"$e_1$: {cos[1, 0]:.2f}", (1, cos[1, 0]), (6, 0), textcoords="offset points", fontsize=ANN, va="center")
    ax.set_ylim(0, 1.02); ax.set_xlim(0.5, K + 0.5); ax.set_xticks([1, 10, 20, 30]); ax.set_yticks([0, .25, .5, .75, 1])
    ax.set_xlabel(r"Noise mode $\alpha$"); ax.set_ylabel(r"Alignment $|\cos(e_\alpha, \beta)|$")
    ax.set_title(r"Alignment with gain coupling $\beta$"); letter(ax, "b", dx=-0.3)

    ax = axs[2]
    S = np.array(D["fig"]["scatter"], dtype=float); o = S[:, 2] == 0
    ax.scatter(S[o, 0], S[o, 1], s=5, color="#9A9A9A", alpha=.6, lw=0, label=r"$e_2$–$e_{15}$")
    ax.scatter(S[~o, 0], S[~o, 1], s=9, color=INK, lw=0, label=r"$e_1$")
    ax.set_yscale("log"); ax.set_ylim(0.002, 1.0); ax.set_xlim(-0.01, 0.36)
    ax.yaxis.set_major_locator(FixedLocator([0.003, 0.01, 0.03, 0.1, 0.3])); ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_formatter(FuncFormatter(pct)); ax.set_xticks([0, .1, .2, .3]); ax.xaxis.set_major_formatter(FuncFormatter(pct))
    ax.set_xlabel(r"Share of signal, $(e_\alpha^{\top}\Delta\mu)^2/\|\Delta\mu\|^2$")
    ax.set_ylabel(r"Share of noise variance")
    ax.legend(loc="lower right", handletextpad=0.1, borderaxespad=0.2, markerscale=1.4)
    ax.set_title("Variance versus signal"); letter(ax, "c", dx=-0.3)
    return fig


# ---------------------------------------------------------------- Fig 3: naive corrections
def fig3(Rl):
    keys = ["orig", "reg", "div"]
    Q = np.array([[Rl[s]["q"][QK[m]] for m in keys] for s in SIDS]) * 1e3
    lo, hi = -8, 12.6
    fig, ax = plt.subplots(figsize=(COL, 2.55))
    for row in Q:
        ax.plot(range(3), np.clip(row, lo, hi), color="#CFCFCF", lw=0.6, zorder=1)
    for j, m in enumerate(keys):
        v = Q[:, j]; inr = (v >= lo) & (v <= hi)
        ax.scatter(np.full(inr.sum(), j), v[inr], s=9, color=C[m], lw=0, zorder=2)
        ax.scatter(np.full((~inr).sum(), j), np.clip(v[~inr], lo, hi), s=12, facecolor="white", edgecolor=C[m], lw=0.8, zorder=2, clip_on=False)
        ax.plot([j - .22, j + .22], [np.median(v)] * 2, color=INK, lw=1.8, zorder=3)
    up = int((Q[:, 1] > Q[:, 0]).sum()); dn = int((Q[:, 2] < Q[:, 0]).sum())
    for j, s in enumerate([f"{np.median(Q[:, 0]):.2f}", f"{np.median(Q[:, 1]):.2f}\nhigher in {up}/30",
                           f"{np.median(Q[:, 2]):.2f}\nlower in {dn}/30"]):
        ax.text(j, hi + 0.9, s, ha="center", va="bottom", fontsize=ANN)
    ax.text(-0.5, hi + 0.9, "median", ha="right", va="bottom", fontsize=ANN, color=MUTE)
    ax.axhline(0, color=MUTE, lw=0.5, zorder=0)
    ax.set_xticks(range(3)); ax.set_xticklabels(["Original", "Regression\non $\\hat g$", "Uniform\ndivision by $\\hat g$"])
    ax.set_xlim(-0.45, 2.45); ax.set_ylim(lo, hi); ax.set_yticks([-5, 0, 5, 10])
    ax.set_ylabel("Saturation strength $q$\n" + Q_LABEL)
    ax.text(-0.42, lo + 0.3, "↓ weaker saturation", ha="left", va="bottom", fontsize=ANN, color=MUTE)
    fig._stats = dict(up=up, dn=dn, p_reg=wilcoxon(Q[:, 1] - Q[:, 0]).pvalue, p_div=wilcoxon(Q[:, 2] - Q[:, 0]).pvalue,
                      off=Q[~((Q >= lo) & (Q <= hi)).all(1)].round(1).tolist())
    return fig


# ---------------------------------------------------------------- Fig 4: gain model
def fig4():
    df = pd.read_csv(NR / "gainmodel_per_mouse.csv")
    order = ["ADD", "K1", "KC", "MULT", "MIX"]
    lab = ["Additive\n($\\beta_i$)", "Uniform\n($k_i = 1$)", "Common\n($k$)", "Neuron-\nspecific ($k_i$)", "Mixed\n($k_i + \\beta_i$)"]
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.45), gridspec_kw=dict(width_ratios=[1.15, 1], wspace=0.3))
    ax = axs[0]
    V = df[order].to_numpy()
    for row in V:
        ax.plot(range(5), row, color="#D6D6D6", lw=0.6, zorder=1)
    for j in range(5):
        ax.scatter(np.full(len(V), j), V[:, j], s=8, color="#6E6E6E", lw=0, zorder=2)
        md = np.median(V[:, j]); ax.plot([j - .24, j + .24], [md, md], color=INK, lw=1.8, zorder=3)
        ax.text(j, 0.452, f"{md:.2f}", ha="center", va="bottom", fontsize=ANN)
    sh = df[[f"shuf_{m}" for m in order]].median().to_numpy()
    ax.plot(range(5), sh, "x", color=MUTE, ms=4.5, mew=1.0, zorder=3)
    ax.set_xticks(range(5)); ax.set_xticklabels(lab); ax.set_xlim(-0.5, 4.5); ax.set_ylim(-0.07, 0.45)
    ax.set_ylabel("Cross-validated $R^2$\n(within-condition variability)")
    ax.text(4, 0.025, "shuffled $\\hat g$", ha="center", va="bottom", fontsize=ANN, color=MUTE)
    ax.set_title("Gain model comparison", pad=12); letter(ax, "a", dx=-0.16, dy=1.08)

    ax = axs[1]
    G = [jl(NR / "gainmodel" / f"gm_{s}.json") for s in df.session.astype(str)]
    cr = np.array([g["curve_b_mu"] for g in G])                     # mice x quintiles x (mu, b)
    for key, c, lb, mk in (("ADD", C["reg"], "simulated additive", "s"), ("MULT", C["nsdiv"], "simulated multiplicative ($k_i$)", "D")):
        cs = np.array([g["sim"]["rel"][key]["curve_b_mu"] for g in G])
        ax.plot(cs[:, :, 0].mean(0), cs[:, :, 1].mean(0), ls=(0, (3, 2)), marker=mk, color=c, lw=1.0, ms=3, label=lb,
                mec=EDGE_NSDIV if key == "MULT" else c)
    mu, b = cr[:, :, 0].mean(0), cr[:, :, 1].mean(0); se = cr[:, :, 1].std(0, ddof=1) / np.sqrt(len(cr))
    ax.fill_between(mu, b - se, b + se, color=INK, alpha=.15, lw=0)
    ax.plot(mu, b, "o-", color=INK, lw=1.4, ms=3.5, label="real V1 (mean ± s.e.m.)", zorder=5)
    ax.set_xlabel(r"Condition mean rate $\mu_i(s)$ (Hz)")
    ax.set_ylabel(r"Gain slope $b_i(s)$ (Hz per unit $\hat g$)")
    ax.legend(loc="upper left", handlelength=2.2)
    rho = df.rho_b_mu
    ax.text(0.98, 0.04, f"within-neuron $\\rho(b, \\mu) > 0$ in {(rho > 0).sum()}/30 mice\n"
                        f"median $\\rho$ = {rho.median():.2f}", transform=ax.transAxes, ha="right", va="bottom", fontsize=ANN)
    ax.margins(x=0.04, y=0.06)
    ax.set_title("Gain slope versus firing rate", pad=12); letter(ax, "b", dx=-0.14, dy=1.08)
    d1 = df.MULT - df.ADD; d2 = df.MIX - df.MULT
    fig._stats = dict(med=df[order].median().round(3).to_dict(), mult_gt_add=int((d1 > 0).sum()), p_mult_add=wilcoxon(d1).pvalue,
                      mix_gt_mult=int((d2 > 0).sum()), dR2_mix=float(d2.median()), p_mix=wilcoxon(d2).pvalue,
                      rho_pos=int((rho > 0).sum()), rho_med=float(rho.median()), p_rho=wilcoxon(rho).pvalue)
    return fig


# ---------------------------------------------------------------- Fig 5: simulation benchmark
def fig5():
    S = {s: tuple(jl(NR / "mk" / f"{f}_{s}.json") for f in ("sim_mk", "sim_sub", "sim_sub2")) for s in SIDS}
    get = lambda s, fk: S[s][fk[0]]["err"][fk[1]]
    conds = [("Gaussian", {"div": (0, "div_noisy"), "nsdiv": (2, "div10eb_noisy"), "sub": (2, "sub10eb_noisy")}),
             ("Poisson-\nlike", {"div": (0, "P_div_noisy"), "nsdiv": (2, "P_div10eb_noisy"), "sub": (2, "P_sub10eb_noisy")}),
             ("Fully\nmultiplicative", {"div": (1, "M_div_noisy"), "nsdiv": (2, "M_div10eb_noisy"), "sub": (2, "M_sub10eb_noisy")}),
             ("Cross-area\n$\\hat g$", {"div": (0, "div_cross"), "nsdiv": (2, "div10eb_cross"), "sub": (2, "sub10eb_cross")})]
    meth = [("div", "Uniform division", None), ("nsdiv", "Neuron-specific division", "//////"), ("sub", "Stimulus-dependent subtraction", None)]
    # per-mouse signed error of I(N) at the full simulated N (mean over 20 repetitions); all are underestimates, so plot -error
    E = np.array([[[-np.mean([e["end"] for e in get(s, fk[m])]) * 100 for s in SIDS] for m, _, _ in meth] for _, fk in conds])
    fig, ax = plt.subplots(figsize=(COL, 2.6))
    ax.axvspan(0.5, 1.5, color="#EDEDED", lw=0, zorder=0)
    ax.axvline(2.5, color=MUTE, lw=0.6, ls=(0, (3, 3)))
    ax.text(1, 59, "closest to V1\n($\\gamma \\approx 1.22$)", ha="center", va="top", fontsize=ANN)
    ax.text(3, 59, "noisier $\\hat g$", ha="center", va="top", fontsize=ANN)
    w = 0.26
    for j, (m, lb, hatch) in enumerate(meth):
        x = np.arange(4) + (j - 1) * w
        md = np.median(E[:, j], 1); q1, q3 = np.percentile(E[:, j], [25, 75], 1)
        ax.bar(x, md, width=w * 0.9, color=C[m], edgecolor=EDGE_NSDIV if m == "nsdiv" else C[m], lw=0.5,
               hatch=hatch, label=lb, zorder=2)
        ax.errorbar(x, md, yerr=[md - q1, q3 - md], fmt="none", ecolor=INK, elinewidth=0.6, capsize=1.2, capthick=0.6, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels([c[0] for c in conds]); ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 60); ax.set_yticks([0, 10, 20, 30, 40, 50])
    ax.set_ylabel("Information underestimate (%)")
    ax.text(-0.45, 59, "lower = better", ha="left", va="top", fontsize=ANN, color=MUTE)
    ax.legend(loc="upper left", bbox_to_anchor=(-0.02, 0.9), handlelength=1.2, labelspacing=0.3)
    fig._stats = {c[0].replace("\n", " "): {m: round(float(np.median(E[i, j])), 1) for j, (m, _, _) in enumerate(meth)} for i, c in enumerate(conds)}
    return fig


# ---------------------------------------------------------------- Fig 6: saturation before / after
def fig6(Rl):
    fig, axs = plt.subplots(1, 2, figsize=(FULL, 2.75), gridspec_kw=dict(wspace=0.32, width_ratios=[1.3, 1]))
    ax = axs[0]
    sel = [s for s in SIDS if Rl[s]["N"] >= 50]
    n = np.arange(1, 51); xs = np.geomspace(1, 5000, 120)
    ax.axvspan(1, 50, color="#F2F2F2", lw=0, zorder=0)
    ax.text(7, 3500, "measured", ha="center", va="center", fontsize=ANN, color=MUTE)
    res = {}
    boot = np.random.default_rng(0).integers(0, len(SIDS), (10000, len(SIDS)))
    for m in ("orig", "sub"):
        Cv = np.array([Rl[s]["curves"][QK[m]][:50] for s in sel])
        l, md, h = np.percentile(Cv, [25, 50, 75], 0)
        ax.fill_between(n, l, h, color=C[m], alpha=.2, lw=0); ax.plot(n, md, color=C[m], lw=1.4)
        qv = np.array([Rl[s]["q"][QK[m]] for s in SIDS]); qm = float(np.median(qv))
        qb = np.percentile(np.median(qv[boot], 1), [2.5, 97.5])
        ci = (float(1 / qb[1]), float(1 / qb[0]) if qb[0] > 0 else None)
        x = 1 / n[9:] + qm; ic = float((x * (1 / md[9:])).sum() / (x * x).sum())     # 1/I = (1/c)(1/N + q), c fitted with q fixed
        res[m] = dict(q_med=qm, nhalf=1 / qm, ci=ci)
        ax.plot(xs, (1 / ic) * xs / (1 + qm * xs), color=C[m], ls=(0, (4, 3)), lw=1.1)
        nh = 1 / qm; yh = 0.5 * (1 / ic) / qm
        ax.plot(nh, yh, "o", color=C[m], ms=4, zorder=5)
        ax.plot([nh, nh], [1, yh], color=C[m], ls=(0, (1.5, 1.5)), lw=0.8, zorder=4)
    n0, n1 = res["orig"]["nhalf"], res["sub"]["nhalf"]
    ax.annotate("", xy=(n1, 1.6), xytext=(n0, 1.6), arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8, shrinkA=0, shrinkB=0, mutation_scale=6))
    ax.text(n0 / 1.15, 1.6, f"$n_{{1/2}}$: {n0:,.0f} → {n1:,.0f} (×{n1 / n0:.1f})", ha="right", va="center", fontsize=ANN)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1, 5000); ax.set_ylim(1, 6000)
    tk = lambda t, _: (f"{t / 1000:g}k" if t >= 1000 else f"{t:g}")
    ax.xaxis.set_major_formatter(FuncFormatter(tk)); ax.yaxis.set_major_formatter(FuncFormatter(tk))
    ax.set_xlabel("Number of neurons $N$"); ax.set_ylabel("Linear Fisher information $I(N)$ (rad$^{-2}$)")
    ax.legend([Line2D([], [], color=C["orig"], lw=1.4), Line2D([], [], color=C["sub"], lw=1.4), Line2D([], [], color=MUTE, ls=(0, (4, 3)), lw=1.1)],
              ["original", "after subtraction", "saturation model\n(extrapolated)"], loc="upper left", bbox_to_anchor=(0.0, 0.93), handlelength=1.8)
    ax.set_title(f"Information versus population size ({len(sel)} mice with $N \\geq 50$)"); letter(ax, "a", dx=-0.13)

    ax = axs[1]
    q0 = np.array([Rl[s]["q"]["orig"] for s in SIDS]) * 1e3; q1 = np.array([Rl[s]["q"]["sub10eb"] for s in SIDS]) * 1e3
    lo, hi = -8, 13
    ax.plot([lo, hi], [lo, hi], color=MUTE, lw=0.7, zorder=1)
    ax.axhline(0, color=MUTE, lw=0.4, ls=(0, (2, 2)), zorder=0); ax.axvline(0, color=MUTE, lw=0.4, ls=(0, (2, 2)), zorder=0)
    below = q1 < q0
    for x, y, bl in zip(q0, q1, below):
        cx, cy = np.clip(x, lo, hi), np.clip(y, lo, hi); clip = (cx, cy) != (x, y); col = C["sub"] if bl else C["orig"]
        ax.plot(cx, cy, "o", ms=3.6, mfc="white" if clip else col, mec=col, mew=0.8, clip_on=False, zorder=3)
        if clip:
            ax.text(hi - 1.3, hi - 0.5, f"original $q$ = {x:.1f} →", ha="right", va="center", fontsize=ANN)
    p = wilcoxon(q1 - q0).pvalue
    ax.text(hi - 0.4, lo + 0.4, f"{below.sum()}/30 mice below the diagonal\nmedian {np.median(q0):.2f} → {np.median(q1):.2f}\n"
            + fmt_p(p) + " (Wilcoxon)", ha="right", va="bottom", fontsize=ANN)
    ax.legend([Line2D([], [], ls="none", marker="o", ms=3.6, color=C["sub"]), Line2D([], [], ls="none", marker="o", ms=3.6, color=C["orig"])],
              [f"$q$ lower ({below.sum()})", f"$q$ higher ({(~below).sum()})"], loc="upper left", handletextpad=0.1, borderaxespad=0.2)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xticks([-5, 0, 5, 10]); ax.set_yticks([-5, 0, 5, 10])
    ax.set_xlabel("Original $q$ " + Q_LABEL); ax.set_ylabel("$q$ after subtraction " + Q_LABEL)
    ax.set_title("Saturation strength per mouse"); letter(ax, "b", dx=-0.3)
    r = np.array([Rl[s]["I_end"]["sub10eb"] / Rl[s]["I_end"]["orig"] for s in SIDS])
    fig._stats = dict(fit={k: {kk: (round(vv, 1) if isinstance(vv, float) else vv) for kk, vv in v.items()} for k, v in res.items()},
                      below=int(below.sum()), p=p, info_ratio=float(np.median(r)), p_info=wilcoxon(r - 1).pvalue, n_sel=len(sel))
    return fig


FIGS = {"fig2_noise_mode": (fig2, FULL), "fig3_naive_corrections": (fig3, COL), "fig4_gain_model": (fig4, FULL),
        "fig5_simulation": (fig5, COL), "fig6_saturation": (fig6, FULL)}


def build(name, Rl):
    f, target = FIGS[name]
    fig = f(Rl) if name in ("fig3_naive_corrections", "fig6_saturation") else f()
    for _ in range(4):                       # make the saved (tight) width equal the width used in the paper
        w = fig.get_tightbbox(fig.canvas.get_renderer()).width
        if abs(w - target) < 0.01:
            break
        fig.set_size_inches(fig.get_figwidth() + (target - w), fig.get_figheight())
    return fig


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "paper_figs"); out.mkdir(parents=True, exist_ok=True)
    Rl = real_load()
    for name in FIGS:
        fig = build(name, Rl)
        fig.savefig(out / f"{name}.svg")
        print(name, getattr(fig, "_stats", ""))
        plt.close(fig)
