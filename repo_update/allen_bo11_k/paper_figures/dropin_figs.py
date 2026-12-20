"""Drop-in replacements for the Typst project (main.typ), sized to the slots they fill.

    fig4.png  -> Figure 3, panel d  (grid cell: 70% block of 7.2 in, two columns, 8 pt gutter -> 2.46 in wide)
    fig5.png  -> Figure 4, panels a-b (77% block of 7.2 in -> 5.54 in wide)

Drawn at their printed width, so text prints at 7-8 pt. Keys sit outside the axes (below), per the team's request.
Run from allen_bo11_k/:  python dropin_figs.py [out_dir]
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parent
if not (ROOT / "results/prof").exists():
    ROOT = Path.cwd()
NR = ROOT / "results/prof"

W_3D = 0.70 * 7.2 / 2 - 4 / 72          # 2.46 in
W_4AB = 0.77 * 7.2                      # 5.54 in
INK, MUTE = "#000000", "#555555"
C = {"orig": "#7A7A7A", "div": "#0072B2", "nsdiv": "#CC79A7", "sub": "#009E73"}
EDGE_NSDIV = "#8A4A72"

plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic", "mathtext.bf": "sans:bold",
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "axes.titleweight": "normal", "axes.titlelocation": "left",
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
    "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "lines.linewidth": 1.0,
    "hatch.color": "white", "hatch.linewidth": 0.5, "savefig.dpi": 600, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
})
ANN = 7
SIDS = sorted(p.stem.split("_")[-1] for p in (NR / "mk").glob("sub_real_*.json"))


def jl(p):
    return json.loads(Path(p).read_text())


def fit_width(fig, target):
    for _ in range(5):
        w = fig.get_tightbbox(fig.canvas.get_renderer()).width
        if abs(w - target) < 0.01:
            break
        fig.set_size_inches(fig.get_figwidth() + (target - w), fig.get_figheight())
    return fig


# ------------------------------------------------ Figure 3d: simulation benchmark (replaces fig4.png)
def fig3d():
    S = {s: tuple(jl(NR / "mk" / f"{f}_{s}.json") for f in ("sim_mk", "sim_sub", "sim_sub2")) for s in SIDS}
    get = lambda s, fk: S[s][fk[0]]["err"][fk[1]]
    conds = [("Gaussian", {"div": (0, "div_noisy"), "nsdiv": (2, "div10eb_noisy"), "sub": (2, "sub10eb_noisy")}),
             ("Poisson-\nlike", {"div": (0, "P_div_noisy"), "nsdiv": (2, "P_div10eb_noisy"), "sub": (2, "P_sub10eb_noisy")}),
             ("Fully\nmult.", {"div": (1, "M_div_noisy"), "nsdiv": (2, "M_div10eb_noisy"), "sub": (2, "M_sub10eb_noisy")}),
             ("Cross-\narea $\\hat g$", {"div": (0, "div_cross"), "nsdiv": (2, "div10eb_cross"), "sub": (2, "sub10eb_cross")})]
    meth = [("div", "Uniform division", None), ("nsdiv", "Neuron-specific division", "//////"), ("sub", "Subtraction", None)]
    E = np.array([[[-np.mean([e["end"] for e in get(s, fk[m])]) * 100 for s in SIDS] for m, _, _ in meth] for _, fk in conds])
    fig, ax = plt.subplots(figsize=(W_3D, 1.75))
    ax.axvspan(0.5, 1.5, color="#EDEDED", lw=0, zorder=0)
    ax.axvline(2.5, color=MUTE, lw=0.6, ls=(0, (3, 3)))
    w = 0.27
    for j, (m, lb, hatch) in enumerate(meth):
        x = np.arange(4) + (j - 1) * w
        md = np.median(E[:, j], 1); q1, q3 = np.percentile(E[:, j], [25, 75], 1)
        ax.bar(x, md, width=w * 0.9, color=C[m], edgecolor=EDGE_NSDIV if m == "nsdiv" else C[m], lw=0.5, hatch=hatch, label=lb, zorder=2)
        ax.errorbar(x, md, yerr=[md - q1, q3 - md], fmt="none", ecolor=INK, elinewidth=0.6, capsize=1.0, capthick=0.6, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels([c[0] for c in conds]); ax.set_xlim(-0.5, 3.5)
    ax.set_ylim(0, 52); ax.set_yticks([0, 10, 20, 30, 40, 50])
    ax.set_ylabel("Information\nunderestimate (%)")
    ax.set_title("Simulated information recovery")
    ax.legend(loc="upper center", bbox_to_anchor=(0.42, -0.33), ncol=2, handlelength=1.1, columnspacing=0.8, labelspacing=0.25, borderaxespad=0)
    fig._stats = {c[0].replace("\n", " "): [round(float(np.median(E[i, j])), 1) for j in range(3)] for i, c in enumerate(conds)}
    return fig


# ------------------------------------------------ Figure 4a-b: saturation (replaces fig5.png)
QK = {"orig": "orig", "sub": "sub10eb"}
QU = "(10$^{-3}$ neuron$^{-1}$)"


def fig4ab():
    Rl = {s: jl(NR / "mk" / f"sub_real_{s}.json") for s in SIDS}
    fig, axs = plt.subplots(1, 2, figsize=(W_4AB, 2.35), gridspec_kw=dict(wspace=0.38, width_ratios=[1.35, 1]))
    # ---- a
    ax = axs[0]
    sel = [s for s in SIDS if Rl[s]["N"] >= 50]
    n = np.arange(1, 51); xs = np.geomspace(1, 5000, 120)
    ax.axvspan(1, 50, color="#F2F2F2", lw=0, zorder=0)
    res = {}
    for m in ("orig", "sub"):
        Cv = np.array([Rl[s]["curves"][QK[m]][:50] for s in sel])
        l, md, h = np.percentile(Cv, [25, 50, 75], 0)
        ax.fill_between(n, l, h, color=C[m], alpha=.2, lw=0); ax.plot(n, md, color=C[m], lw=1.4)
        qm = float(np.median([Rl[s]["q"][QK[m]] for s in SIDS]))
        x = 1 / n[9:] + qm; ic = float((x * (1 / md[9:])).sum() / (x * x).sum())
        ax.plot(xs, (1 / ic) * xs / (1 + qm * xs), color=C[m], ls=(0, (4, 3)), lw=1.1)
        nh = 1 / qm; yh = 0.5 * (1 / ic) / qm; res[m] = nh
        ax.plot(nh, yh, "o", color=C[m], ms=4, zorder=5)
        ax.plot([nh, nh], [1, yh], color=C[m], ls=(0, (1.5, 1.5)), lw=0.8, zorder=4)
    ax.text(res["orig"] / 1.08, 1.25, f"{res['orig']:.0f}", ha="right", va="bottom", fontsize=ANN, color=INK)
    ax.text(res["sub"] * 1.08, 1.25, f"{res['sub']:.0f}", ha="left", va="bottom", fontsize=ANN, color=INK)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1, 5000); ax.set_ylim(1, 6000)
    tk = lambda t, _: (f"{t / 1000:g}k" if t >= 1000 else f"{t:g}")
    ax.xaxis.set_major_formatter(FuncFormatter(tk)); ax.yaxis.set_major_formatter(FuncFormatter(tk))
    ax.set_xlabel("Number of neurons $N$"); ax.set_ylabel("Linear Fisher information $I(N)$ (rad$^{-2}$)")
    ax.set_title("Fisher information: original vs. subtraction")
    ax.text(-0.2, 1.03, "a", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
    hA = [Line2D([], [], color=C["orig"], lw=1.4), Line2D([], [], color=C["sub"], lw=1.4),
          Patch(facecolor="#7A7A7A", alpha=.25, lw=0), Line2D([], [], color=MUTE, ls=(0, (4, 3)), lw=1.1),
          Line2D([], [], ls=(0, (1.5, 1.5)), marker="o", color=MUTE, ms=3.5, lw=0.8), Patch(facecolor="#F2F2F2", edgecolor="#BDBDBD", lw=0.4)]
    lA = ["original, median", "after subtraction, median", "IQR (23 mice, $N \\geq 50$)", "saturation model (extrapolated)",
          "$n_{1/2} = 1/\\mathrm{median}\\,q$", "recorded range"]
    ax.legend(hA, lA, loc="upper left", bbox_to_anchor=(-0.22, -0.24), ncol=2, handlelength=1.8, columnspacing=1.0, labelspacing=0.3, borderaxespad=0)
    # ---- b
    ax = axs[1]
    q0 = np.array([Rl[s]["q"]["orig"] for s in SIDS]) * 1e3; q1 = np.array([Rl[s]["q"]["sub10eb"] for s in SIDS]) * 1e3
    qs = np.array([np.mean(Rl[s]["shuf"]["sub10eb"]["q"]) for s in SIDS]) * 1e3
    lo, hi = -8, 13
    ax.plot([lo, hi], [lo, hi], color=MUTE, lw=0.7, zorder=1)
    ax.axhline(0, color=MUTE, lw=0.4, ls=(0, (2, 2)), zorder=0); ax.axvline(0, color=MUTE, lw=0.4, ls=(0, (2, 2)), zorder=0)
    for y, mk, col, ms, z in ((qs, "D", "#9A9A9A", 3.0, 2), (q1, "o", C["sub"], 3.6, 3)):
        for xv, yv in zip(q0, y):
            cx, cy = np.clip(xv, lo, hi), np.clip(yv, lo, hi); clip = (cx, cy) != (xv, yv)
            ax.plot(cx, cy, mk, ms=ms, mfc="white" if clip else col, mec=col, mew=0.8, clip_on=False, zorder=z)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
    ax.set_xticks([-5, 0, 5, 10]); ax.set_yticks([-5, 0, 5, 10])
    ax.set_xlabel("Original $q$ " + QU); ax.set_ylabel("$q$ after subtraction\n" + QU)
    ax.set_title("Per-mouse $q$: original vs. subtraction")
    ax.text(-0.36, 1.03, "b", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")
    hB = [Line2D([], [], ls="none", marker="o", ms=3.6, color=C["sub"]), Line2D([], [], ls="none", marker="D", ms=3.0, color="#9A9A9A"),
          Line2D([], [], ls="none", marker="o", ms=3.6, mfc="white", mec=MUTE, mew=0.8), Line2D([], [], color=MUTE, lw=0.7)]
    lB = ["mouse, real $\\hat g$", "mouse, $\\hat g$ shuffled (null)", "outside axis range", "identity"]
    ax.legend(hB, lB, loc="upper left", bbox_to_anchor=(-0.12, -0.24), ncol=2, handlelength=1.4, columnspacing=0.8, labelspacing=0.3, borderaxespad=0)
    fig._stats = dict(nhalf=res, below=int((q1 < q0).sum()), dq_shuf_med=float(np.median(qs - q0)), q_clip=float(q0.max()))
    return fig


if __name__ == "__main__":
    out = Path(sys.argv[1] if len(sys.argv) > 1 else "dropin_figs"); out.mkdir(parents=True, exist_ok=True)
    for name, f, w in (("fig4.png", fig3d, W_3D), ("fig5.png", fig4ab, W_4AB)):
        fig = fit_width(f(), w); fig.savefig(out / name); print(name, fig._stats); plt.close(fig)
