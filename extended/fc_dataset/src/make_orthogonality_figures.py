"""Figures for the orthogonality report (PNG only). Reads results/orthogonality/ only.

figures/orthogonality/O1_geometry.png    Stage 1: alignment of e1 with the signal vs random geometry; angle vs n
figures/orthogonality/O2_gain_mode.png   Stage 2 + diagnostics: held-out prediction of e1; rotation vs unit-level gain
figures/orthogonality/O3_origin.png      Stage 3: gain mode predicts the alignment; sign-randomisation and beta nulls
Development mice (M1-M2) hollow, validation mice (M3-M8) filled.
"""
from pathlib import Path

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results" / "orthogonality"
FIG = ROOT / "figures" / "orthogonality"
FIG.mkdir(parents=True, exist_ok=True)
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00b894", "#8e5cd9"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 2,
                     "legend.frameon": False, "figure.dpi": 200})
PILOT = ["766640955", "767871931"]
VALID = ["768515987", "771160300", "771990200", "774875821", "778240327", "778998620"]
ORDER = PILOT + VALID
LAB = {s: f"M{i + 1}" for i, s in enumerate(ORDER)}
DEV = {"M1", "M2"}


def title(ax, s):
    ax.set_title(s, fontsize=9, loc="left", color=INK)


def dot(ax, x, y, color, mouse, ms=5.5, z=4):
    hollow = mouse in DEV
    ax.plot([x], [y], "o", ms=ms, color=color, mfc="white" if hollow else color, mec=color if hollow else "white",
            mew=1.3 if hollow else 0.7, zorder=z)


def cohort_handles():
    return [Line2D([], [], ls="", marker="o", ms=6, color=INK2, mec="white", label="validation mice (6)"),
            Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec=INK2, mew=1.3, label="development mice (2)")]


def strip(ax, cats, data, ylog=False):
    """cats: list of (column, label, color); data: per-mouse DataFrame with 'mouse'. Lines join each mouse."""
    mice = sorted(data.mouse, key=lambda m: int(m[1:]))
    for i, m in enumerate(mice):
        row = data[data.mouse == m].iloc[0]
        jit = (i - (len(mice) - 1) / 2) * 0.04
        ys = [row[c] for c, _, _ in cats]
        ax.plot(np.arange(len(cats)) + jit, ys, color=GRID, lw=1, zorder=1)
        for k, (c, _, col) in enumerate(cats):
            dot(ax, k + jit, ys[k], col, m)
    for k, (c, _, col) in enumerate(cats):
        ax.hlines(np.median(data[c]), k - 0.27, k + 0.27, color=INK, lw=1.6, zorder=5)
    ax.set_xticks(range(len(cats)), [l for _, l, _ in cats])


# ------------------------------------------------------------------ O1 geometry
def fig_o1():
    pm = pd.read_csv(RES / "stage1_per_mouse.csv", dtype={"session": str})
    G = pd.read_csv(RES / "stage1_group.csv")
    dn = pd.read_csv(RES / "diag_n.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.5), gridspec_kw={"width_ratios": [1.25, 1]})
    ax = axes[0]
    q = pm[(pm.window == "w0_2") & (pm.sep == 45)]
    cats = [("A_e1", "dominant\nmode e₁", BLUE), ("A_e2_10_median", "modes\ne₂–e₁₀", INK2),
            ("A_noise", "noise-like\nsignal", ORANGE)]
    for off, pop in [(0, "CTX"), (4, "VISp")]:
        x = q[q["pop"] == pop]
        mice = sorted(x.mouse, key=lambda m: int(m[1:]))
        for i, m in enumerate(mice):
            row = x[x.mouse == m].iloc[0]
            jit = (i - 3.5) * 0.045
            ys = [row[c] for c, _, _ in cats]
            ax.plot(off + np.arange(3) + jit, ys, color=GRID, lw=1, zorder=1)
            for k, (c, _, col) in enumerate(cats):
                dot(ax, off + k + jit, ys[k], col, m)
        for k, (c, _, col) in enumerate(cats):
            ax.hlines(np.median(x[c]), off + k - 0.3, off + k + 0.3, color=INK, lw=1.6, zorder=5)
        g = G[(G.window == "w0_2") & (G.sep == 45) & (G["pop"] == pop) & (G.cohort == "all 8")].iloc[0]
        ax.text(off + 1, 140, f"{'cortex, n = 100' if pop == 'CTX' else 'VISp, n = 40'}\nA₁ = {g.A1_median:.1f}, "
                f"p = {g.p_A1_vs_1:.3f}; median angle {g.theta_median:.0f}°", ha="center", fontsize=7.5, color=INK)
    ax.axhline(1, color=INK, lw=1, ls="--", zorder=2)
    ax.text(6.55, 1.08, "random\ndirection", fontsize=7, color=INK, va="bottom", ha="right")
    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylim(-0.5, 400)
    ax.set_yticks([0, 1, 3, 10, 30, 100], ["0", "1", "3", "10", "30", "100"])
    ax.set_xticks([0, 1, 2, 4, 5, 6], [l for _, l, _ in cats] * 2, fontsize=7.5)
    ax.set_ylabel("alignment with signal  A = n·cos²(·, Δ)")
    title(ax, "(a) dominant noise mode vs signal (0–2 s, 45° pairs)")
    ax.legend(handles=cohort_handles(), fontsize=7, loc="lower center", bbox_to_anchor=(0.5, 0.0))

    ax = axes[1]
    nn = np.linspace(12, 170, 200)
    ax.plot(nn, np.degrees(np.arccos(np.sqrt(1 / nn))), color=INK2, lw=1.2, ls="--", zorder=2)
    ax.text(150, np.degrees(np.arccos(np.sqrt(1 / 150))) + 1.3, "random direction (A = 1)", fontsize=7,
            color=INK2, ha="right")
    ax.axhline(75.5, color=INK2, lw=0.9, ls=":")
    ax.text(160, 74.3, "premise threshold 75.5°", fontsize=7, color=INK2, ha="right", va="top")
    for pop, col in [("CTX", BLUE), ("VISp", AQUA)]:
        x = dn[dn["pop"] == pop]
        for m, mm in x.groupby("mouse"):
            ax.plot(mm.n, mm.theta_deg, color=col, lw=0.6, alpha=0.35, zorder=1)
        med = x.groupby("n").theta_deg.median()
        ax.plot(med.index, med.values, "o-", color=col, ms=5, mec="white", zorder=4,
                label=f"{'cortex' if pop == 'CTX' else 'VISp'} (median, thin: mice)")
    ax.set_xlabel("population size n")
    ax.set_ylabel("angle between e₁ and Δ (deg)")
    ax.set_ylim(55, 90)
    ax.legend(fontsize=7, loc="lower right")
    title(ax, "(b) near-orthogonality grows with n [exploratory]")
    fig.tight_layout()
    fig.savefig(FIG / "O1_geometry.png")
    plt.close(fig)


# ------------------------------------------------------------------ O2 gain mode
def fig_o2():
    P = pd.read_csv(RES / "stage2_per_mouse.csv", dtype={"session": str})
    P = P[P.pairs == "all 6 pairs"]
    G = pd.read_csv(RES / "stage2_group.csv")
    D1 = pd.read_csv(RES / "diag_D1_complement_per_mouse.csv").rename(columns={"session": "mouse"})
    D3 = pd.read_csv(RES / "diag_D3_affine_per_mouse.csv")
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.5), gridspec_kw={"width_ratios": [1.45, 1]})
    ax = axes[0]
    cats = [("V_M0", "single\nunit", INK2), ("V_M3", "uniform\ngain m", ORANGE), ("V_M1", "additive\ngain", PURPLE),
            ("V_M2", "invariant\nPC₁", INK2), ("V_M4", "heterog.\ngain β∘m", BLUE), ("V_ceil", "data\nceiling", AQUA)]
    strip(ax, cats, P)
    g = G[(G.pairs == "all 6 pairs") & (G.cohort == "all 8")].iloc[0]
    ax.text(0.02, 0.03, f"β∘m vs m: 8/8 mice, p = {g['p_M4>M3']:.4f};  β∘m vs additive: {int(g['n_M4>M1'])}/8, "
            f"p = {g['p_M4>M1']:.2f};  vs invariant PC₁: {int(g['n_M4>M2'])}/8\n"
            f"V(β∘m) / V(ceiling) = {g.V_norm_median:.2f} (criterion ≥ 0.90: not met)",
            transform=ax.transAxes, fontsize=7, color=INK)
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("held-out top-mode variance captured V")
    title(ax, "(a) predicting the held-out dominant mode (cortex, 6 pairs)")

    ax = axes[1]
    a = P[["mouse", "F"]].rename(columns={"F": "F_nv"}).merge(D1[["mouse", "F"]].rename(columns={"F": "F_cx"}), on="mouse")
    s = D3.pivot(index="mouse", columns="ref", values="S_mult").reset_index()
    s.columns = ["mouse", "S_cx", "S_nv"]
    a = a.merge(s, on="mouse")
    cats = [("F_nv", "e₁ rotation F\nnon-visual\ngain", BLUE), ("F_cx", "e₁ rotation F\ncortical\ngain", BLUE),
            ("S_nv", "unit S_mult\nnon-visual\ngain", AQUA), ("S_cx", "unit S_mult\ncortical\ngain", AQUA)]
    strip(ax, cats, a)
    ax.axhline(0, color=INK, lw=1, ls="--")
    ax.axhline(1, color=INK, lw=1, ls=":")
    ax.text(-0.45, 1.03, "multiplicative", fontsize=7, color=INK, ha="left", va="bottom")
    ax.text(-0.45, 0.03, "additive / invariant", fontsize=7, color=INK, ha="left", va="bottom")
    ax.set_ylim(-0.45, 1.35)
    ax.tick_params(axis="x", labelsize=7)
    title(ax, "(b) units are multiplicative; e₁ rotates less")
    fig.tight_layout()
    fig.savefig(FIG / "O2_gain_mode.png")
    plt.close(fig)


# ------------------------------------------------------------------ O3 origin
def fig_o3():
    d = pd.concat([pd.read_csv(f, dtype={"session": str}) for f in sorted(RES.glob("*_stage3a_disjoint.csv"))])
    one = d[d.part == 0].groupby(["session", "A", "B"]).mean(numeric_only=True).reset_index()
    one["mouse"] = one.session.map(LAB)
    C = pd.read_csv(RES / "stage3a_corrected_group.csv")
    P3 = pd.read_csv(RES / "stage3_per_mouse.csv", dtype={"session": str})
    P3 = P3[P3.pairs == "all 6 pairs"]
    dec = pd.read_csv(RES / "checks_decomposition_per_mouse.csv").rename(columns={"session": "mouse"})
    P3 = P3.merge(dec[["mouse", "A_flip"]], on="mouse")
    G3 = pd.read_csv(RES / "stage3_group.csv")
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.4), gridspec_kw={"width_ratios": [1, 1.1, 0.85]})
    ax = axes[0]
    for _, r in one.iterrows():
        dot(ax, r.mod_II, r.obs_I, BLUE, r.mouse, ms=5)
    lim = 0.62
    ax.plot([-lim, lim], [-lim, lim], color=INK2, lw=1, ls="--", zorder=1)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    c = C[(~C.permuted) & (C.cohort == "all 8")].iloc[0]
    cp = C[(C.permuted) & (C.cohort == "all 8")].iloc[0]
    ax.text(0.97, 0.15, f"r per mouse: median {c.r_disjoint_median:.2f}, {int(c.n_pos)}/8 > 0, "
            f"p = {c.p_one_sided:.3f}\nlabel-permuted control: r = {cp.r_disjoint_median:.2f}",
            transform=ax.transAxes, fontsize=6.8, va="bottom", ha="right", color=INK)
    ax.set_xlabel("cos(β∘m, Δ), trial half II")
    ax.set_ylabel("cos(e₁, Δ), trial half I")
    title(ax, "(a) alignment of e₁ vs gain mode (disjoint halves)")
    ax = axes[1]
    cats = [("A_obs", "observed\ne₁", BLUE), ("A_model", "gain\nmode β∘m", AQUA), ("A_unif", "uniform\nmode m", ORANGE),
            ("A_flip", "random-sign\nA_flip", INK2)]
    strip(ax, cats, P3)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.text(3.45, 1.07, "random direction", fontsize=7, color=INK, ha="right", va="bottom")
    ax.set_yscale("symlog", linthresh=1)
    ax.set_yticks([0, 1, 3, 10], ["0", "1", "3", "10"])
    ax.set_ylim(-0.2, 20)
    ax.set_ylabel("alignment with signal  A")
    title(ax, "(b) alignment = magnitude structure × signs")
    ax = axes[2]
    cats = [("Z", "sign structure Z\n(random signs = 1)", PURPLE), ("R_beta", "β-shuffle ratio\n(β shuffled = 1)", PURPLE)]
    strip(ax, cats, P3)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.set_yscale("log")
    ax.set_ylim(0.3, 6)
    ax.set_yticks([0.3, 0.5, 1, 2, 4], ["0.3", "0.5", "1", "2", "4"])
    ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    g = G3[(G3.pairs == "all 6 pairs") & (G3.cohort == "all 8")].iloc[0]
    ax.text(0.03, 0.97, f"Z: p = {g.p_Z_vs_1:.2f};  β-shuffle: p = {g.p_model_vs_shuf:.2f}", transform=ax.transAxes,
            fontsize=7, va="top", color=INK)
    ax.set_ylabel("ratio to null")
    title(ax, "(c) no systematic cancellation")
    axes[0].legend(handles=cohort_handles(), fontsize=6.5, loc="upper left")
    axes[1].tick_params(axis="x", labelsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "O3_origin.png")
    plt.close(fig)


if __name__ == "__main__":
    fig_o1()
    fig_o2()
    fig_o3()
    print("figures written to", FIG)
