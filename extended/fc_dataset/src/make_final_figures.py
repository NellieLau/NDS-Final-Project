"""Figures for the final research report (PNG only). Reads results/ only (run final_stats.py first).

figures/final/F1_h1_splithalf.png     H1: PC1 of one trial half vs gain loading of the other half (8 mice)
figures/final/F2_h2_theory.png        H2: exact ceiling on random instances; estimator calibration with known truth
figures/final/F3_h3_heterogeneity.png H3: estimator comparison real vs uniform surrogate; matched coupling-CV sweep
figures/final/F4_saturation.png       overall saturation vs the gain-specific ceiling
Pilot mice (used in v1) are drawn hollow, the 6 validation mice filled.
"""
import glob
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).parent))
from summarize import fit                     # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures" / "final"
FIG.mkdir(parents=True, exist_ok=True)
RES = ROOT / "results"
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 2,
                     "legend.frameon": False, "figure.dpi": 200})
PILOT = ["766640955", "767871931"]            # same cohorts as final_stats.py
VALID = ["768515987", "771160300", "771990200", "774875821", "778240327", "778998620"]
ORDER = PILOT + VALID                          # M1-M2 pilot, M3-M8 validation (same labels in every figure)


def title(ax, s):
    ax.set_title(s, fontsize=9, loc="left", color=INK)


def dot(ax, x, y, color, sid, ms=6, z=4):
    filled = sid in VALID
    ax.plot([x], [y], "o", ms=ms, color=color, mfc=color if filled else "white", mec=color if not filled else "white",
            mew=1.3 if not filled else 0.8, zorder=z)


def cohort_handles():
    return [Line2D([], [], ls="", marker="o", ms=6, color=INK2, mec="white", label="validation mice (6)"),
            Line2D([], [], ls="", marker="o", ms=6, mfc="white", mec=INK2, mew=1.3, label="pilot mice (2)")]


# ------------------------------------------------------------------ F1: H1 split-half
def fig_h1():
    H = pd.read_csv(RES / "final/h1_splithalf_per_mouse.csv")
    H["session"] = H.session.astype(str)
    G = pd.read_csv(RES / "final/h1_group.csv")
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.3), sharey=True)
    cats = [("cross_null", "permuted gain\n(null)", INK2), ("cross_mean", "mean-response\ndirection", ORANGE),
            ("cross", "gain loading\n(other half)", BLUE)]
    for ax, grp, nlab in zip(axes, ["CTX", "VISp"], ["cortex, n = 100", "VISp, n = 40"]):
        q = H[(H.group == grp) & (H.window == "0-2")].set_index("session")
        for i, sid in enumerate(ORDER):
            ys = [q.loc[sid, c] for c, _, _ in cats]
            jit = (i - 3.5) * 0.035
            ax.plot(np.arange(3) + jit, ys, color=GRID, lw=1, zorder=1)
            for k, (c, _, col) in enumerate(cats):
                dot(ax, k + jit, ys[k], col, sid, ms=5)
        for k, (c, _, col) in enumerate(cats):
            ax.hlines(q[c].median(), k - 0.25, k + 0.25, color=INK, lw=1.6, zorder=5)
        g = G[(G.group == grp) & (G.window == "0-2")].set_index("set")
        a8, v6 = g.loc["all 8"], g.loc["validation 6"]
        ax.text(0.02, 0.03, f"gain vs null: {int(a8.mice_cross_gt_null)}/8 mice, p = {a8.p_vs_null:.4f}"
                f" (validation {int(v6.mice_cross_gt_null)}/6, p = {v6.p_vs_null:.3f})\n"
                f"gain vs mean direction: {int(a8.mice_cross_gt_mean)}/8, p = {a8.p_vs_mean:.4f}"
                f" (validation {int(v6.mice_cross_gt_mean)}/6, p = {v6.p_vs_mean:.3f})",
                transform=ax.transAxes, fontsize=7, color=INK, va="bottom")
        ax.set_xticks(range(3), [l for _, l, _ in cats])
        ax.set_ylim(-0.02, 1.04)
        title(ax, f"({'ab'[axes.tolist().index(ax)]}) {nlab}, 0–2 s, 10 trial splits × 5 subsets")
    axes[0].set_ylabel(r"$|\cos(e_1^{\,A},\, v^{\,B})|$  (independent halves)")
    axes[1].legend(handles=cohort_handles() + [Line2D([], [], color=INK, lw=1.6, label="median")],
                   loc="upper left", fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "F1_h1_splithalf.png")
    plt.close(fig)


# ------------------------------------------------------------------ F2: H2 theory + calibration
def fig_h2():
    E = pd.read_csv(RES / "validation/h2_exact_instances.csv")
    C = pd.read_csv(RES / "validation/h2_estimator_calibration.csv")
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.3), gridspec_kw=dict(width_ratios=[1.15, 1]))
    ax = axes[0]
    for col, c, name in [("R_additive", ORANGE, "additive shared noise"), ("R_hetero", AQUA, "heterogeneous coupling, CV 1.5"),
                         ("R_opt", BLUE, "uniform multiplicative gain")]:
        ax.scatter(E.n, E[col], s=3, color=c, alpha=0.35, lw=0, label=name, rasterized=True)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.text(298, 1.12, "ceiling  R = 1", ha="right", fontsize=8, color=INK)
    ax.set_yscale("log"); ax.set_ylim(1e-2, 30); ax.set_xlim(0, 300)
    ax.set_xlabel("neurons, n"); ax.set_ylabel(r"exact $R=d'^2_{opt}\,b^2\sigma_g^2/4$")
    title(ax, f"(a) Exact theory, {len(E)} random instances: max R (uniform) = {E.R_opt.max():.3f}")
    ax.legend(loc="upper left", markerscale=3, fontsize=7)

    ax = axes[1]
    arms = [("uniform", "uniform\ncoupling"), ("heterogeneous CV 1.5", "heterogeneous\nCV 1.5")]
    rr = np.random.default_rng(0)
    for i, (arm, lab) in enumerate(arms):
        q = C[C.arm == arm]
        for k, (col, c, name) in enumerate([("R_unb", BLUE, "bias-corrected"), ("R_cv", INK2, "cross-validated (LW)")]):
            x = i + (k - 0.5) * 0.36 + rr.uniform(-0.1, 0.1, len(q))
            ax.scatter(x, q[col], s=4, color=c, alpha=0.3, lw=0, label=name if i == 0 else None, rasterized=True)
            ax.hlines(q[col].mean(), i + (k - 0.5) * 0.36 - 0.13, i + (k - 0.5) * 0.36 + 0.13, color=c, lw=2, zorder=5)
            frac = np.mean(q[col] > 1)
            ax.text(i + (k - 0.5) * 0.36, 2.55, f"{100 * frac:.0f}%\n> 1", ha="center", fontsize=7, color=INK)
        ax.hlines(q.R_true.iloc[0], i - 0.42, i + 0.42, color=INK, lw=1.2, ls=":", zorder=6)
        ax.text(i + 0.44, q.R_true.iloc[0], "true R", fontsize=7, va="center", color=INK)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.set_xticks(range(2), [l for _, l in arms]); ax.set_xlim(-0.55, 1.75); ax.set_ylim(0, 2.95)
    ax.set_ylabel(r"estimated $R=\hat d'^2\hat\sigma_g^2/4$ (n = 100, T = 75)")
    title(ax, "(b) Estimators with known truth, 300 replicates")
    ax.legend(loc="upper left", bbox_to_anchor=(0, 0.86), markerscale=3, fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "F2_h2_theory.png")
    plt.close(fig)


# ------------------------------------------------------------------ F3: H3
def fig_h3():
    E = pd.read_csv(RES / "final/h3_estimators_per_mouse.csv")
    E["session"] = E.session.astype(str)
    SS = pd.read_csv(RES / "surrogate/summary_surrogate.csv")
    SS["session"] = SS.session.astype(str)
    SS = SS[(SS.ref == "complement") & (SS.group == "CTX") & (SS.sep == 45)]
    EQ = pd.read_csv(RES / "final/h3_real_vs_sweep_per_mouse.csv")
    EQ["session"] = EQ.session.astype(str)
    fig, axes = plt.subplots(1, 3, figsize=(11.6, 3.5), gridspec_kw=dict(width_ratios=[1.25, 1, 1]))

    ax = axes[0]
    W = E.pivot(index="session", columns="data", values=["R_unb", "R_cv"])
    order = W[("R_unb", "real")].sort_values().index
    for i, sid in enumerate(order):
        for k, (est, mk) in enumerate([("R_unb", "o"), ("R_cv", "D")]):
            x = i + (k - 0.5) * 0.3
            ax.plot([x, x], [W.loc[sid, (est, "uniform_surrogate")], W.loc[sid, (est, "real")]], color=GRID, lw=1.2, zorder=1)
            filled = sid in VALID
            for d, c in [("real", BLUE), ("uniform_surrogate", AQUA)]:
                ax.plot([x], [W.loc[sid, (est, d)]], mk, ms=5 if mk == "o" else 4.2, color=c,
                        mfc=c if filled else "white", mec="white" if filled else c, mew=0.8 if filled else 1.2, zorder=3)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.set_xticks(range(8), [f"M{ORDER.index(sid) + 1}" for sid in order])
    ax.set_xlabel("mouse (sorted by bias-corrected R of real data)")
    ax.set_ylabel(r"$R=d'^2\sigma_g^2/4$  (cortex, n = 100, 0–2 s)")
    ax.set_ylim(0, 3)
    hs = [Line2D([], [], ls="", marker="o", color=BLUE, mec="white", label="real, bias-corrected"),
          Line2D([], [], ls="", marker="D", ms=4.2, color=BLUE, mec="white", label="real, cross-validated"),
          Line2D([], [], ls="", marker="o", color=AQUA, mec="white", label="uniform surrogate (same estimators)")]
    ax.legend(handles=hs, loc="upper left", fontsize=7)
    title(ax, "(a) Real exceeds its uniform-gain surrogate (7/8)")

    for ax, v, lab, tag in [(axes[1], "R", r"$R$ at $n_{max}$ (120; 80 in M5)", "b"), (axes[2], "phi", r"$\varphi=\varepsilon_0/\varepsilon_0^*$", "c")]:
        tab = SS.pivot(index="session", columns="cv_inj", values=v)
        for sid in ORDER:
            ax.plot(tab.columns, tab.loc[sid], color=AQUA, lw=1, alpha=0.45, zorder=1)
        ax.plot(tab.columns, tab.median(), color=AQUA, lw=2.4, zorder=2)
        for _, r in EQ.iterrows():
            dot(ax, r.cv_half, r[f"{v}_real"], BLUE, r.session, ms=5.5)
        med = tab.median()
        ax.annotate("surrogate, injected CV\n(median of 8 mice)", (1.5, med.iloc[-1]), xytext=(6, 14 if v == "R" else 10),
                    textcoords="offset points", fontsize=7, color=INK)
        ax.set_xlabel(r"coupling heterogeneity CV($\beta$)")
        ax.set_ylabel(lab)
        ax.set_xlim(-0.05, 2.35)
        if v == "R":
            ax.axhline(1, color=INK, lw=1, ls="--")
            ax.set_ylim(0, 3.5)
            title(ax, f"({tag}) Ceiling statistic vs coupling CV")
        else:
            ax.axhline(1, color=INK, lw=1, ls=":")
            ax.text(0.02, 1.02, "uniform-gain prediction", fontsize=7, color=INK, va="bottom")
            ax.set_ylim(-0.05, 1.2)
            title(ax, f"({tag}) Gain-attributable intercept vs coupling CV")
    axes[1].legend(handles=[Line2D([], [], ls="", marker="o", color=BLUE, mec="white",
                                   label="real data at measured CV"),
                            Line2D([], [], color=AQUA, lw=1, alpha=0.6, label="surrogate, single mouse")],
                   loc="upper left", fontsize=7)
    axes[2].legend(handles=cohort_handles(), loc="center right", bbox_to_anchor=(1.0, 0.66), fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "F3_h3_heterogeneity.png")
    plt.close(fig)


# ------------------------------------------------------------------ F4: saturation vs ceiling
def fig_saturation():
    S = pd.read_csv(RES / "final/saturation_per_mouse.csv")
    S["session"] = S.session.astype(str)
    D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(RES / "scaling/*_c0.8_all_complement_scaling.csv")))])
    D["session"] = D.session.astype(str)
    D = D[(D.group == "CTX") & (D.sep == 45) & (D.n >= 20)]
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.4), gridspec_kw=dict(width_ratios=[1.1, 1]))
    ax = axes[0]
    curves = {"real": [], "gnorm": []}
    for sid in ORDER:
        q = D[D.session == sid].groupby("n")[["real", "gnorm"]].mean()
        s2 = S.set_index("session").loc[sid, "sigma_g2"]
        for col, c in [("real", BLUE), ("gnorm", ORANGE)]:
            y = 4 / (q[col] * s2)                             # (1/d'^2) / (sigma^2/4), indexed by n
            curves[col].append(y)
            ax.plot(1 / y.index.to_numpy(), y.to_numpy(), color=c, lw=0.8, alpha=0.4)
    for col, c, name in [("real", BLUE, "real spikes"), ("gnorm", ORANGE, "gain-normalized")]:
        M = pd.concat(curves[col], axis=1)
        M = M[M.notna().sum(axis=1) >= 6]                     # median over mice reaching that n (7-8 of 8)
        ns, med = M.index.to_numpy(float), M.median(axis=1).to_numpy()
        e, a = fit(ns, med)
        ax.plot(1 / ns, med, color=c, lw=2.4)
        xx = np.linspace(0, 1 / ns[-1], 20)
        ax.plot(xx, e + a * xx, color=c, lw=1.2, ls="--")
        ax.annotate(name, (1 / ns[0], med[0]), xytext=(-6, 9 if col == "real" else -13), textcoords="offset points",
                    ha="right", fontsize=8, color=INK)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.text(0.0005, 1.06, "uniform-gain floor: 1/d'² ≥ σ²/4 at every n", fontsize=7.5, color=INK, va="bottom")
    ax.set_xlim(0, 0.052); ax.set_ylim(0, 4.6)
    ax.set_xlabel("1 / n  (n = 20 … 120 cortical neurons)")
    ax.set_ylabel(r"$(1/d'^2)\,/\,(\sigma_g^2/4) = 1/R(n)$")
    title(ax, "(a) Real spikes cross the floor; intercepts near 0")

    ax = axes[1]
    S = S.set_index("session").loc[ORDER].reset_index()
    for i, r in S.iterrows():
        for k, (pre, c) in enumerate([("eps_real", BLUE), ("eps_norm", ORANGE)]):
            x = i + (k - 0.5) * 0.3
            lo, hi, pt = r[f"{pre}_lo"] / r.ceil_eps, r[f"{pre}_hi"] / r.ceil_eps, r[pre] / r.ceil_eps
            ax.plot([x, x], [lo, hi], color=c, lw=1.4, zorder=2)
            dot(ax, x, pt, c, r.session, ms=5)
    ax.axhline(1, color=INK, lw=1, ls="--"); ax.axhline(0, color=INK2, lw=0.8)
    ax.text(7.4, 0.97, "uniform-gain ceiling", ha="right", va="top", fontsize=7.5, color=INK)
    ax.set_xticks(range(8), [f"M{i + 1}" for i in range(8)])
    ax.set_xlabel("mouse (M1–M2 pilot, M3–M8 validation)")
    ax.set_ylabel(r"intercept $\varepsilon\,/\,(\sigma_g^2/4)$  (95% CI)")
    ax.set_ylim(-0.6, 1.15)
    ax.legend(handles=[Line2D([], [], ls="", marker="o", color=BLUE, mec="white", label="real: overall saturation"),
                       Line2D([], [], ls="", marker="o", color=ORANGE, mec="white", label="gain-normalized")],
              loc="upper left", bbox_to_anchor=(0, 0.9), fontsize=7)
    title(ax, "(b) Saturation intercept relative to the ceiling")
    fig.tight_layout()
    fig.savefig(FIG / "F4_saturation.png")
    plt.close(fig)


if __name__ == "__main__":
    fig_h1()
    fig_h2()
    fig_h3()
    fig_saturation()
    print("wrote", sorted(p.name for p in FIG.glob("*.png")))
