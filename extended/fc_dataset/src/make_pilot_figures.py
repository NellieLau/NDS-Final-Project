"""Pilot figures (PNG only, per AGENTS.md).

fig1_theory.png      gain-floor theory: homogeneous vs heterogeneous coupling vs gain-normalized (analytic)
fig2_scaling.png     information vs n in cortex (CTX) and LP: real / shuffled / gain-normalized, + Rumyantsev asymptote
fig3_gain_mode.png   (a) cross-area gain vs running speed  (b) noise eigenmodes: variance share vs signal share
"""
import glob
import itertools
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import CORTEX, Session, gain_estimate

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"     # validated categorical slots 1-3
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 2,
                     "legend.frameon": False, "figure.dpi": 200})


def label_end(ax, x, y, text, color, dy=0):
    ax.annotate(text, (x, y), xytext=(4, dy), textcoords="offset points", va="center", fontsize=8, color=INK)
    ax.plot([x], [y], "o", ms=4, color=color, mec="white", mew=1)


# ------------------------------------------------------------------ fig 1: theory
def fig_theory():
    rng = np.random.default_rng(7)
    nmax, sg2 = 2000, 0.10
    pref = rng.uniform(0, np.pi, nmax)
    amp = 8.0 * rng.gamma(2.0, 0.5, nmax)
    mu = lambda th: 1.0 + amp * np.exp(2.0 * (np.cos(2 * (th - pref)) - 1))
    dth = np.deg2rad(30)
    muA, muB = mu(np.pi / 2 - dth / 2), mu(np.pi / 2 + dth / 2)
    ns = np.unique(np.geomspace(10, nmax, 25).astype(int))

    def d2(n, beta=None, gain=True):
        a, b = muA[:n], muB[:n]
        ba = a if beta is None else beta[:n] * a
        bb = b if beta is None else beta[:n] * b
        S = 0.5 * (np.diag(a) + np.diag(b))
        if gain:
            S = S + 0.5 * sg2 * (np.outer(ba, ba) + np.outer(bb, bb))
        D = a - b
        return D @ np.linalg.solve(S, D)

    beta = {k: np.clip(1 + k * np.random.default_rng(3).normal(size=nmax), 0, None) for k in (0.3, 1.0)}
    fig, ax = plt.subplots(figsize=(4.2, 3.0))
    curves = [("no gain", [d2(n, gain=False) for n in ns], INK2),
              ("gain, CV(β)=1.0", [d2(n, beta[1.0]) for n in ns], AQUA),
              ("gain, CV(β)=0.3", [d2(n, beta[0.3]) for n in ns], ORANGE),
              ("gain, uniform β", [d2(n) for n in ns], BLUE)]
    for name, y, c in curves:
        ax.plot(ns, y, color=c, lw=2 if c != INK2 else 1.2, ls="-" if c != INK2 else "--")
        label_end(ax, ns[-1], y[-1], name, c)
    ax.axhline(4 / sg2, color=BLUE, lw=0.8, ls=":")
    ax.text(300, 4 / sg2 * 0.62, r"ceiling $4/\sigma_g^2$", color=INK, fontsize=8)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("neurons in population, n"); ax.set_ylabel(r"linear information $d'^2$")
    ax.set_title(r"Gain caps information only if coupling is uniform", fontsize=9, color=INK, loc="left")
    ax.set_xlim(8, nmax * 9)
    fig.tight_layout(); fig.savefig(FIG / "fig1_theory.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 2: scaling
def fig_scaling():
    files = sorted(glob.glob(str(ROOT / "results" / "*_drifting_gratings_75_repeats_c0.8_all_scaling.csv")))
    d = pd.concat([pd.read_csv(f) for f in files])
    sessions = sorted(d.session.unique())
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.0))
    for ax, (grp, title) in zip(axes[:2], [("CTX", "Visual cortex"), ("VISp", "V1 (VISp)")]):
        q = d[(d.group == grp) & (d.sep == 45)]
        m = q.groupby(["session", "n"])[["real", "shuf", "gnorm"]].mean().reset_index()
        common = sorted(set.intersection(*[set(m[m.session == s].n) for s in sessions]))
        for col, c, name, dy in [("shuf", ORANGE, "trial-shuffled", -5), ("gnorm", AQUA, "gain-normalized", 0),
                                 ("real", BLUE, "real", 5)]:
            for s in sessions:
                z = m[m.session == s]
                ax.plot(z.n, z[col], color=c, lw=1.0, alpha=0.35)
            zz = m[m.n.isin(common)].groupby("n")[col].mean()
            ax.plot(zz.index, zz.values, color=c, lw=2)
            label_end(ax, zz.index[-1], zz.values[-1], name, c, dy)
        ax.set_title(f"{title}, 45° pairs", fontsize=9, loc="left", color=INK)
        ax.set_xlabel("neurons, n"); ax.set_xlim(0, m.n.max() * 1.55)
    axes[0].set_ylabel(r"unbiased $d'^2$ (0–2 s window)")
    # panel 3: matched window vs Rumyantsev asymptote
    ax = axes[2]
    vfiles = sorted(glob.glob(str(ROOT / "results" / "*_validate_cv.csv")))
    v = pd.concat([pd.read_csv(f).assign(session=Path(f).stem.split("_")[0]) for f in vfiles])
    for grp, c, name in [("CTX", BLUE, "cortex"), ("VISp", AQUA, "V1 only")]:
        zz = v[(v.window == "cum_0-1.11") & (v.group == grp) & (v.sep == 45)].groupby(["session", "n"]).cv.mean()
        ends = []
        for i, (sname, z) in enumerate(zz.groupby(level=0)):
            z = z.droplevel(0)
            ax.plot(z.index, z.values, "-o" if i == 0 else "--o", color=c, ms=3.5, mec="white", mew=0.8, lw=1.4)
            ends.append((z.index[-1], z.values[-1]))
        x, y = max(ends, key=lambda e: e[1])
        label_end(ax, x, y, name, c, dy=6 if grp == "VISp" else 0)
    ax.text(198, 14, "solid: mouse 1, dashed: mouse 2", fontsize=7, color=INK2, ha="right")
    ax.axhspan(5.3 ** 2, 6.3 ** 2, color=GRID, zorder=0)
    ax.axhline(5.7 ** 2, color=INK2, lw=0.8, ls="--", zorder=1)
    ax.text(198, 39.3, "Rumyantsev 2020 V1 asymptote", fontsize=7.5,
            color=INK2, ha="right", va="top")
    ax.set_title("Same window as Rumyantsev (0–1.11 s)", fontsize=9, loc="left", color=INK)
    ax.set_xlabel("neurons, n"); ax.set_ylabel(r"cross-validated $d'^2$ (lower bound)")
    ax.set_xlim(0, 200)
    fig.tight_layout(); fig.savefig(FIG / "fig2_scaling.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 4: the formula test
def fig_gain_test():
    A = pd.read_csv(ROOT / "results" / "summary_gain_test_sep45.csv")
    A = A[A.group.isin(["CTX", "VISp"])]
    R = pd.read_csv(ROOT / "results" / "rumyantsev_reanalysis_summary.csv")
    fig, ax = plt.subplots(figsize=(4.4, 3.4))
    lim = 0.017
    ax.plot([0, lim], [0, lim], color=INK2, lw=0.8, ls="--")
    ax.text(0.0168, 0.0112, r"identity: $\varepsilon_0=\sigma_g^2/4$" + "\n(uniform-gain cap)", fontsize=7.5,
            color=INK2, ha="right", va="top")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.errorbar(A.uniform_pred, A.eps0, yerr=[A.eps0 - A.eps0_lo, A.eps0_hi - A.eps0], fmt="o", ms=5, color=BLUE,
                mec="white", mew=0.8, elinewidth=1, capsize=0)
    ax.plot(R.uniform_pred, R.eps0_gain, "s", ms=6, color=ORANGE, mec="white", mew=0.8)
    ax.text(0.0098, -0.0028, "Neuropixels spikes\n(Allen; cortex & V1, 2 mice,\nall/stationary, 2 contrasts)",
            fontsize=7.5, color=INK, va="top")
    ax.text(0.0005, 0.0128, "Two-photon calcium\n(Rumyantsev 2020 data,\n5 mice)", fontsize=7.5, color=INK, va="top")
    ax.set_xlim(0, lim); ax.set_ylim(-0.0075, lim)
    ax.set_xlabel(r"predicted by uniform gain, $\hat\sigma_g^2/4$")
    ax.set_ylabel(r"measured $\varepsilon_0$ in $1/d'^2_{real}-1/d'^2_{norm}=\varepsilon_0+c/n$")
    ax.set_title("Gain is a ceiling in calcium data, a tax in spikes", fontsize=9, loc="left", color=INK)
    fig.tight_layout(); fig.savefig(FIG / "fig4_gain_test.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 5: Rumyantsev data re-analysis
def fig_rumyantsev():
    d = pd.read_csv(ROOT / "results" / "rumyantsev_reanalysis.csv")
    m = d.groupby(["mouse", "n"])[["real", "shuf", "gnorm"]].mean().reset_index()
    common = sorted(set.intersection(*[set(m[m.mouse == k].n) for k in m.mouse.unique()]))
    fig, ax = plt.subplots(figsize=(4.4, 3.2))
    for col, c, name in [("shuf", ORANGE, "trial-shuffled"), ("gnorm", AQUA, "gain-normalized"), ("real", BLUE, "real")]:
        for k in m.mouse.unique():
            z = m[m.mouse == k]
            ax.plot(z.n, z[col], color=c, lw=1.0, alpha=0.35)
        zz = m[m.n.isin(common)].groupby("n")[col].mean()
        ax.plot(zz.index, zz.values, color=c, lw=2)
        label_end(ax, zz.index[-1], zz.values[-1], name, c)
    ax.set_xlabel("neurons, n"); ax.set_ylabel(r"unbiased $d'^2$ (0–1.11 s, $\pm$30°)")
    ax.set_title("Rumyantsev 2020 data: gain normalization lifts the plateau", fontsize=9, loc="left", color=INK)
    ax.set_xlim(0, 640)
    fig.tight_layout(); fig.savefig(FIG / "fig5_rumyantsev_data.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 3: gain mode
def fig_gain_mode(nwb):
    S = Session(nwb)
    st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
    lab = st.orientation.to_numpy()
    spd = S.trial_speed(st.start.to_numpy(), st.stop.to_numpy())
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), 0.0, 1.11)
    keep = X.mean(0) >= 0.55
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    ref = ~(U.area.isin(CORTEX + ["LGd", "LP"]).to_numpy())
    g = gain_estimate(X[:, ref], lab)
    P = U.area.isin(CORTEX).to_numpy()
    rng = np.random.default_rng(0)
    var_share, sig_share, cosg = [], [], []
    for r in range(20):
        cols = rng.choice(np.flatnonzero(P), 100, replace=False)
        for a, b in itertools.combinations(np.unique(lab), 2):
            iA, iB = lab == a, lab == b
            A, B = X[iA][:, cols], X[iB][:, cols]
            R = np.vstack([A - A.mean(0), B - B.mean(0)])
            gr = np.r_[g[iA] - g[iA].mean(), g[iB] - g[iB].mean()]
            lam, E = np.linalg.eigh(R.T @ R / (len(R) - 2))
            lam, E = lam[::-1], E[:, ::-1]
            snr = (E.T @ (A.mean(0) - B.mean(0))) ** 2 / lam
            c = R.T @ gr
            var_share.append(lam[:8] / lam.sum()); sig_share.append(snr[:8] / snr.sum())
            cosg.append(abs(E[:, 0] @ c) / np.linalg.norm(c))
    var_share, sig_share = np.mean(var_share, 0), np.mean(sig_share, 0)

    fig, axes = plt.subplots(1, 2, figsize=(8.0, 3.0))
    ax = axes[0]
    still = spd < 0.5
    ax.scatter(np.clip(spd[still], -1, None), g[still], s=10, color=BLUE, alpha=0.6, lw=0)
    ax.scatter(spd[~still], g[~still], s=10, color=ORANGE, alpha=0.7, lw=0)
    ax.text(0.03, 0.93, "stationary", color=INK, fontsize=8, transform=ax.transAxes)
    ax.text(0.65, 0.12, "running", color=INK, fontsize=8, transform=ax.transAxes)
    r = np.corrcoef(g, np.log1p(np.clip(spd, 0, None)))[0, 1]
    ax.set_title(f"Non-visual gain tracks running (r = {r:.2f})", fontsize=9, loc="left", color=INK)
    ax.set_xlabel("running speed during trial (cm/s)"); ax.set_ylabel(r"gain $\hat g_t$ (hippocampus, midbrain)")
    ax = axes[1]
    k = np.arange(1, 9)
    ax.bar(k - 0.2, 100 * var_share, width=0.38, color=INK2, label="share of noise variance")
    ax.bar(k + 0.2, 100 * sig_share, width=0.38, color=BLUE, label=r"share of $d'^2$ (signal/noise)")
    ax.set_xticks(k); ax.set_xlabel(r"noise eigenmode $\alpha$ (largest first)"); ax.set_ylabel("% of total")
    ax.set_title(f"Largest noise mode is the gain mode (|cos| = {np.mean(cosg):.2f})", fontsize=9, loc="left",
                 color=INK)
    ax.legend(fontsize=8, loc="upper right")
    ax.grid(axis="x", visible=False)
    fig.tight_layout(); fig.savefig(FIG / "fig3_gain_mode.png"); plt.close(fig)


if __name__ == "__main__":
    fig_theory()
    fig_scaling()
    fig_gain_mode(str(ROOT / "data/raw/allen_fc/session_766640955.nwb"))
    fig_gain_test()
    fig_rumyantsev()
    print("figures written to", FIG)
