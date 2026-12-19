"""Paper figures (PNG only, per AGENTS.md). Reads results/ produced by the pipeline; fig 2 also reads one NWB.

fig1_theory.png           closed-form gain law: ceiling (uniform) vs tax (heterogeneous); T5 geometry
fig2_gain_mode.png        brain-wide gain = largest noise mode (8 mice)
fig3_ceiling_test.png     direct test d'^2 sigma^2/4 <= 1 (T3): real spikes vs uniform-gain surrogate (8 mice)
fig4_eps0_vs_ceiling.png  eps0 vs uniform-gain prediction: calcium on the line, spikes near zero
fig5_kappa_law.png        phi vs kappa across calcium, spikes, thinned spikes, surrogates; zero-parameter prediction
figS1_rumyantsev_data.png re-analysis of the Rumyantsev 2020 calcium data
figS2_estimator.png       unbiased vs cross-validated d'^2; matched-window comparison with Rumyantsev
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
from summarize import fit

ROOT = Path(__file__).resolve().parents[1]
FIG = ROOT / "figures"
FIG.mkdir(exist_ok=True)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"          # validated categorical slots 1-3
RAMP = {1.0: "#0e3d7e", 0.3: "#1b64be", 0.1: "#338ced", 0.05: "#84b9f3"}   # blue ordinal ramp (700/550/400/250)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "lines.linewidth": 2,
                     "legend.frameon": False, "figure.dpi": 200})
GRID_ALLEN = np.array([20, 30, 40, 50, 60, 80, 100, 120], float)
GRID_CALCIUM = np.array([25, 50, 100, 200, 300, 400, 500], float)


def title(ax, s):
    ax.set_title(s, fontsize=9, loc="left", color=INK)


def label_end(ax, x, y, text, color, dy=0, dx=4, marker=True):
    ax.annotate(text, (x, y), xytext=(dx, dy), textcoords="offset points", va="center", fontsize=8, color=INK)
    if marker:
        ax.plot([x], [y], "o", ms=4, color=color, mec="white", mew=1, zorder=5)


def phi_of_kappa(kmax, grid):
    """Theory: Delta_g(n) = (s2/4)/(1 + kmax n/n_max), I0 linear in n; phi = fitted intercept / (s2/4)."""
    return np.array([fit(grid, 1 / (1 + k * grid / grid[-1]))[0] for k in np.atleast_1d(kmax)])


# ------------------------------------------------------------------ fig 1: theory
def fig_theory():
    s2, i_per = 0.035, 2.0
    ns = np.geomspace(10, 2e4, 200)
    I0 = i_per * ns
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.1))
    ax = axes[0]
    ax.plot(ns, I0, color=INK2, lw=1.2, ls="--")
    label_end(ax, ns[-1], I0[-1], "no gain", INK2, dy=5)
    for cv, c, name in [(0.0, BLUE, "uniform coupling (CV=0)"), (0.5, ORANGE, "CV(β)=0.5"), (1.5, AQUA, "CV(β)=1.5")]:
        kap = cv ** 2 * s2 * I0 / 4
        d2 = 1 / (1 / I0 + (s2 / 4) / (1 + kap))
        ax.plot(ns, d2, color=c)
        label_end(ax, ns[-1], d2[-1], name, c, dy=-4 if cv == 1.5 else 0)
    ax.hlines(4 / s2, 8, ns[-1], color=BLUE, lw=0.8, ls=":")
    ax.text(ns[-1], 4 / s2 * 0.6, r"ceiling $4/\sigma_g^2$", color=INK, fontsize=8, ha="right", va="top")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(8, 2e4 * 40); ax.set_ylim(10, 1e5)
    ax.set_xlabel("neurons, n"); ax.set_ylabel(r"linear information $d'^2$")
    title(ax, "(a) Uniform gain caps information; heterogeneous gain taxes it")

    ax = axes[1]
    ninv = np.linspace(0, 1 / 20, 100)
    n = 1 / np.maximum(ninv, 1e-9)
    for cv, c, name, dy in [(0.0, BLUE, "uniform: intercept = $\\sigma_g^2/4$", 0), (0.5, ORANGE, "CV(β)=0.5", 0),
                            (1.5, AQUA, "CV(β)=1.5: intercept → 0", -2)]:
        dg = (s2 / 4) / (1 + cv ** 2 * s2 * i_per * n / 4)
        ax.plot(ninv, dg, color=c)
        label_end(ax, ninv[-1], dg[-1], name, c, dy=dy)
    ax.set_xlim(0, 1 / 20 * 1.9); ax.set_ylim(-0.0004, 0.0105)
    ax.set_xlabel("1 / n"); ax.set_ylabel(r"$\Delta_g(n)=1/d'^2_{real}-1/d'^2_{norm}$")
    title(ax, r"(b) Test T5: $\Delta_g(n)=\varepsilon_0+c/n$")
    fig.tight_layout(); fig.savefig(FIG / "fig1_theory.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 2: gain mode
def fig_gain_mode(nwb):
    S = Session(nwb)
    st = S.stim("drifting_gratings_75_repeats").dropna(subset=["orientation"])
    st = st[np.isclose(st.contrast, 0.8)].reset_index(drop=True)
    lab = st.orientation.to_numpy()
    spd = S.trial_speed(st.start.to_numpy(), st.stop.to_numpy())
    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), 0.0, 1.11)
    keep = X.mean(0) >= 0.555
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    ref = ~(U.area.isin(CORTEX + ["LGd", "LP"]).to_numpy())
    g = gain_estimate(X[:, ref], lab)
    P = U.area.isin(CORTEX).to_numpy()
    rng = np.random.default_rng(0)
    var_share, sig_share = [], []
    for r in range(20):
        cols = rng.choice(np.flatnonzero(P), 100, replace=False)
        for a, b in itertools.combinations(np.unique(lab), 2):
            A, B = X[lab == a][:, cols], X[lab == b][:, cols]
            R = np.vstack([A - A.mean(0), B - B.mean(0)])
            lam, E = np.linalg.eigh(R.T @ R / (len(R) - 2))
            lam, E = lam[::-1], E[:, ::-1]
            snr = (E.T @ (A.mean(0) - B.mean(0))) ** 2 / lam
            var_share.append(lam[:8] / lam.sum()); sig_share.append(snr[:8] / snr.sum())
    var_share, sig_share = np.mean(var_share, 0), np.mean(sig_share, 0)
    M = pd.read_csv(ROOT / "results/noise_modes_per_mouse.csv")
    M = M[(M.group == "CTX") & (M.n == 100)]

    fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.1), gridspec_kw=dict(width_ratios=[1.1, 1.1, 0.9]))
    ax = axes[0]
    still = spd < 0.5
    ax.scatter(np.clip(spd[still], -1, None), g[still], s=10, color=BLUE, alpha=0.6, lw=0)
    ax.scatter(spd[~still], g[~still], s=10, color=ORANGE, alpha=0.7, lw=0)
    ax.text(0.03, 0.93, "stationary", color=INK, fontsize=8, transform=ax.transAxes)
    ax.text(0.62, 0.10, "running", color=INK, fontsize=8, transform=ax.transAxes)
    r = np.corrcoef(g, np.log1p(np.clip(spd, 0, None)))[0, 1]
    title(ax, f"(a) Non-visual gain tracks running (r = {r:.2f})")
    ax.set_xlabel("running speed during trial (cm/s)"); ax.set_ylabel(r"gain $\hat g_t$ (non-visual units)")

    ax = axes[1]
    k = np.arange(1, 9)
    ax.bar(k - 0.2, 100 * var_share, width=0.38, color=INK2, label="share of noise variance")
    ax.bar(k + 0.2, 100 * sig_share, width=0.38, color=BLUE, label=r"share of $d'^2$")
    ax.set_xticks(k); ax.set_xlabel(r"noise eigenmode $\alpha$ (largest first)"); ax.set_ylabel("% of total")
    title(ax, "(b) Largest mode: big variance, little signal (mouse 1)")
    ax.legend(fontsize=8, loc="upper right"); ax.grid(axis="x", visible=False)

    ax = axes[2]
    cats = [("cos_e1_gain_null", "permuted\ngain (null)", INK2), ("cos_e1_mean", "mean-response\ndirection", ORANGE),
            ("cos_e1_gain", "gain loading\nvector c", BLUE)]
    for _, row in M.iterrows():
        ax.plot(range(3), [row[c] for c, _, _ in cats], color=GRID, lw=1, zorder=1)
    for i, (c, name, col) in enumerate(cats):
        ax.scatter(np.full(len(M), i), M[c], s=22, color=col, edgecolor="white", lw=0.8, zorder=3)
        ax.plot([i - 0.22, i + 0.22], [M[c].median()] * 2, color=INK, lw=1.6, zorder=4)
    ax.set_xticks(range(3)); ax.set_xticklabels([n for _, n, _ in cats], fontsize=8)
    ax.set_ylim(0, 1.05); ax.set_xlim(-0.5, 2.5); ax.grid(axis="x", visible=False)
    ax.set_ylabel(r"$|\cos(e_1,\cdot)|$, cortex n = 100")
    title(ax, f"(c) e₁ is the gain mode ({M.session.nunique()} mice)")
    fig.tight_layout(); fig.savefig(FIG / "fig2_gain_mode.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 3: direct ceiling test
def fig_ceiling():
    d = pd.concat([pd.read_csv(f) for f in glob.glob(str(ROOT / "results/scaling/*_c0.8_all_complement_scaling.csv"))])
    g = pd.concat([pd.read_csv(f) for f in glob.glob(str(ROOT / "results/scaling/*_c0.8_all_complement_gain.csv"))])
    sd = pd.concat([pd.read_csv(f) for f in glob.glob(str(ROOT / "results/surrogate/*_surrogate_scaling.csv"))])
    sg = pd.concat([pd.read_csv(f) for f in glob.glob(str(ROOT / "results/surrogate/*_surrogate_gain.csv"))])
    C = pd.read_csv(ROOT / "results/ceiling/all_ceiling.csv")
    C = C[(C.group == "CTX") & (C.cfg == "t2_n100")]

    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.2), gridspec_kw=dict(width_ratios=[1.15, 1]))
    ax = axes[0]
    curves = {}
    for name, D, Gd, col in [("real spikes", d, g, BLUE),
                             ("uniform-gain surrogate", sd[(sd.state == "cv0") & (sd.ref == "complement")],
                              sg[(sg.state == "cv0") & (sg.ref == "complement")], AQUA)]:
        D = D[(D.group == "CTX") & (D.sep == 45)]
        allm = []
        for s, q in D.groupby("session"):
            s2 = float(Gd[(Gd.session == s) & (Gd.group == "CTX")].sigma_g2.iloc[0])
            m = q.groupby("n").real.mean() * s2 / 4
            ax.plot(m.index, m.values, color=col, lw=0.9, alpha=0.35)
            allm.append(m)
        mm = pd.concat(allm, axis=1)
        med = mm[mm.notna().sum(1) >= 6].median(1)
        ax.plot(med.index, med.values, color=col, lw=2.2)
        curves[name] = med
    label_end(ax, curves["real spikes"].index[-1], curves["real spikes"].iloc[-1], "real spikes", BLUE)
    label_end(ax, curves["uniform-gain surrogate"].index[-1], curves["uniform-gain surrogate"].iloc[-1],
              "uniform-gain surrogate\n(same recording)", AQUA)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.text(198, 1.05, "uniform-gain ceiling\n$d'^2 = 4/\\sigma_g^2$", fontsize=8, color=INK, ha="right", va="bottom")
    ax.set_xlim(0, 200); ax.set_ylim(0, 3.3)
    ax.set_xlabel("cortical neurons, n"); ax.set_ylabel(r"$R(n)=d'^2(n)\,\sigma_g^2/4$")
    title(ax, f"(a) Cortex crosses the ceiling ({d.session.nunique()} mice, 45° pairs)")

    ax = axes[1]
    order = C[C.data == "real"].sort_values("R").session.tolist()
    x = {s: i for i, s in enumerate(order)}
    for data, col, off in [("uniform_surrogate", AQUA, 0.17), ("real", BLUE, -0.17)]:
        q = C[C.data == data]
        xs = np.array([x[s] for s in q.session]) + off
        ax.errorbar(xs, q.R, yerr=[q.R - q.R_lo, q.R_hi - q.R], fmt="o", ms=5, color=col, mec="white", mew=0.8,
                    elinewidth=1.2, capsize=0)
    ax.axhline(1, color=INK, lw=1, ls="--")
    ax.set_xticks(range(len(order))); ax.set_xticklabels([f"M{i + 1}" for i in range(len(order))], fontsize=8)
    ax.set_xlabel("mouse (sorted by R)"); ax.set_ylabel(r"$R$ at n = 100 (95% jackknife CI)")
    ax.grid(axis="x", visible=False); ax.set_ylim(0, 3.6)
    nr = int((C[C.data == "real"].R_lo > 1).sum())
    ax.text(0.02, 0.97, f"real: CI above 1 in {nr}/{len(order)} mice", transform=ax.transAxes, fontsize=8,
            color=INK, va="top")
    ax.text(0.02, 0.89, f"surrogate: R < 1 in {int((C[C.data == 'uniform_surrogate'].R < 1).sum())}/{len(order)}",
            transform=ax.transAxes, fontsize=8, color=INK, va="top")
    ax.plot([0.005], [0.945], "o", ms=5, color=BLUE, transform=ax.transAxes, clip_on=False)
    ax.plot([0.005], [0.865], "o", ms=5, color=AQUA, transform=ax.transAxes, clip_on=False)
    for t in ax.texts[-2:]:
        t.set_x(0.03)
    title(ax, "(b) Per-mouse test, 0–2 s window")
    fig.tight_layout(); fig.savefig(FIG / "fig3_ceiling_test.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 4: eps0 vs ceiling prediction
def fig_eps0():
    T = pd.read_csv(ROOT / "results/summary_per_mouse.csv")
    A = T[(T.group == "CTX") & (T.sep == 45) & (T.state == "all") & (T.contrast == 0.8) & (T.ref == "complement")]
    Sg = pd.read_csv(ROOT / "results/surrogate/summary_surrogate.csv")
    Su = Sg[(Sg.cv_inj == 0) & (Sg.ref == "complement")]
    R = pd.read_csv(ROOT / "results/rumyantsev_reanalysis_summary.csv")
    fig, ax = plt.subplots(figsize=(4.9, 3.8))
    lim = 0.022
    ax.plot([0, lim], [0, lim], color=INK2, lw=0.9, ls="--")
    ax.axhline(0, color=INK2, lw=0.6)
    ax.text(0.0213, 0.0193, r"ceiling: $\varepsilon_0=\varepsilon_0^*$", fontsize=8, color=INK2, ha="right", va="top")
    ax.text(0.0003, -0.0004, r"pure tax: $\varepsilon_0=0$", fontsize=8, color=INK2, ha="left", va="top")
    series = [(Su, AQUA, "D", "white"), (R, ORANGE, "s", ORANGE), (A, BLUE, "o", BLUE)]
    for q, col, mk, face in series:
        ax.errorbar(q.pred, q.eps0, yerr=[q.eps0 - q.eps0_lo, q.eps0_hi - q.eps0], fmt=mk, ms=5.5, color=col,
                    mfc=face, mec=col if face == "white" else "white", mew=1.1 if face == "white" else 0.8,
                    elinewidth=1, capsize=0, zorder=3)
    ax.text(0.0162, 0.0103, "uniform-gain\nsurrogate\n(same spikes)", fontsize=8, color=INK, va="top")
    ax.text(0.0005, 0.0150, "two-photon calcium\n(Rumyantsev data, 5 mice)", fontsize=8, color=INK)
    ax.text(0.0110, -0.0012, "Neuropixels spikes,\ncortex (8 mice)", fontsize=8, color=INK, va="top")
    ax.set_xlim(0, lim); ax.set_ylim(-0.0068, lim)
    ax.set_xticks([0, 0.005, 0.01, 0.015, 0.02]); ax.set_yticks([-0.005, 0, 0.005, 0.01, 0.015, 0.02])
    ax.set_xlabel(r"uniform-gain prediction $\varepsilon_0^*=(\hat\sigma_g^2-\mathrm{Var}\,\delta)/4$")
    ax.set_ylabel(r"measured $\varepsilon_0$  (95% CI)")
    title(ax, "Calcium sits on the ceiling line; spikes near zero")
    fig.tight_layout(); fig.savefig(FIG / "fig4_eps0_vs_ceiling.png"); plt.close(fig)


# ------------------------------------------------------------------ fig 5: kappa law
def fig_kappa():
    from matplotlib.lines import Line2D
    K = pd.read_csv(ROOT / "results/kappa_test.csv")
    K["contrast"] = K.contrast.astype(str)
    A = K[(K.source == "allen") & (K.group == "CTX") & (K.contrast == "0.8")]

    def med(q):
        q = q.dropna(subset=["phi_meas", "phi_pred"])
        return dict(k=q.kappa_nmax.median(), kl=q.kappa_nmax.quantile(.25), kh=q.kappa_nmax.quantile(.75),
                    y=q.phi_meas.median(), yl=q.phi_meas.quantile(.25), yh=q.phi_meas.quantile(.75),
                    pp=q.phi_pred.median(), m=q.id.nunique())

    spikes = {p: med(A[(A.ref == ("outside" if p == 1.0 else f"outside_thin{p:g}")) & (A.state == "all")])
              for p in [1.0, 0.3, 0.1, 0.05]}
    still = med(A[(A.ref == "outside") & (A.state == "still")])
    calc = med(K[K.source == "calcium"])
    S = K[(K.source == "surrogate") & (K.ref == "outside")]
    surr = {cv: med(S[S.state == f"cv{cv:g}"]) for cv in [0, 0.25, 0.5, 1, 1.5]}

    fig, axes = plt.subplots(1, 2, figsize=(9.8, 3.8), gridspec_kw=dict(width_ratios=[1.35, 1]))
    ax = axes[0]
    kk = np.geomspace(0.01, 30, 200)
    ax.plot(kk, phi_of_kappa(kk, GRID_ALLEN), color=INK2, lw=1.2, zorder=1)
    ax.plot(kk, phi_of_kappa(kk, GRID_CALCIUM), color=INK2, lw=1.2, ls=":", zorder=1)
    ax.axhline(0, color=INK2, lw=0.6)

    def pt(ax, d, col, mk, face, xerr=True, ms=6.5):
        ax.errorbar([d["k"] if xerr else d["pp"]], [d["y"]],
                    xerr=[[d["k"] - d["kl"]], [d["kh"] - d["k"]]] if xerr else None,
                    yerr=[[d["y"] - d["yl"]], [d["yh"] - d["y"]]], fmt=mk, ms=ms, color=col, mfc=face,
                    mec=col if face == "white" else "white", mew=1.2 if face == "white" else 0.9,
                    elinewidth=1.0, capsize=0, zorder=4)

    for axx, xerr in [(axes[0], True), (axes[1], False)]:
        key = "k" if xerr else "pp"
        axx.plot([surr[c][key] for c in surr], [surr[c]["y"] for c in surr], color=AQUA, lw=0.8, zorder=2)
        axx.plot([spikes[p][key] for p in spikes], [spikes[p]["y"] for p in spikes], color=BLUE, lw=0.8, zorder=2)
        for cv, d in surr.items():
            pt(axx, d, AQUA, "D", "white", xerr, ms=5.5)
        for p, d in spikes.items():
            pt(axx, d, RAMP[p], "o", RAMP[p], xerr)
        pt(axx, still, INK2, "o", INK2, xerr)
        pt(axx, calc, ORANGE, "s", ORANGE, xerr)
    for p, d in spikes.items():
        ax.annotate("raw" if p == 1.0 else f"p={p:g}", (d["k"], d["y"]), xytext=(6, 7 if p != 1.0 else -9),
                    textcoords="offset points", fontsize=7.5, color=INK)
    ax.annotate("CV=0", (surr[0]["k"], surr[0]["y"]), xytext=(-4, -11), textcoords="offset points", fontsize=7.5,
                color=INK, ha="right")
    ax.annotate("CV=1.5", (surr[1.5]["k"], surr[1.5]["y"]), xytext=(0, 11), textcoords="offset points",
                fontsize=7.5, color=INK, ha="center")
    handles = [Line2D([], [], color=INK2, lw=1.2, label="theory, n = 20–120"),
               Line2D([], [], color=INK2, lw=1.2, ls=":", label="theory, n = 25–500"),
               Line2D([], [], color=BLUE, marker="o", ms=6, lw=0.8, mec="white",
                      label="spikes, cortex (raw → thinned)"),
               Line2D([], [], color=INK2, marker="o", ms=6, lw=0, mec="white", label="spikes, stationary trials"),
               Line2D([], [], color=ORANGE, marker="s", ms=6, lw=0, mec="white", label="two-photon calcium"),
               Line2D([], [], color=AQUA, marker="D", ms=5, lw=0.8, mfc="white",
                      label="surrogates (uniform gain → CV 1.5)")]
    ax.legend(handles=handles, loc="lower left", fontsize=7.5, handlelength=2.2, borderaxespad=0.3)
    ax.set_xscale("log"); ax.set_xlim(0.01, 40); ax.set_ylim(-0.3, 1.2)
    ax.set_xlabel(r"$\kappa(n_{max})=\mathrm{CV}_\beta^2\,\sigma_g^2\,I_0(n_{max})/4$")
    ax.set_ylabel(r"realized fraction of ceiling, $\varphi=\varepsilon_0/\varepsilon_0^*$")
    title(ax, "(a) One number, κ, sorts ceiling from tax (median, IQR)")

    ax = axes[1]
    ax.plot([-0.2, 1.15], [-0.2, 1.15], color=INK2, lw=0.9, ls="--", zorder=1)
    ax.annotate("stationary", (still["pp"], still["y"]), xytext=(7, -1), textcoords="offset points",
                fontsize=7.5, color=INK, va="center")
    ax.set_xlim(-0.15, 1.12); ax.set_ylim(-0.3, 1.2)
    ax.set_xlabel(r"predicted $\varphi$ (closed form, no free parameters)")
    ax.set_ylabel(r"measured $\varphi$")
    title(ax, "(b) Measured vs zero-parameter prediction")
    fig.tight_layout(); fig.savefig(FIG / "fig5_kappa_law.png"); plt.close(fig)


# ------------------------------------------------------------------ fig S1: Rumyantsev data
def fig_rumyantsev():
    d = pd.read_csv(ROOT / "results" / "rumyantsev_reanalysis.csv")
    m = d.groupby(["mouse", "n"])[["real", "shuf", "gnorm"]].mean().reset_index()
    common = sorted(set.intersection(*[set(m[m.mouse == k].n) for k in m.mouse.unique()]))
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    for col, c, name in [("shuf", ORANGE, "trial-shuffled"), ("gnorm", AQUA, "gain-normalized"), ("real", BLUE, "real")]:
        for k in m.mouse.unique():
            z = m[m.mouse == k]
            ax.plot(z.n, z[col], color=c, lw=1.0, alpha=0.35)
        zz = m[m.n.isin(common)].groupby("n")[col].mean()
        ax.plot(zz.index, zz.values, color=c, lw=2)
        label_end(ax, zz.index[-1], zz.values[-1], name, c, dy={"real": -4, "gnorm": 4}.get(col, 0))
    ax.set_xlabel("neurons, n"); ax.set_ylabel(r"unbiased $d'^2$ (0–1.11 s, $\pm$30°)")
    title(ax, "Rumyantsev 2020 data: gain normalization lifts the plateau")
    ax.set_xlim(0, 600)
    fig.tight_layout(); fig.savefig(FIG / "figS1_rumyantsev_data.png"); plt.close(fig)


# ------------------------------------------------------------------ fig S2: estimator validation
def fig_estimator():
    v = pd.concat([pd.read_csv(f).assign(session=Path(f).stem.split("_")[0])
                   for f in glob.glob(str(ROOT / "results/*_validate_cv.csv"))])
    v = v[(v.group == "CTX") & (v.sep == 45)]
    fig, axes = plt.subplots(1, 2, figsize=(8.4, 3.1))
    for ax, win, ttl in [(axes[0], "int_0-2", "(a) 0–2 s window (main analysis)"),
                         (axes[1], "cum_0-1.11", "(b) 0–1.11 s, Rumyantsev's window")]:
        q = v[v.window == win].groupby(["session", "n"])[["unbiased", "cv"]].mean().reset_index()
        for col, c, name, dy in [("unbiased", BLUE, "unbiased (bias-corrected)", 0),
                                 ("cv", ORANGE, "cross-validated (lower bound)", 0)]:
            for s, z in q.groupby("session"):
                ax.plot(z.n, z[col], color=c, lw=0.9, alpha=0.35)
            zz = q.groupby("n")[col].median()
            ax.plot(zz.index, zz.values, color=c, lw=2)
            label_end(ax, zz.index[-1], zz.values[-1], name, c, dy=dy)
        if win == "cum_0-1.11":
            ax.axhspan(5.3 ** 2, 6.3 ** 2, color=GRID, zorder=0)
            ax.text(212, 5.3 ** 2 - 2, "Rumyantsev 2020 V1\nasymptote ($d'$ 5.3–6.3)", fontsize=7.5, color=INK2,
                    ha="right", va="top")
        ax.set_xlim(0, 215); ax.set_ylim(0, None); ax.set_xlabel("cortical neurons, n"); ax.set_ylabel(r"$d'^2$, 45° pairs")
        title(ax, ttl)
    fig.tight_layout(); fig.savefig(FIG / "figS2_estimator.png"); plt.close(fig)


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "S1", "S2"]
    if "1" in which: fig_theory()
    if "2" in which: fig_gain_mode(str(ROOT / "data/raw/allen_fc/session_766640955.nwb"))
    if "3" in which: fig_ceiling()
    if "4" in which: fig_eps0()
    if "5" in which: fig_kappa()
    if "S1" in which: fig_rumyantsev()
    if "S2" in which: fig_estimator()
    print("figures written to", FIG)
