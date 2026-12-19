"""Final across-mouse statistics for the frozen hypotheses H1-H3 (final research report, 2026-12-13).

Mice are the biological replicates.  Every across-mouse test is reported for all 8 mice and, separately, for the
6 validation mice that were NOT used in the pilot (v1) analysis.  One-sided Wilcoxon signed-rank tests; the smallest
attainable p is 1/256 = 0.0039 (8 mice) and 1/64 = 0.0156 (6 mice).

Inputs (all produced by existing scripts, nothing is re-estimated here except the saturation fit, section S):
  results/validation/*_h1_splithalf.csv   (h_validation.py, part A)
  results/validation/*_h3_estimators.csv  (h_validation.py, part B)
  results/validation/*_leakage.csv        (h_validation.py, part B)
  results/validation/h2_*                 (h2_theory_validation.py)
  results/ceiling/all_ceiling.csv         (ceiling_test.py, trial-jackknife R)
  results/surrogate/summary_surrogate.csv (surrogate_control.py + summarize_controls.py)
  results/summary_per_mouse.csv           (summarize.py)
  results/noise_modes_per_mouse.csv       (noise_modes.py via summarize_controls.py)
  results/scaling/*                       (scaling runs)
Outputs: results/final/*.csv and results/final/final_stats.txt
Usage: python src/final_stats.py
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

sys.path.insert(0, str(Path(__file__).parent))
from summarize import fit

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "final"
OUT.mkdir(parents=True, exist_ok=True)
PILOT = ["766640955", "767871931"]
VALID = ["768515987", "771160300", "771990200", "774875821", "778240327", "778998620"]
SETS = {"all 8": PILOT + VALID, "validation 6": VALID}
rng = np.random.default_rng(0)
L = []


def say(s=""):
    L.append(s)
    print(s)


def wil(x, alt="greater"):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5 or np.all(x == 0):
        return np.nan
    return wilcoxon(x, alternative=alt).pvalue


def boot_ci(x, B=4000):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    m = [np.median(rng.choice(x, len(x))) for _ in range(B)]
    return np.percentile(m, [2.5, 97.5])


def read(pattern):
    fs = sorted(glob.glob(str(ROOT / pattern)))
    d = pd.concat([pd.read_csv(f) for f in fs])
    d["session"] = d.session.astype(str)
    return d


def fmt_p(p):
    return "n/a" if not np.isfinite(p) else f"{p:.4f}"


# =============================================================== H1: split-half noise mode vs brain-wide gain
A = read("results/validation/*_h1_splithalf.csv")
cols = ["cross", "cross_null", "cross_mean", "rel_e1", "rel_c", "lam1_share", "lam1_over_lam2",
        "heldout_var_ratio", "rho_loading_rate", "frac_loading_pos"]
H1m = A.groupby(["session", "window", "group"])[cols].mean().reset_index()
H1m["win_frac_gt_null"] = A.assign(w=A.cross > A.cross_null).groupby(["session", "window", "group"]).w.mean().to_numpy()
H1m["win_frac_gt_mean"] = A.assign(w=A.cross > A.cross_mean).groupby(["session", "window", "group"]).w.mean().to_numpy()
H1m.to_csv(OUT / "h1_splithalf_per_mouse.csv", index=False)
rows = []
say("=" * 100)
say("H1  independent split-half: |cos(e1_A, c_B)| (PC1 of one half vs gain loading of the other half)")
say("    gain from non-visual units; null = gain permuted within condition; alternative = mean-response direction")
for (w, g), q in H1m.groupby(["window", "group"]):
    for sname, mice in SETS.items():
        r = q[q.session.isin(mice)]
        row = dict(window=w, group=g, set=sname, mice=len(r),
                   cross_med=r.cross.median(), null_med=r.cross_null.median(), mean_med=r.cross_mean.median(),
                   mice_cross_gt_null=int((r.cross > r.cross_null).sum()),
                   mice_cross_gt_mean=int((r.cross > r.cross_mean).sum()),
                   p_vs_null=wil(r.cross - r.cross_null), p_vs_mean=wil(r.cross - r.cross_mean),
                   rel_e1_med=r.rel_e1.median(), rel_c_med=r.rel_c.median(),
                   heldout_med=r.heldout_var_ratio.median(), heldout_min=r.heldout_var_ratio.min(),
                   lam1_share_med=r.lam1_share.median(), lam1_over_lam2_med=r.lam1_over_lam2.median(),
                   rho_med=r.rho_loading_rate.median(), mice_rho_pos=int((r.rho_loading_rate > 0).sum()),
                   p_rho=wil(r.rho_loading_rate), fracpos_med=r.frac_loading_pos.median())
        rows.append(row)
        say(f"  {w:>7s} {g:4s} {sname:12s} mice {row['mice']}: cross {row['cross_med']:.3f}  null {row['null_med']:.3f}  "
            f"mean-dir {row['mean_med']:.3f} | >null {row['mice_cross_gt_null']}/{row['mice']} p={fmt_p(row['p_vs_null'])}"
            f"  >mean {row['mice_cross_gt_mean']}/{row['mice']} p={fmt_p(row['p_vs_mean'])}")
        say(f"  {'':>7s} {'':4s} {'':12s} reliab e1 {row['rel_e1_med']:.3f} c {row['rel_c_med']:.3f} | held-out var c/e1 "
            f"{row['heldout_med']:.3f} (min {row['heldout_min']:.3f}) | lam1 share {row['lam1_share_med']:.3f} "
            f"lam1/lam2 {row['lam1_over_lam2_med']:.2f} | rho(loading,rate) {row['rho_med']:.2f} "
            f"({row['mice_rho_pos']}/{row['mice']} > 0, p={fmt_p(row['p_rho'])}) | loadings > 0: {row['fracpos_med']:.2f}")
pd.DataFrame(rows).to_csv(OUT / "h1_group.csv", index=False)

# pre-specified v1 noise-mode test (full data, non-visual gain), replicated on the 6 validation mice
NM = pd.read_csv(ROOT / "results/noise_modes_per_mouse.csv")
NM["session"] = NM.session.astype(str)
say("\nH1  pre-specified v1 test (full-data cosine, non-visual gain, noise_modes.py) on the 6 validation mice:")
for (g, n), q in NM.groupby(["group", "n"]):
    r = q[q.session.isin(VALID)]
    say(f"  {g:4s} n={n:3d}: cos(e1, gain) median {r.cos_e1_gain.median():.3f} [min {r.cos_e1_gain.min():.3f}] vs null "
        f"{r.cos_e1_gain_null.median():.3f}; {int((r.cos_e1_gain > r.cos_e1_gain_null).sum())}/{len(r)} mice, "
        f"p={fmt_p(wil(r.cos_e1_gain - r.cos_e1_gain_null))}; e1 share of d'^2 median {r.snr1_frac.median():.4f}; "
        f"gain share of noise var {r.gain_var_frac.median():.2f}; r(gain, running) {r.r_g_speed.median():.2f}")

# =============================================================== H2: theory (already computed; reprinted)
say("\n" + "=" * 100)
say("H2  exact theory and estimator calibration (h2_theory_validation.py)")
for line in (ROOT / "results/validation/h2_theory_validation.txt").read_text().splitlines():
    say("  " + line)

# =============================================================== H3a: direct ceiling test, trial jackknife
say("\n" + "=" * 100)
say("H3a direct ceiling test R = d'^2 sigma_g^2 / 4 (complement reference, b = 1), trial jackknife (ceiling_test.py)")
C = pd.read_csv(ROOT / "results/ceiling/all_ceiling.csv")
C["session"] = C.session.astype(str)
rows = []
for (cfg, g), q in C.groupby(["cfg", "group"]):
    P = q.pivot(index="session", columns="data", values="R")
    for sname, mice in SETS.items():
        r = q[q.session.isin(mice)]
        re, su = r[r.data == "real"], r[r.data == "uniform_surrogate"]
        pp = P.loc[P.index.isin(mice)]
        row = dict(cfg=cfg, group=g, set=sname, mice=len(re), R_real_med=re.R.median(),
                   R_real_ci=boot_ci(re.R), mice_real_gt1=int((re.R > 1).sum()),
                   mice_real_ci_gt1=int((re.R_lo > 1).sum()), p_real_gt1=wil(np.log(re.R)),
                   R_surr_med=su.R.median(), R_surr_max=su.R.max(), mice_surr_gt1=int((su.R > 1).sum()),
                   mice_real_gt_surr=int((pp.real > pp.uniform_surrogate).sum()),
                   p_real_gt_surr=wil(np.log(pp.real / pp.uniform_surrogate)))
        rows.append(row)
        say(f"  {cfg:11s} {g:4s} {sname:12s}: real R median {row['R_real_med']:.2f} [{row['R_real_ci'][0]:.2f}, "
            f"{row['R_real_ci'][1]:.2f}], >1 in {row['mice_real_gt1']}/{row['mice']} (jackknife CI >1: "
            f"{row['mice_real_ci_gt1']}), p={fmt_p(row['p_real_gt1'])} | uniform surrogate median {row['R_surr_med']:.2f} "
            f"max {row['R_surr_max']:.2f} | real > surrogate {row['mice_real_gt_surr']}/{row['mice']} "
            f"p={fmt_p(row['p_real_gt_surr'])}")
pd.DataFrame(rows).drop(columns=["R_real_ci"]).to_csv(OUT / "h3_ceiling_group.csv", index=False)

# =============================================================== H3b: estimator comparison (bias-corrected vs CV)
say("\nH3b estimator comparison (h_validation.py part B; same 30 subsets x 45 deg pairs, n = 100, 0-2 s)")
B3 = read("results/validation/*_h3_estimators.csv")
E = B3.groupby(["session", "data"]).agg(d2_unb=("d2_unbiased", "mean"), d2_cv=("d2_cv", "mean"),
                                        s2=("sigma_g2", "mean")).reset_index()
E["R_unb"], E["R_cv"] = E.d2_unb * E.s2 / 4, E.d2_cv * E.s2 / 4
E["cv_over_unb"] = E.d2_cv / E.d2_unb
E.to_csv(OUT / "h3_estimators_per_mouse.csv", index=False)
W = E.pivot(index="session", columns="data", values=["R_unb", "R_cv"])
for sname, mice in SETS.items():
    w = W.loc[W.index.isin(mice)]
    for est in ["R_unb", "R_cv"]:
        re, su = w[(est, "real")], w[(est, "uniform_surrogate")]
        ratio = re / su
        say(f"  {sname:12s} {est:5s}: real median {re.median():.2f} (>1 in {int((re > 1).sum())}/{len(re)}, "
            f"p={fmt_p(wil(np.log(re)))}) | surrogate median {su.median():.2f} (max {su.max():.2f}) | "
            f"real/surrogate median {ratio.median():.2f}, real > surrogate {int((ratio > 1).sum())}/{len(re)}, "
            f"p={fmt_p(wil(np.log(ratio)))}")
r_cv = E[E.data == "real"].cv_over_unb
say(f"  cross-validated / bias-corrected d'^2 (real): median {r_cv.median():.3f} [{r_cv.min():.3f}, {r_cv.max():.3f}]; "
    f"calibration with known truth predicts ~0.63 (h2 c)")

# =============================================================== leakage
say("\nLeakage check: labels permuted within each 45 deg pair, gain re-estimated with the permuted labels")
LK = read("results/validation/*_leakage.csv")
lk_rows = []
for sid, q in LK.groupby("session"):
    t, p = q[q.rep == -1], q[q.rep >= 0]
    lk_rows.append(dict(session=sid, true_real=t.d2_real_perm.mean(), true_norm=t.d2_norm_perm.mean(),
                        perm_real=p.d2_real_perm.mean(), perm_real_se=p.d2_real_perm.std() / np.sqrt(len(p)),
                        perm_norm=p.d2_norm_perm.mean(), perm_norm_se=p.d2_norm_perm.std() / np.sqrt(len(p)),
                        n_perm=len(p)))
LKm = pd.DataFrame(lk_rows)
LKm.to_csv(OUT / "leakage_per_mouse.csv", index=False)
for _, r in LKm.iterrows():
    say(f"  {r.session}: true labels d'^2 real {r.true_real:6.1f} norm {r.true_norm:6.1f} | permuted real "
        f"{r.perm_real:+.2f} +/- {r.perm_real_se:.2f}  norm {r.perm_norm:+.2f} +/- {r.perm_norm_se:.2f}  "
        f"({r.n_perm} permutations)")
say(f"  max |permuted mean| / true-label value: real {np.max(np.abs(LKm.perm_real) / LKm.true_real):.4f}, "
    f"norm {np.max(np.abs(LKm.perm_norm) / LKm.true_norm):.4f}")

# =============================================================== H3c: controlled surrogate sweep (matched conditions)
say("\nH3c controlled comparison: same recording, same trials, same sigma_g^2; only the CV of the injected coupling varies")
SS = pd.read_csv(ROOT / "results/surrogate/summary_surrogate.csv")
SS["session"] = SS.session.astype(str)
SS = SS[(SS.group == "CTX") & (SS.sep == 45)]
sw_rows = []
for (ref, sid), q in SS.groupby(["ref", "session"]):
    q = q.sort_values("cv_inj")
    sw_rows.append(dict(ref=ref, session=sid, rho_R=spearmanr(q.cv_inj, q.R).correlation,
                        rho_phi=spearmanr(q.cv_inj, q.phi).correlation,
                        R_cv0=q.R.iloc[0], R_cv15=q.R.iloc[-1], phi_cv0=q.phi.iloc[0], phi_cv15=q.phi.iloc[-1]))
SW = pd.DataFrame(sw_rows)
SW.to_csv(OUT / "h3_surrogate_sweep_per_mouse.csv", index=False)
for ref in ["complement", "outside"]:
    for v in ["R", "phi"]:
        tab = SS[SS.ref == ref].pivot(index="session", columns="cv_inj", values=v)
        say(f"  {ref} {v} by injected CV:\n" + "\n".join("    " + l for l in tab.round(2).to_string().splitlines()))
for ref, q in SW.groupby("ref"):
    for sname, mice in SETS.items():
        r = q[q.session.isin(mice)]
        say(f"  {ref:10s} {sname:12s}: R monotone increasing in {int((r.rho_R > 0.999).sum())}/{len(r)} mice "
            f"(median rho {r.rho_R.median():.2f}); phi monotone decreasing in {int((r.rho_phi < -0.999).sum())}/{len(r)} "
            f"(median rho {r.rho_phi.median():.2f}) | R cv1.5 vs cv0: {r.R_cv15.median():.2f} vs {r.R_cv0.median():.2f}, "
            f"p={fmt_p(wil(np.log(r.R_cv15 / r.R_cv0)))} | phi cv1.5 vs cv0: {r.phi_cv15.median():.2f} vs "
            f"{r.phi_cv0.median():.2f}, p={fmt_p(wil(r.phi_cv0 - r.phi_cv15))}")

# =============================================================== H3d: real data vs sweep and measured coupling CV
say("\nH3d real data vs the sweep (same pipeline, n_max = 120, complement reference) and the measured coupling CV")
T = pd.read_csv(ROOT / "results/summary_per_mouse.csv")
T["session"] = T.session.astype(str)
real = T[(T.state == "all") & (T.contrast == 0.8) & (T.ref == "complement") & (T.group == "CTX") & (T.sep == 45)]
CC = read("results/scaling/*_complement_coupling.csv")
CC = CC[(CC.ref == "complement") & (CC.group == "CTX") & (CC.contrast == 0.8) & (CC.state == "all")]
say("    POST HOC consistency check: surrogate value interpolated at the MEASURED coupling CV of each mouse")
say("    (split-half, attenuation-corrected; clipped to the swept range 0-1.5) vs the real value")
eq_rows = []
for sid in PILOT + VALID:
    q = SS[(SS.ref == "complement") & (SS.session == sid)].sort_values("cv_inj")
    r = real[real.session == sid].iloc[0]
    cvh = float(CC[CC.session == sid].cv_half.iloc[0])
    x = min(cvh, q.cv_inj.max())
    eq_rows.append(dict(session=sid, cohort="pilot" if sid in PILOT else "validation", cv_half=cvh,
                        R_real=r.R, phi_real=r.phi, eps0=r.eps0, eps0_lo=r.eps0_lo, eps0_hi=r.eps0_hi, pred=r.pred,
                        sigma_g2=r.sigma_g2, d2_real=r.d2_real, R_surr_at_cv=float(np.interp(x, q.cv_inj, q.R)),
                        phi_surr_at_cv=float(np.interp(x, q.cv_inj, q.phi)), R_surr_cv0=float(q.R.iloc[0])))
EQ = pd.DataFrame(eq_rows)
EQ.to_csv(OUT / "h3_real_vs_sweep_per_mouse.csv", index=False)
for _, r in EQ.iterrows():
    say(f"  {r.session} ({r.cohort:10s}): measured CV(beta) {r.cv_half:.2f} | R real {r.R_real:.2f} vs surrogate at "
        f"that CV {r.R_surr_at_cv:.2f} (uniform: {r.R_surr_cv0:.2f}) | phi real {r.phi_real:.2f} vs surrogate "
        f"{r.phi_surr_at_cv:.2f}")
for sname, mice in SETS.items():
    e = EQ[EQ.session.isin(mice)]
    say(f"  {sname}: phi median {e.phi_real.median():.2f} [{boot_ci(e.phi_real)[0]:.2f}, {boot_ci(e.phi_real)[1]:.2f}]; "
        f"eps0 < prediction in {int((e.eps0_hi < e.pred).sum())}/{len(e)} (CI), p={fmt_p(wil(e.pred - e.eps0))}")
    say(f"     R real median {e.R_real.median():.2f} vs surrogate-at-measured-CV {e.R_surr_at_cv.median():.2f}; per-mouse "
        f"ratio real/surrogate {np.median(e.R_real / e.R_surr_at_cv):.2f} [{(e.R_real / e.R_surr_at_cv).min():.2f}, "
        f"{(e.R_real / e.R_surr_at_cv).max():.2f}], two-sided p={fmt_p(wil(np.log(e.R_real / e.R_surr_at_cv), 'two-sided'))}"
        f" | phi real {e.phi_real.median():.2f} vs {e.phi_surr_at_cv.median():.2f}, two-sided "
        f"p={fmt_p(wil(e.phi_real - e.phi_surr_at_cv, 'two-sided'))}")
say("  EXPLORATORY (8 mice, not powered): Spearman across mice")
for x_, y in [("R_surr_at_cv", "R_real"), ("phi_surr_at_cv", "phi_real"), ("cv_half", "R_real"),
              ("cv_half", "phi_real"), ("sigma_g2", "R_real"), ("sigma_g2", "d2_real")]:
    rho = spearmanr(EQ[x_], EQ[y])
    say(f"    {x_} vs {y}: rho = {rho.correlation:+.2f}, two-sided p = {rho.pvalue:.3f}")
jk = C[(C.cfg == "t2_n100") & (C.group == "CTX") & (C.data == "real")].set_index("session").R
rho = spearmanr(EQ.set_index("session").cv_half.loc[jk.index], jk)
say(f"    measured CV(beta) vs jackknife R (n = 100, 0-2 s): rho = {rho.correlation:+.2f}, two-sided p = {rho.pvalue:.3f}")

# =============================================================== S: overall saturation vs the gain-specific ceiling
say("\n" + "=" * 100)
say("S   overall saturation vs the gain ceiling (CTX, complement reference, contrast 0.8, all trials, 45 deg pairs)")
say("    fit 1/d'^2(n) = eps + a/n, n = 20..120 (bias-corrected d'^2), bootstrap over the 40 random subsets")
say("    overall saturation: eps_real > 0.  Gain ceiling (uniform coupling): eps_real >= 1/d'^2(n) >= sigma^2/4 at every n")
D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_c0.8_all_complement_scaling.csv")))])
D["session"] = D.session.astype(str)
G = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/scaling/*_c0.8_all_complement_gain.csv")))])
G["session"] = G.session.astype(str)
D = D[(D.group == "CTX") & (D.sep == 45) & (D.n >= 20)]
s_rows = []
for sid, q in D.groupby("session"):
    r = q.groupby(["n", "rep"])[["real", "gnorm"]].mean()
    ns = np.sort(r.index.get_level_values(0).unique()).astype(float)
    arrs = {n: r.loc[int(n)].to_numpy() for n in ns}

    def stat(means):
        er, ar = fit(ns, 1 / means[:, 0])
        en, an = fit(ns, 1 / means[:, 1])
        return np.array([er, en, er - en, means[-1, 0]])

    pt = stat(np.array([arrs[n].mean(0) for n in ns]))
    bs = np.array([stat(np.array([arrs[n][rng.integers(0, len(arrs[n]), len(arrs[n]))].mean(0) for n in ns]))
                   for _ in range(1000)])
    lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
    s2 = float(G[(G.session == sid) & (G.group == "CTX")].sigma_g2.iloc[0])
    s_rows.append(dict(session=sid, sigma_g2=s2, ceil_eps=s2 / 4, eps_real=pt[0], eps_real_lo=lo[0], eps_real_hi=hi[0],
                       eps_norm=pt[1], eps_norm_lo=lo[1], eps_norm_hi=hi[1], eps_gain=pt[2], eps_gain_lo=lo[2],
                       eps_gain_hi=hi[2], inv_d2_nmax=1 / pt[3], n_max=int(ns[-1])))
S = pd.DataFrame(s_rows)
S["ratio_eps_to_ceiling"] = S.eps_real / S.ceil_eps
S.to_csv(OUT / "saturation_per_mouse.csv", index=False)
for _, r in S.iterrows():
    say(f"  {r.session}: eps_real {r.eps_real:.5f} [{r.eps_real_lo:.5f}, {r.eps_real_hi:.5f}] | eps_norm {r.eps_norm:.5f} "
        f"[{r.eps_norm_lo:.5f}, {r.eps_norm_hi:.5f}] | gain-ceiling value sigma^2/4 {r.ceil_eps:.5f} | "
        f"1/d'^2(120) {r.inv_d2_nmax:.5f} | eps_real / (sigma^2/4) {r.ratio_eps_to_ceiling:.2f}")
for sname, mice in SETS.items():
    s = S[S.session.isin(mice)]
    say(f"  {sname}: overall saturation detectable (eps_real CI > 0) in {int((s.eps_real_lo > 0).sum())}/{len(s)}, "
        f"Wilcoxon eps_real > 0 p={fmt_p(wil(s.eps_real))}; eps_real < sigma^2/4 in {int((s.eps_real_hi < s.ceil_eps).sum())}"
        f"/{len(s)} (CI), p={fmt_p(wil(s.ceil_eps - s.eps_real))}; 1/d'^2(120) < sigma^2/4 in "
        f"{int((s.inv_d2_nmax < s.ceil_eps).sum())}/{len(s)}; median eps_real/(sigma^2/4) {s.ratio_eps_to_ceiling.median():.2f}"
        f"; gain-normalized eps CI > 0 in {int((s.eps_norm_lo > 0).sum())}/{len(s)}")

# =============================================================== pre-specified v1 tests on the 6 validation mice
say("\n" + "=" * 100)
say("PRE-SPECIFIED v1 tests (outside reference, b = 1 assumed, 45 deg, contrast 0.8, all trials), 6 validation mice only")
v1 = T[(T.state == "all") & (T.contrast == 0.8) & (T.ref == "outside") & (T.sep == 45) & T.group.isin(["CTX", "VISp"])
       & T.session.isin(VALID)].copy()
v1["ceil_v1"] = v1.sigma_g2 / 4
v1["R_b1"] = v1.d2_real * v1.sigma_g2 / 4
v1.to_csv(OUT / "prespecified_v1_validation_mice.csv", index=False)
for g, q in v1.groupby("group"):
    say(f"  {g:4s} ({len(q)} mice): eps0 upper CI < sigma^2/4 in {int((q.eps0_hi < q.ceil_v1).sum())}/{len(q)}, "
        f"Wilcoxon p={fmt_p(wil(q.ceil_v1 - q.eps0))} | d'^2(n_max) > 4/sigma^2 in {int((q.R_b1 > 1).sum())}/{len(q)}, "
        f"median d'^2 sigma^2/4 = {q.R_b1.median():.2f}, p={fmt_p(wil(np.log(q.R_b1)))} | attenuation-corrected b median "
        f"{q.b.median():.2f}")
say("  caveat: both v1 criteria assume b = 1; the outside-reference coupling is b < 1 in several mice, which makes")
say("  passing them partly expected without heterogeneity (resolved post hoc by the complement reference, H3a).")

(OUT / "final_stats.txt").write_text("\n".join(L) + "\n")
