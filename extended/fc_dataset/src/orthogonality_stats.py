"""Group statistics and pre-registered decision rules for the orthogonality study.

Usage: python src/orthogonality_stats.py stage1|stage2|stage3
Unit of replication = mouse. Exact Wilcoxon signed-rank tests; 95% bootstrap CI of the median over mice.
Alignment indices are ratios of means over the 20 split evaluations of each subset x pair (pre-registration,
correction 2), then averaged over subsets and pairs per mouse.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "orthogonality"
PILOT = ["766640955", "767871931"]
VALID = ["768515987", "771160300", "771990200", "774875821", "778240327", "778998620"]
LABEL = {s: f"M{i + 1}" for i, s in enumerate(PILOT + VALID)}
COHORTS = {"all 8": PILOT + VALID, "validation 6": VALID}
LINES = []


def say(*a):
    s = " ".join(str(x) for x in a)
    LINES.append(s)
    print(s)


def read(stage):
    fs = sorted(OUT.glob(f"*_stage{stage}.csv"))
    d = pd.concat([pd.read_csv(f, dtype={"session": str}) for f in fs], ignore_index=True)
    return d


def boot_ci(x, rng=None, B=10000):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    rng = rng or np.random.default_rng(0)
    med = np.median(x[rng.integers(0, len(x), (B, len(x)))], axis=1)
    return np.percentile(med, [2.5, 97.5])


def wil(x, alternative="two-sided"):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 5 or np.all(x == 0):
        return np.nan
    return float(wilcoxon(x, alternative=alternative, method="exact").pvalue)


def holm(ps):
    ps = np.asarray(ps, float)
    order = np.argsort(ps)
    adj = np.empty_like(ps)
    run = 0.0
    for r, i in enumerate(order):
        run = max(run, (len(ps) - r) * ps[i])
        adj[i] = min(run, 1.0)
    return adj


def rom(df, keys, cols, den):
    """Ratio of means: for each group, n * sum(A/n * den) / sum(den) for each alignment column."""
    g = df.assign(**{f"_num_{c}": df[c] / df.n * df[den] for c in cols})
    agg = g.groupby(keys).agg(**{f"_num_{c}": (f"_num_{c}", "sum") for c in cols}, _den=(den, "sum"),
                              n=("n", "first"))
    return pd.DataFrame({c: agg.n * agg[f"_num_{c}"] / agg._den for c in cols})


def classify_rand(med, p, ci):
    if np.isfinite(p) and p < 0.05 and med <= 0.5:
        return "more orthogonal than random"
    if np.isfinite(p) and p < 0.05 and med >= 2:
        return "more aligned than random"
    if (not np.isfinite(p) or p >= 0.05) and ci[0] >= 0.5 and ci[1] <= 2:
        return "consistent with random geometry"
    return "inconclusive"


# ----------------------------------------------------------------------------- stage 1
def stage1():
    d = read(1)
    acols = [f"A_e{k}" for k in range(1, 11)] + ["A_rand"]
    keys = ["session", "window", "pop", "sep", "subset", "A", "B"]
    blk = rom(d, keys, acols, "D2_unb")
    extra = d.groupby(keys).agg(A_noise=("A_noise", "mean"), rel_e1=("rel_e1", "mean"),
                                lam1_share=("lam1_share", "mean"), D2=("D2_unb", "mean"), n=("n", "first"))
    blk = blk.join(extra).reset_index()
    # SNR diagnostic: |Delta|^2 relative to its sampling noise is not stored per row; report D2 only
    pm = blk.groupby(["session", "window", "pop", "sep"]).mean(numeric_only=True).reset_index()
    pm["A_e2_10_median"] = pm[[f"A_e{k}" for k in range(2, 11)]].median(axis=1)
    pm["c2_e1"] = pm.A_e1 / pm.n
    pm["theta_e1_deg"] = np.degrees(np.arccos(np.sqrt(np.clip(pm.c2_e1, 0, 1))))
    pm["mouse"] = pm.session.map(LABEL)
    pm.to_csv(OUT / "stage1_per_mouse.csv", index=False)

    say("=" * 100)
    say("STAGE 1 - geometry of the dominant noise mode vs the signal (A = n cos^2; random geometry A = 1)")
    say("=" * 100)
    rows = []
    for window in ["w0_2", "w0_111"]:
        for sepc in ["45", "90", "135"]:
            for pop in ["CTX", "VISp"]:
                q = pm[(pm.window == window) & (pm["pop"] == pop) & (pm.sep == int(sepc))].set_index("session")
                if q.empty:
                    continue
                for coh, ss in COHORTS.items():
                    x = q.loc[[s for s in ss if s in q.index]]
                    A1 = x.A_e1.to_numpy()
                    p = wil(A1 - 1)
                    ci = boot_ci(A1)
                    rows.append(dict(
                        window=window, sep=int(sepc), pop=pop, cohort=coh, mice=len(x),
                        A1_median=np.median(A1), A1_ci_lo=ci[0], A1_ci_hi=ci[1], p_A1_vs_1=p,
                        n_above_1=int((A1 > 1).sum()), c2_median=np.median(x.c2_e1),
                        theta_median=np.median(x.theta_e1_deg), S1_abs=bool(np.median(x.c2_e1) <= 0.0625),
                        S1_rand=classify_rand(np.median(A1), p, ci),
                        A_rand_median=np.median(x.A_rand), A_e2_10_median=np.median(x.A_e2_10_median),
                        p_A1_lt_other=wil(A1 - x.A_e2_10_median.to_numpy(), "less"),
                        n_A1_lt_other=int((A1 < x.A_e2_10_median.to_numpy()).sum()),
                        A_noise_median=np.median(x.A_noise), p_A1_lt_noise=wil(A1 - x.A_noise.to_numpy(), "less"),
                        rel_e1_median=np.median(x.rel_e1), lam1_share_median=np.median(x.lam1_share)))
    G = pd.DataFrame(rows)
    prim = (G.window == "w0_2") & (G.sep == 45)
    for coh in COHORTS:
        m = prim & (G.cohort == coh)
        G.loc[m, "p_A1_vs_1_holm"] = holm(G.loc[m, "p_A1_vs_1"].to_numpy())
    G.to_csv(OUT / "stage1_group.csv", index=False)

    say("\nPer mouse, PRIMARY (0-2 s, 45 deg pairs): A1 = n cos^2(e1, Delta), angle, references")
    show = pm[(pm.window == "w0_2") & (pm.sep == 45)].sort_values(["pop", "mouse"])
    say(show[["pop", "mouse", "n", "A_e1", "theta_e1_deg", "A_rand", "A_e2_10_median", "A_noise", "rel_e1",
              "lam1_share"]].round(3).to_string(index=False))
    say("\nGroup results (Wilcoxon exact, two-sided for A1 vs 1; one-sided for A1 < references)")
    cols = ["window", "sep", "pop", "cohort", "mice", "A1_median", "A1_ci_lo", "A1_ci_hi", "p_A1_vs_1",
            "n_above_1", "theta_median", "S1_abs", "S1_rand", "A_e2_10_median", "p_A1_lt_other", "n_A1_lt_other",
            "A_noise_median", "p_A1_lt_noise", "rel_e1_median"]
    with pd.option_context("display.width", 250):
        say(G[cols].round(4).to_string(index=False))
    say("\nHolm across the two populations (primary: 0-2 s, 45 deg):")
    say(G.loc[prim, ["pop", "cohort", "p_A1_vs_1", "p_A1_vs_1_holm"]].round(4).to_string(index=False))
    (OUT / "stage1_stats.txt").write_text("\n".join(LINES) + "\n")


# ----------------------------------------------------------------------------- stage 2
def stage2():
    d = read(2)
    vcols = ["V_M0", "V_M1", "V_M2", "V_M3", "V_M4", "V_M4shuf", "V_ceil", "V_M4q", "dV_spec", "rho_rot"]
    ccols = [c for c in d.columns if c.startswith("c2e1_") or c.startswith("sim_")]
    say("=" * 100)
    say("STAGE 2 - held-out prediction of the pair's dominant noise mode (CTX; pre-registered stop for VISp)")
    say("=" * 100)
    rows, per = [], []
    for subset_name, q0 in [("all 6 pairs", d), ("45 deg pairs", d[d.sep == 45])]:
        pm = q0.groupby(["session", "pop"])[vcols + ccols].mean().reset_index()
        pm["V_norm"] = pm.V_M4 / pm.V_ceil
        pm["F"] = pm.dV_spec / pm.rho_rot
        pm["mouse"] = pm.session.map(LABEL)
        pm["pairs"] = subset_name
        per.append(pm)
        for pop in pm["pop"].unique():
            for coh, ss in COHORTS.items():
                x = pm[(pm["pop"] == pop) & pm.session.isin(ss)]
                Fci = boot_ci(x.F)
                r = dict(pairs=subset_name, pop=pop, cohort=coh, mice=len(x),
                         V_norm_median=x.V_norm.median(), a_capture=bool(x.V_norm.median() >= 0.90),
                         dV_spec_median=x.dV_spec.median(), n_dV_pos=int((x.dV_spec > 0).sum()),
                         p_dV_spec=wil(x.dV_spec, "greater"), rho_rot_median=x.rho_rot.median(),
                         F_median=x.F.median(), F_ci_lo=Fci[0], F_ci_hi=Fci[1])
                r["b_specific"] = bool(r["p_dV_spec"] < 0.05 and r["n_dV_pos"] >= (6 if coh == "all 8" else 5))
                r["c_practical"] = bool(r["F_median"] >= 0.5)
                r["powered"] = bool(r["rho_rot_median"] >= 0.02)
                for m in ["M0", "M1", "M2", "M3", "M4", "M4shuf", "ceil"]:
                    r[f"V_{m}"] = x[f"V_{m}"].median()
                for a, b in [("M4", "M1"), ("M4", "M2"), ("M4", "M3"), ("M4", "M4shuf")]:
                    diff = (x[f"V_{a}"] - x[f"V_{b}"]).to_numpy()
                    r[f"p_{a}>{b}"] = wil(diff, "greater")
                    r[f"n_{a}>{b}"] = int((diff > 0).sum())
                for m in ["M1", "M2", "M3", "M4", "ceil"]:
                    r[f"c2e1_{m}"] = x[f"c2e1_{m}"].median()
                    r[f"sim_{m}"] = x[f"sim_{m}"].median()
                if r["a_capture"] and r["b_specific"] and r["c_practical"]:
                    v = "supported"
                elif r["a_capture"] and r["b_specific"]:
                    v = "partially supported (mixed multiplicative + additive)"
                elif (not r["a_capture"]) or ((not r["b_specific"]) and r["powered"] and r["F_ci_hi"] < 0.25):
                    v = "not supported"
                else:
                    v = "inconclusive"
                r["verdict"] = v
                r["stop_stage3"] = bool(r["V_norm_median"] < 0.80 or r["F_ci_hi"] < 0.25)
                rows.append(r)
    G = pd.DataFrame(rows)
    P = pd.concat(per)
    P.to_csv(OUT / "stage2_per_mouse.csv", index=False)
    G.to_csv(OUT / "stage2_group.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        say("\nPer mouse (all 6 pairs): held-out variance captured V (fraction of the top-mode variance)")
        x = P[P.pairs == "all 6 pairs"].sort_values("mouse")
        say(x[["pop", "mouse", "V_M0", "V_M1", "V_M2", "V_M3", "V_M4", "V_M4shuf", "V_ceil", "V_norm", "dV_spec",
               "rho_rot", "F"]].round(3).to_string(index=False))
        say("\nGroup (decision rules: (a) V_norm >= 0.90; (b) dV_spec > 0 one-sided p < .05 and >= 6/8 [5/6];"
            " (c) F >= 0.5; power: rho_rot >= 0.02)")
        say(G[["pairs", "pop", "cohort", "mice", "V_norm_median", "a_capture", "dV_spec_median", "n_dV_pos",
               "p_dV_spec", "b_specific", "rho_rot_median", "powered", "F_median", "F_ci_lo", "F_ci_hi",
               "c_practical", "verdict", "stop_stage3"]].round(4).to_string(index=False))
        say("\nSecondary: model comparisons (median V; one-sided Wilcoxon, mice in favour)")
        say(G[["pairs", "pop", "cohort", "V_M0", "V_M1", "V_M2", "V_M3", "V_M4", "V_M4shuf", "V_ceil",
               "p_M4>M1", "n_M4>M1", "p_M4>M2", "n_M4>M2", "p_M4>M3", "n_M4>M3", "p_M4>M4shuf",
               "n_M4>M4shuf"]].round(4).to_string(index=False))
        say("\nSecondary: cos^2 with held-out e1, and off-diagonal covariance similarity (medians)")
        say(G[["pairs", "pop", "cohort"] + [f"c2e1_{m}" for m in ["M1", "M2", "M3", "M4", "ceil"]]
              + [f"sim_{m}" for m in ["M1", "M2", "M3", "M4", "ceil"]]].round(3).to_string(index=False))
    (OUT / "stage2_stats.txt").write_text("\n".join(LINES) + "\n")


# ----------------------------------------------------------------------------- stage 3
def classify_Z(med, p, ci):
    if np.isfinite(p) and p < 0.05 and med <= 0.5:
        return "systematic over-cancellation"
    if np.isfinite(p) and p < 0.05 and med >= 2:
        return "systematic imbalance"
    if (not np.isfinite(p) or p >= 0.05) and ci[0] >= 0.5 and ci[1] <= 2:
        return "incidental (random-sign level)"
    return "inconclusive"


def stage3():
    d = read(3)
    say("=" * 100)
    say("STAGE 3 - origin of the (near-)orthogonality (CTX)")
    say("=" * 100)
    keys = ["session", "pop", "sep", "subset", "A", "B"]
    # ratio-of-means alignment indices per subset x pair (A_obs uses the o-half Delta, the others the h-half)
    a_obs = rom(d, keys, ["A_obs"], "D2_o")
    a_h = rom(d, keys, ["A_model", "A_unif", "A_shuf"], "D2_h")
    blk = a_obs.join(a_h).reset_index()
    pair = d.groupby(["session", "pop", "sep", "A", "B"]).agg(
        s_obs=("s_obs", "mean"), s_model=("s_model", "mean"), s_unif=("s_unif", "mean"),
        N_unif=("N_unif", "mean"), N_het=("N_het", "mean"), T=("T", "mean"), G=("G", "mean"),
        T_flip=("T_flip", "mean"), net_to_gross=("net_to_gross", "mean"), share_pos=("share_pos", "mean"),
        rho_beta_pref=("rho_beta_pref", "mean"), beta_cv=("beta_cv", "mean"),
        beta_frac_pos=("beta_frac_pos", "mean")).reset_index()
    half = d.groupby(["session", "pop", "A", "B", "dir"]).s_obs.mean().unstack("dir")
    rel = half.groupby(["session", "pop"]).apply(lambda x: np.corrcoef(x[0], x[1])[0, 1]).rename("rel_s_obs")
    out_rows, per_rows = [], []
    for subset_name, sel in [("all 6 pairs", lambda x: x), ("45 deg pairs", lambda x: x[x.sep == 45])]:
        b = sel(blk).groupby(["session", "pop"])[["A_obs", "A_model", "A_unif", "A_shuf"]].mean()
        pr = sel(pair)
        g = pr.groupby(["session", "pop"])
        pm = b.join(g.apply(lambda x: np.corrcoef(x.s_obs, x.s_model)[0, 1] if len(x) > 2 else np.nan).rename("r_obs_model"))
        pm = pm.join(g.apply(lambda x: np.corrcoef(x.s_obs, x.s_unif)[0, 1] if len(x) > 2 else np.nan).rename("r_obs_unif"))
        pm = pm.join(g.apply(lambda x: x["T"].sum() / x.G.sum()).rename("Z"))
        pm = pm.join(g.apply(lambda x: x.T_flip.sum() / x.G.sum()).rename("Z_flip_check"))
        pm = pm.join(g[["net_to_gross", "share_pos", "rho_beta_pref", "beta_cv", "beta_frac_pos"]].mean())
        pm = pm.join(g.apply(lambda x: np.mean(np.abs(x.N_het) / (np.abs(x.N_unif) + np.abs(x.N_het)))).rename("het_share"))
        pm = pm.join(rel)
        pm["R_beta"] = pm.A_model / pm.A_shuf
        with np.errstate(divide="ignore", invalid="ignore"):
            lr = np.abs(np.log(pm.A_model / pm.A_obs))
        pm["abs_log_ratio"] = np.where((pm.A_model > 0) & (pm.A_obs > 0), lr, np.inf)   # undefined -> disagreement
        pm = pm.reset_index()
        pm["mouse"] = pm.session.map(LABEL)
        pm["pairs"] = subset_name
        per_rows.append(pm)
        for coh, ss in COHORTS.items():
            x = pm[pm.session.isin(ss)]
            nreq = 6 if coh == "all 8" else 5
            z = np.arctanh(np.clip(x.r_obs_model, -0.999, 0.999))
            ciZ = boot_ci(x.Z)
            pZ = wil(x.Z - 1)
            pR = wil(x.A_model - x.A_shuf)
            r = dict(pairs=subset_name, cohort=coh, mice=len(x),
                     r_median=x.r_obs_model.median(), n_r_pos=int((x.r_obs_model > 0).sum()), p_r=wil(z, "greater"),
                     r_unif_median_desc=x.r_obs_unif.median(),
                     A_obs_median=x.A_obs.median(), A_model_median=x.A_model.median(), A_unif_median=x.A_unif.median(),
                     A_shuf_median=x.A_shuf.median(), abs_log_ratio_median=float(np.median(x.abs_log_ratio)),
                     rel_s_obs_median=x.rel_s_obs.median(),
                     Z_median=x.Z.median(), Z_ci_lo=ciZ[0], Z_ci_hi=ciZ[1], p_Z_vs_1=pZ,
                     n_Z_above_1=int((x.Z > 1).sum()), Z_flip_check_median=x.Z_flip_check.median(),
                     R_beta_median=x.R_beta.median(), p_model_vs_shuf=pR, n_model_lt_shuf=int((x.A_model < x.A_shuf).sum()),
                     p_model_vs_unif=wil(x.A_model - x.A_unif), n_model_lt_unif=int((x.A_model < x.A_unif).sum()),
                     net_to_gross_median=x.net_to_gross.median(), share_pos_median=x.share_pos.median(),
                     het_share_median=x.het_share.median(), rho_beta_pref_median=x.rho_beta_pref.median(),
                     p_rho_beta_pref=wil(x.rho_beta_pref), beta_cv_median=x.beta_cv.median())
            r["3a_correlation"] = bool(r["p_r"] < 0.05 and r["n_r_pos"] >= nreq)
            r["3a_magnitude"] = bool(r["abs_log_ratio_median"] <= np.log(2))
            r["3a_powered"] = bool(r["rel_s_obs_median"] >= 0.3)
            r["3a_met"] = r["3a_correlation"] and r["3a_magnitude"]
            r["3b"] = classify_Z(r["Z_median"], pZ, ciZ)
            rb = r["R_beta_median"]
            r["3c"] = ("promotes orthogonality" if (pR < 0.05 and rb <= 0.75) else
                       "promotes alignment" if (pR < 0.05 and rb >= 1.33) else "no detectable contribution")
            out_rows.append(r)
    G = pd.DataFrame(out_rows)
    P = pd.concat(per_rows)
    P.to_csv(OUT / "stage3_per_mouse.csv", index=False)
    pair.assign(mouse=pair.session.map(LABEL)).to_csv(OUT / "stage3_per_pair.csv", index=False)
    G.to_csv(OUT / "stage3_group.csv", index=False)
    # pooled slope of s_obs on s_model over all mouse x pair points, mouse-level bootstrap
    rng = np.random.default_rng(0)
    mice = pair.session.unique()
    def slope(q):
        return np.polyfit(q.s_model, q.s_obs, 1)[0]
    bs = [slope(pd.concat([pair[pair.session == m] for m in rng.choice(mice, len(mice))])) for _ in range(2000)]
    with pd.option_context("display.width", 250, "display.max_columns", 60):
        say("\nPer mouse (all 6 pairs)")
        x = P[P.pairs == "all 6 pairs"].sort_values("mouse")
        say(x[["mouse", "A_obs", "A_model", "A_unif", "A_shuf", "r_obs_model", "r_obs_unif", "rel_s_obs", "Z", "Z_flip_check",
               "R_beta", "net_to_gross", "share_pos", "het_share", "rho_beta_pref", "beta_cv"]].round(3).to_string(index=False))
        say("\n3a - does the gain mode reproduce the measured alignment?  (r > 0: one-sided Wilcoxon on Fisher z,"
            " >= 6/8 [5/6]; magnitude: median |ln(A_model/A_obs)| <= ln 2; power: split-half r of s_obs >= 0.3)")
        say(G[["pairs", "cohort", "r_median", "n_r_pos", "p_r", "r_unif_median_desc", "A_obs_median", "A_model_median", "A_unif_median",
               "abs_log_ratio_median", "rel_s_obs_median", "3a_correlation", "3a_magnitude", "3a_powered",
               "3a_met"]].round(4).to_string(index=False))
        say(f"pooled slope of s_obs on s_model (48 mouse x pair points): {slope(pair):.3f} "
            f"[{np.percentile(bs, 2.5):.3f}, {np.percentile(bs, 97.5):.3f}] (mouse bootstrap)")
        say("\n3b - sign-randomisation null: Z = mean T / mean G (random signs: 1)")
        say(G[["pairs", "cohort", "Z_median", "Z_ci_lo", "Z_ci_hi", "p_Z_vs_1", "n_Z_above_1", "Z_flip_check_median",
               "net_to_gross_median", "share_pos_median", "3b"]].round(4).to_string(index=False))
        say("\n3c - beta-shuffle null: R_beta = A_model / A_shuf (two-sided Wilcoxon of A_model - A_shuf)")
        say(G[["pairs", "cohort", "A_model_median", "A_shuf_median", "R_beta_median", "p_model_vs_shuf",
               "n_model_lt_shuf", "A_unif_median", "p_model_vs_unif", "n_model_lt_unif", "het_share_median",
               "rho_beta_pref_median", "p_rho_beta_pref", "beta_cv_median", "3c"]].round(4).to_string(index=False))
    (OUT / "stage3_stats.txt").write_text("\n".join(LINES) + "\n")


# ----------------------------------------------------------------------------- stage 3a corrected
def zmean(rs):
    rs = np.clip(np.asarray(rs, float), -0.999, 0.999)
    return float(np.tanh(np.nanmean(np.arctanh(rs))))


def stage3a_corrected():
    """[CORRECTION 3] 3a correlation from disjoint trial halves; leaky (within-half) design shown for contrast."""
    say("=" * 100)
    say("STAGE 3a CORRECTED - signed alignment of e1 vs the gain mode from DISJOINT trial halves (CTX, all 6 pairs)")
    say("=" * 100)
    out = []
    for perm in [False, True]:
        fs = sorted(OUT.glob(f"*_stage3a_disjoint{'_perm' if perm else ''}.csv"))
        fs = [f for f in fs if perm or "_perm" not in f.name]
        d = pd.concat([pd.read_csv(f, dtype={"session": str}) for f in fs])
        pp = d.groupby(["session", "part", "A", "B"]).mean(numeric_only=True).reset_index()
        for sid, x in pp.groupby("session"):
            r = dict(session=sid, mouse=LABEL[sid], permuted=perm)
            sfx = "_raw" if perm else ""
            cor = lambda a, b: zmean([np.corrcoef(q[a], q[b])[0, 1] for _, q in x.groupby("part")])
            r["r_disjoint"] = zmean([cor(f"obs{sfx}_I", f"mod{sfx}_II"), cor(f"obs{sfx}_II", f"mod{sfx}_I")])
            r["r_leaky_within_half"] = zmean([cor(f"obs{sfx}_I", f"mod{sfx}_I"), cor(f"obs{sfx}_II", f"mod{sfx}_II")])
            r["rel_obs"] = cor(f"obs{sfx}_I", f"obs{sfx}_II")
            r["rel_mod"] = cor(f"mod{sfx}_I", f"mod{sfx}_II")
            if not perm:
                r["r_unif_disjoint"] = zmean([cor("obs_I", "uni_II"), cor("obs_II", "uni_I")])
                r["r_disattenuated"] = r["r_disjoint"] / np.sqrt(max(r["rel_obs"], 1e-9) * max(r["rel_mod"], 1e-9))
            out.append(r)
    R = pd.DataFrame(out)
    R.to_csv(OUT / "stage3a_corrected_per_mouse.csv", index=False)
    with pd.option_context("display.width", 250):
        say(R.drop(columns="session").round(3).to_string(index=False))
    G = []
    for perm in [False, True]:
        for coh, ss in COHORTS.items():
            x = R[(R.permuted == perm) & R.session.isin(ss)]
            z = np.arctanh(np.clip(x.r_disjoint, -0.999, 0.999))
            nreq = 6 if coh == "all 8" else 5
            g = dict(permuted=perm, cohort=coh, r_disjoint_median=x.r_disjoint.median(),
                     n_pos=int((x.r_disjoint > 0).sum()), p_one_sided=wil(z, "greater"),
                     r_leaky_median=x.r_leaky_within_half.median(), rel_obs_median=x.rel_obs.median(),
                     rel_mod_median=x.rel_mod.median())
            if not perm:
                g["r_unif_disjoint_median"] = x.r_unif_disjoint.median()
                g["r_disattenuated_median"] = x.r_disattenuated.median()
                g["3a_correlation"] = bool(g["p_one_sided"] < 0.05 and g["n_pos"] >= nreq)
                g["3a_powered"] = bool(g["rel_obs_median"] >= 0.3)
            G.append(g)
    G = pd.DataFrame(G)
    G.to_csv(OUT / "stage3a_corrected_group.csv", index=False)
    with pd.option_context("display.width", 250):
        say("\nGroup (real labels: pre-registered 3a correlation criterion on the corrected r; permuted labels: true"
            " Delta = 0, unnormalised projections, both designs)")
        say(G.round(4).to_string(index=False))
    (OUT / "stage3a_corrected_stats.txt").write_text("\n".join(LINES) + "\n")


if __name__ == "__main__":
    {"stage1": stage1, "stage2": stage2, "stage3": stage3, "stage3a_corrected": stage3a_corrected}[sys.argv[1]]()
