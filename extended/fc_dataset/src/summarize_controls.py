"""Summaries of the two controls across mice.

1. Real-noise surrogate sweep (surrogate_control.py): phi, R, tax and measured CV vs injected CV(beta).
2. Direct ceiling test (ceiling_test.py): R = d'^2 sigma_g^2 / 4 with trial-jackknife CIs, real vs uniform surrogate.
   Group test: Wilcoxon signed-rank on log R > 0 across mice (one-sided).
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

sys.path.insert(0, str(Path(__file__).parent))
from summarize import per_mouse

ROOT = Path(__file__).resolve().parents[1]
pd.set_option("display.width", 220)

# ---- 1. surrogate sweep
D = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/surrogate/*_surrogate_scaling.csv")))])
G = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/surrogate/*_surrogate_gain.csv")))])
D["session"] = D.session.astype(str); G["session"] = G.session.astype(str)
T = per_mouse(D, G)
T = T[T.sep == 45].copy()
T["cv_inj"] = T.state.str[2:].astype(float)
T.to_csv(ROOT / "results/surrogate/summary_surrogate.csv", index=False)
S = T.groupby(["ref", "cv_inj"]).agg(mice=("phi", "size"), phi_med=("phi", "median"), phi_min=("phi", "min"),
                                     phi_max=("phi", "max"), R_med=("R", "median"), R_max=("R", "max"),
                                     tax_med=("tax", "median"), cv_hat_med=("beta_cv_true", "median"))
S.to_csv(ROOT / "results/surrogate/summary_surrogate_group.csv")
print("surrogate sweep (CTX, 45 deg)\n", S.round(3).to_string(), "\n")

# ---- 2. ceiling test
C = pd.concat([pd.read_csv(f).assign(cfg=Path(f).stem.split("ceiling_")[1])
               for f in sorted(glob.glob(str(ROOT / "results/ceiling/*_ceiling_*.csv")))])
C.to_csv(ROOT / "results/ceiling/all_ceiling.csv", index=False)
rows = []
for (cfg, grp, data), q in C.groupby(["cfg", "group", "data"]):
    rows.append(dict(cfg=cfg, group=grp, data=data, mice=len(q), n_med=q.n.median(), R_med=q.R.median(),
                     R_min=q.R.min(), R_max=q.R.max(), mice_R_above_1=int((q.R > 1).sum()),
                     mice_CI_above_1=int((q.R_lo > 1).sum()), mice_CI_below_1=int((q.R_hi < 1).sum()),
                     wilcoxon_p_logR_gt0=wilcoxon(np.log(q.R), alternative="greater").pvalue if len(q) >= 5 else np.nan))
CG = pd.DataFrame(rows)
CG.to_csv(ROOT / "results/ceiling/summary_ceiling.csv", index=False)
print("direct ceiling test R = d'^2 sigma^2/4 (complement reference, jackknife over trials)\n",
      CG.round(4).to_string(index=False))

# ---- 3. noise eigenmodes (noise_modes.py): is e_1 the gain mode?
NM = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(ROOT / "results/*_noise_modes.csv")))])
NM["session"] = NM.session.astype(str)
cols = ["lam1_frac", "lam1_over_lam2", "cos_e1_gain", "cos_e1_gain_null", "cos_e1_mean", "cos_e1_delta", "snr1_frac",
        "gain_var_frac", "r_g_speed"]
M = NM[NM.sep == 45].groupby(["group", "n", "session"])[cols].mean().reset_index()
M.to_csv(ROOT / "results/noise_modes_per_mouse.csv", index=False)
print("\nnoise eigenmodes, 45 deg pairs, 0-1.11 s (median across mice; Wilcoxon cos_gain > null and > mean-direction)")
for (g, n), q in M.groupby(["group", "n"]):
    print(f"  {g} n={n} ({len(q)} mice): lam1 share {q.lam1_frac.median():.2f}, |cos(e1,c)| {q.cos_e1_gain.median():.3f} "
          f"vs null {q.cos_e1_gain_null.median():.3f} (p={wilcoxon(q.cos_e1_gain - q.cos_e1_gain_null, alternative='greater').pvalue:.4f})"
          f" vs mean dir {q.cos_e1_mean.median():.3f} (p={wilcoxon(q.cos_e1_gain - q.cos_e1_mean, alternative='greater').pvalue:.4f}),"
          f" e1 share of d'^2 {q.snr1_frac.median():.4f}, gain share of noise var {q.gain_var_frac.median():.2f}")
