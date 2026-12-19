"""[CHECK] Leakage check and exact decomposition for Stage 3 (descriptive; uses the stage-3 outputs only).

1. Shared-noise leakage between s_obs = e1(h).Delta(o) and s_model = unit(beta*m(o)).Delta(h):
   within each subset x pair, the across-split deviations of s_obs and s_model are pure estimation noise; their
   correlation measures any shared noise (expected ~0). Compared with the across-pair correlation (signal).
2. Exact decomposition of the alignment of the gain mode w (unit):
      A_model = n (w.D)^2/|D|^2 = [n sum_i w_i^2 D_i^2 / |D|^2] x [(w.D)^2 / sum_i w_i^2 D_i^2] = A_flip x Z
   A_flip is the alignment expected if the per-unit contributions had random signs (it exceeds 1 when units with
   large weights also have large |D_i|); Z is the sign structure (1 = random signs). Ratios of means as in Stage 3.
Usage: python src/orth_checks.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from orthogonality_stats import COHORTS, LABEL, OUT, boot_ci, read, wil

d = read(3)
lines = []
dev = d.assign(ds_obs=d.s_obs - d.groupby(["session", "subset", "A", "B"]).s_obs.transform("mean"),
               ds_mod=d.s_model - d.groupby(["session", "subset", "A", "B"]).s_model.transform("mean"))
leak = dev.groupby("session").apply(lambda x: np.corrcoef(x.ds_obs, x.ds_mod)[0, 1]).rename("r_noise")
lines.append("1. Shared-noise check: correlation of across-split deviations of s_obs and s_model (per mouse)")
lines.append(leak.rename(index=LABEL).round(3).to_string())
lines.append(f"   median {leak.median():.3f}; max |r| {leak.abs().max():.3f}")

g = d.groupby(["session", "subset", "A", "B"]).agg(G=("G", "sum"), T=("T", "sum"), D2=("D2_h", "sum"), n=("n", "first"))
g["A_flip"] = g.n * g.G / g.D2
g["A_model_chk"] = g.n * g["T"] / g.D2
pm = g.groupby("session")[["A_flip", "A_model_chk"]].mean()
pm["Z"] = d.groupby("session").apply(lambda x: x["T"].sum() / x.G.sum())
pm.index = pm.index.map(LABEL)
lines.append("\n2. Decomposition A_model = A_flip x Z (CTX, all 6 pairs; per mouse)")
lines.append(pm.round(3).to_string())
for coh, ss in COHORTS.items():
    x = pm.loc[[LABEL[s] for s in ss]]
    ci = boot_ci(x.A_flip)
    lines.append(f"   {coh}: A_flip median {x.A_flip.median():.2f} [{ci[0]:.2f}, {ci[1]:.2f}], > 1 in "
                 f"{(x.A_flip > 1).sum()}/{len(x)} (p = {wil(x.A_flip - 1, 'greater'):.4f}); "
                 f"Z median {x.Z.median():.2f}; A_model median {x.A_model_chk.median():.2f}")
txt = "\n".join(lines)
(OUT / "checks_stage3.txt").write_text(txt + "\n")
pm.to_csv(OUT / "checks_decomposition_per_mouse.csv")
print(txt)
