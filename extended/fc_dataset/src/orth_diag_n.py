"""[EXP diagnostic, not pre-registered as a test] Stage-1 geometry as a function of population size n.

Question: is the VISp failure of the absolute near-orthogonality premise (median angle 73 deg at n = 40) a property
of VISp or of the smaller n? Same estimator, splits and pairs as Stage 1 (0-2 s, 45 deg pairs, ratio of means).
CTX at n = 20, 40, 100, 150 and VISp at n = 20, 40. Output: results/orthogonality/diag_n.csv
Usage: python src/orth_diag_n.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from orthogonality import OUT, align, eig_desc, halves, load, orient, pairs, pooled_cov
from orthogonality_stats import LABEL, PILOT, VALID

rows = []
for sid in PILOT + VALID:
    X, lab, pops, _ = load(sid, "w0_2")
    P = [(a, b) for a, b in pairs(lab)[0] if b - a == 45]
    for pop, ns in [("CTX", [20, 40, 100, 150]), ("VISp", [20, 40])]:
        for n in ns:
            rng = np.random.default_rng([9, int(sid), n])
            for s in range(10):
                Xc = X[:, rng.choice(pops[pop], n, replace=False)]
                for a, b in P:
                    iA, iB = np.flatnonzero(lab == a), np.flatnonzero(lab == b)
                    num = den = 0.0
                    for sp in range(10):
                        H = halves(iA, iB, rng)
                        for k in (0, 1):
                            h, o = H[k], H[1 - k]
                            e1 = orient(eig_desc(pooled_cov(Xc[h[0]], Xc[h[1]]))[1][:, :1])
                            c2, _, d2 = align(e1, Xc[o[0]], Xc[o[1]])
                            num += c2[0] * d2
                            den += d2
                    rows.append(dict(session=sid, mouse=LABEL[sid], pop=pop, n=n, subset=s, A=a, B=b,
                                     A1=n * num / den))
d = pd.DataFrame(rows)
pm = d.groupby(["mouse", "pop", "n"]).A1.mean().reset_index()
pm["c2"] = pm.A1 / pm.n
pm["theta_deg"] = np.degrees(np.arccos(np.sqrt(np.clip(pm.c2, 0, 1))))
pm.to_csv(OUT / "diag_n.csv", index=False)
g = pm.groupby(["pop", "n"]).agg(A1_median=("A1", "median"), c2_median=("c2", "median"),
                                 theta_median=("theta_deg", "median"), n_premise_holds=("c2", lambda x: int((x <= 0.0625).sum())))
txt = "[EXP] Stage-1 geometry vs population size (0-2 s, 45 deg pairs; per-mouse means, medians over 8 mice)\n" + g.round(3).to_string()
(OUT / "diag_n.txt").write_text(txt + "\n")
print(txt)
