# D2 · calibration of the saturation metric

32 sessions, 163 area x session templates, 20 reps per scenario.

## 1 · Bias from finite trials (median q_est − q_truth, full N, ×1e-3)

| scenario | N 30-45 | N 46-60 | N 61-90 | N 91-198 |
|---|---|---|---|---|
| null_gauss | +0.03 | +0.02 | +0.01 | +0.03 |
| sat8000 | +0.04 | -0.01 | -0.02 | -0.00 |
| sat4000 | +0.06 | +0.03 | +0.05 | -0.00 |
| sat2000 | +0.01 | +0.04 | +0.01 | -0.00 |

## 2 · Spread of q under no saturation (null_gauss, full N, ×1e-3)

| N bin | SD of q_truth (ordering noise only) | SD of q_est (ordering + trials) | median q_est |
|---|---|---|---|
| 30-45 | 1.01 | 1.38 | +0.07 |
| 46-60 | 0.81 | 1.04 | +0.03 |
| 61-90 | 0.55 | 0.75 | -0.01 |
| 91-198 | 0.44 | 0.54 | +0.03 |

Spearman ρ(q_est, N) under null_gauss: mean over reps -0.02 (real data: +0.32).

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, N = 30)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 15% | 0% | 10% | 15% | 5% | 10% | 0% | 5% |
| sat8000 | 25% | 25% | 20% | 30% | 30% | 5% | 5% | 25% |
| sat4000 | 40% | 60% | 40% | 65% | 60% | 40% | 20% | 45% |
| sat2000 | 95% | 95% | 90% | 90% | 100% | 80% | 75% | 100% |
| (sessions) | 14 | 30 | 19 | 25 | 22 | 16 | 12 | 25 |

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, N = 45)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 5% | 10% | 0% | 5% | 5% | 15% | 0% | 5% |
| sat8000 | 30% | 45% | 20% | 25% | 25% | 20% | 10% | 20% |
| sat4000 | 80% | 95% | 25% | 80% | 80% | 55% | 35% | 80% |
| sat2000 | 100% | 100% | 80% | 95% | 100% | 95% | 85% | 100% |
| (sessions) | 11 | 25 | 9 | 19 | 17 | 13 | 10 | 20 |

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, N = 60)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 0% | 5% | 5% | 5% | 10% | 15% | 5% | 5% |
| sat8000 | 25% | 40% | 0% | 20% | 25% | 30% | 20% | 30% |
| sat4000 | 70% | 95% | 35% | 80% | 65% | 55% | 30% | 75% |
| sat2000 | 100% | 100% | 45% | 95% | 100% | 100% | 80% | 100% |
| (sessions) | 7 | 19 | 3 | 11 | 9 | 11 | 5 | 14 |

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, full N)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 5% | 0% | 10% | 5% | 5% | 10% | 5% | 0% |
| sat8000 | 35% | 50% | 25% | 40% | 50% | 40% | 15% | 40% |
| sat4000 | 90% | 100% | 70% | 100% | 95% | 75% | 55% | 90% |
| sat2000 | 100% | 100% | 100% | 100% | 100% | 95% | 100% | 100% |
| (sessions) | 14 | 30 | 19 | 25 | 22 | 16 | 12 | 25 |

## 4 · What the generators produced (median over templates, full N)

| scenario | median q_truth (×1e-3) | median n½ = 1/q_truth | median q_est (×1e-3) |
|---|---|---|---|
| null_gauss | +0.02 | 63,671 | +0.02 |
| sat8000 | +0.26 | 3,854 | +0.26 |
| sat4000 | +0.54 | 1,841 | +0.60 |
| sat2000 | +1.06 | 943 | +1.10 |

real_cov caveat: its truth is the plug-in curve of the noisy template (f', Σ estimated from 15 trials/condition), which is inflated at large n, so its q_truth sits ~1–2.5e-3 below the real-data estimate. Use it only for est vs truth (bias), not for power.

