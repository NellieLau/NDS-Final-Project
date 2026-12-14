# D2 · calibration of the saturation metric

32 sessions, 163 area x session templates, 20 reps per scenario.

## 1 · Bias from finite trials (median q_est − q_truth, full N, ×1e-3)

| scenario | N 30-45 | N 46-60 | N 61-90 | N 91-198 |
|---|---|---|---|---|
| null_gauss | +0.04 | +0.01 | +0.00 | +0.01 |
| null_poiss | -0.04 | -0.00 | +0.01 | -0.01 |
| null_half | +0.02 | -0.01 | +0.08 | +0.05 |
| sat1000 | +0.09 | +0.04 | +0.01 | -0.02 |
| sat500 | +0.00 | +0.02 | -0.00 | +0.02 |
| sat250 | +0.08 | -0.02 | +0.01 | +0.00 |
| sat500_half | +0.17 | +0.05 | +0.10 | +0.02 |
| real_cov | +0.06 | +0.07 | -0.02 | -0.02 |

## 2 · Spread of q under no saturation (null_gauss, full N, ×1e-3)

| N bin | SD of q_truth (ordering noise only) | SD of q_est (ordering + trials) | median q_est |
|---|---|---|---|
| 30-45 | 1.08 | 1.48 | -0.01 |
| 46-60 | 0.78 | 1.04 | -0.07 |
| 61-90 | 0.59 | 0.78 | -0.01 |
| 91-198 | 0.44 | 0.54 | -0.02 |

Spearman ρ(q_est, N) under null_gauss: mean over reps -0.00 (real data: +0.32).

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, N = 30)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 15% | 10% | 5% | 10% | 10% | 0% | 0% | 5% |
| null_poiss | 5% | 0% | 0% | 5% | 0% | 10% | 5% | 10% |
| null_half | 5% | 10% | 0% | 5% | 15% | 0% | 5% | 0% |
| sat1000 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat250 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500_half | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| real_cov | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| (sessions) | 14 | 30 | 19 | 25 | 22 | 16 | 12 | 25 |

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, N = 45)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 5% | 15% | 0% | 10% | 0% | 0% | 0% | 5% |
| null_poiss | 5% | 0% | 5% | 0% | 10% | 5% | 15% | 5% |
| null_half | 10% | 15% | 20% | 5% | 10% | 0% | 5% | 0% |
| sat1000 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat250 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500_half | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| real_cov | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| (sessions) | 11 | 25 | 9 | 19 | 17 | 13 | 10 | 20 |

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, N = 60)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 0% | 15% | 5% | 5% | 0% | 0% | 0% | 10% |
| null_poiss | 10% | 0% | 0% | 0% | 15% | 15% | 5% | 5% |
| null_half | 10% | 10% | 10% | 0% | 5% | 0% | 5% | 5% |
| sat1000 | 100% | 100% | 75% | 100% | 100% | 100% | 100% | 100% |
| sat500 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat250 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500_half | 100% | 100% | 95% | 100% | 100% | 100% | 100% | 100% |
| real_cov | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| (sessions) | 7 | 19 | 3 | 11 | 9 | 11 | 5 | 14 |

## 3 · Fraction of reps with p < 0.05 (per-area t-test across sessions, full N)

| scenario | LGd | VISp | VISl | VISrl | VISal | LP | VISpm | VISam |
|---|---|---|---|---|---|---|---|---|
| null_gauss | 5% | 10% | 20% | 5% | 0% | 0% | 0% | 0% |
| null_poiss | 5% | 0% | 0% | 5% | 5% | 5% | 10% | 0% |
| null_half | 5% | 5% | 5% | 10% | 15% | 0% | 0% | 0% |
| sat1000 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat250 | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| sat500_half | 100% | 100% | 100% | 100% | 100% | 100% | 100% | 100% |
| real_cov | 0% | 0% | 0% | 0% | 0% | 0% | 0% | 0% |
| (sessions) | 14 | 30 | 19 | 25 | 22 | 16 | 12 | 25 |

## 4 · What the generators produced (median over templates, full N)

| scenario | median q_truth (×1e-3) | median n½ = 1/q_truth | median q_est (×1e-3) |
|---|---|---|---|
| null_gauss | -0.00 | ∞ | -0.02 |
| null_poiss | +0.01 | 78,556 | -0.00 |
| null_half | +0.00 | 297,165 | +0.01 |
| sat1000 | +2.06 | 486 | +2.09 |
| sat500 | +3.91 | 256 | +3.97 |
| sat250 | +7.25 | 138 | +7.23 |
| sat500_half | +3.91 | 256 | +3.99 |
| real_cov | -2.55 | ∞ | -2.44 |

real_cov caveat: its truth is the plug-in curve of the noisy template (f', Σ estimated from 15 trials/condition), which is inflated at large n, so its q_truth sits ~1–2.5e-3 below the real-data estimate. Use it only for est vs truth (bias), not for power.

