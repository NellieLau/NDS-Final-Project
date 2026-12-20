# Agent C · Multi-factor decomposition: which factor explains V1 information saturation

The saturation metric is the same as in `src/saturation/saturation.py`: Σ pooled over the 40 conditions, Kanitscheider bias correction, 400 neuron-addition orders, q = intercept/slope (1/I vs 1/N, n ≥ 10). All versions of the same mouse share the same set of addition orders, so Δq is a paired comparison. Δq < 0 means saturation becomes weaker after the factor is removed.

Units: Δq is in ×1e-3; tables give medians across mice; p values are from two-sided Wilcoxon signed-rank tests across mice, Holm-corrected across the factors within each table.

## 1. Pupil and eye-tracking coverage

BO1.1 has 32 sessions in total: 26 with eye tracking, 26 with pupil, 26 with gaze. Of the 30 sessions with V1 ≥ 30, 25 have pupil. Counts recomputed over the full window match the dg npz: 32/32.

| session | V1 | eye tracking | pupil | gaze | pupil missing fraction |
|---|---|---|---|---|---|
| 715093703 | ✓ | — | — | — |  |
| 719161530 | ✓ | — | — | — |  |
| 721123822 | ✓ | — | — | — |  |
| 732592105 | ✓ | — | — | — |  |
| 737581020 | ✓ | — | — | — |  |
| 739448407 |  | — | — | — |  |
| 742951821 | ✓ | ✓ | ✓ | ✓ | 0% |
| 743475441 | ✓ | ✓ | ✓ | ✓ | 1% |
| 744228101 | ✓ | ✓ | ✓ | ✓ | 2% |
| 746083955 |  | ✓ | ✓ | ✓ | 3% |
| 750332458 | ✓ | ✓ | ✓ | ✓ | 13% |
| 750749662 | ✓ | ✓ | ✓ | ✓ | 1% |
| 751348571 | ✓ | ✓ | ✓ | ✓ | 0% |
| 754312389 | ✓ | ✓ | ✓ | ✓ | 18% |
| 754829445 | ✓ | ✓ | ✓ | ✓ | 9% |
| 755434585 | ✓ | ✓ | ✓ | ✓ | 5% |
| 756029989 | ✓ | ✓ | ✓ | ✓ | 0% |
| 757216464 | ✓ | ✓ | ✓ | ✓ | 0% |
| 757970808 | ✓ | ✓ | ✓ | ✓ | 0% |
| 758798717 | ✓ | ✓ | ✓ | ✓ | 0% |
| 759883607 | ✓ | ✓ | ✓ | ✓ | 20% |
| 760345702 | ✓ | ✓ | ✓ | ✓ | 9% |
| 760693773 | ✓ | ✓ | ✓ | ✓ | 2% |
| 761418226 | ✓ | ✓ | ✓ | ✓ | 0% |
| 762120172 | ✓ | ✓ | ✓ | ✓ | 0% |
| 762602078 | ✓ | ✓ | ✓ | ✓ | 3% |
| 763673393 | ✓ | ✓ | ✓ | ✓ | 3% |
| 773418906 | ✓ | ✓ | ✓ | ✓ | 0% |
| 791319847 | ✓ | ✓ | ✓ | ✓ | 2% |
| 797828357 | ✓ | ✓ | ✓ | ✓ | 6% |
| 798911424 | ✓ | ✓ | ✓ | ✓ | 0% |
| 799864342 | ✓ | ✓ | ✓ | ✓ | 1% |

## 2. Level of the saturation metric itself

V1, 30 mice (median, ×1e-3): original q +2.52; q after removing all three of gain, speed and drift +2.17; q of the shuffled original data -0.12; q after removing all three and then shuffling -0.12. Gain reference: non-visual areas in 27 mice, fallback to visual areas outside V1 in 3 mice.

Note: changing only the random seed of the addition orders moves q of the same data by about ±1e-3 (in a trial run, q of 715093703 ranged over 0.0018–0.0039). So only the paired Δq is interpreted here, not the absolute q.

## 3. Main ranking: all V1 mice (gain, speed, drift)

| factor | n mice | total Δq | p (total ≠ 0, Holm) | null Δq | p (total vs null, Holm) | unique Δq | p (unique ≠ 0, Holm) | Δσ²∥ total | Δσ²∥ null | p (σ²∥ vs null) |
|---|---|---|---|---|---|---|---|---|---|---|
| gain ÷ ĝ | 30 | -1.88 | <0.001 | +2.88 | <0.001 | -2.23 | <0.001 | -29% | +55% | <0.001 |
| speed | 30 | +0.81 | <0.001 | -0.03 | <0.001 | +0.16 | 0.100 | -11% | -0% | <0.001 |
| slow drift | 30 | +1.06 | <0.001 | +0.85 | <0.001 | +0.66 | <0.001 | -14% | -11% | <0.001 |
| gain (regress) | 30 | +1.20 | <0.001 | +0.01 | <0.001 | — | — | -17% | -0% | <0.001 |

- **total**: only this factor removed. **unique**: the additional change from removing it after the other factors have been removed. **null**: mean over 5 circular shifts of the factor along the trial time axis.
- **The slow-drift null is also conservative**: after a circular shift of t0, the spline is still a smooth function of time and can still remove part of the real drift, so the drift null is close to its total. Read the drift effect as "total − null"; it is small.
- **The gain ÷ ĝ null is biased**: dividing by a misaligned ĝ injects multiplicative noise, which by itself raises q. So gain is tested by "Δq vs 0", with the regression version **gain (regress)** as the control (the regression null injects no noise).

![Δq](fig_factor_dq.png)

## 4. Subsets (not in the main ranking)

### LGd input (13 mice, both V1 and LGd with ≥ 30 valid units)

| factor | n mice | total Δq | p (total ≠ 0, Holm) | null Δq | p (total vs null, Holm) | unique Δq | p (unique ≠ 0, Holm) | Δσ²∥ total | Δσ²∥ null | p (σ²∥ vs null) |
|---|---|---|---|---|---|---|---|---|---|---|
| gain ÷ ĝ | 13 | -1.97 | 0.127 | +2.65 | 0.001 | -2.42 | 0.204 | -29% | +43% | <0.001 |
| speed | 13 | +0.84 | <0.001 | -0.01 | 0.001 | -0.09 | 0.679 | -7% | +0% | <0.001 |
| slow drift | 13 | +1.23 | <0.001 | +0.96 | 0.001 | +0.03 | 0.679 | -14% | -10% | 0.001 |
| LGd input | 13 | +2.29 | <0.001 | +0.13 | <0.001 | +0.13 | 0.032 | -31% | -0% | <0.001 |

### Pupil (25 mice)

| factor | n mice | total Δq | p (total ≠ 0, Holm) | null Δq | p (total vs null, Holm) | unique Δq | p (unique ≠ 0, Holm) | Δσ²∥ total | Δσ²∥ null | p (σ²∥ vs null) |
|---|---|---|---|---|---|---|---|---|---|---|
| gain ÷ ĝ | 25 | -1.60 | 0.001 | +2.80 | <0.001 | -2.02 | 0.002 | -28% | +55% | <0.001 |
| speed | 25 | +0.63 | <0.001 | -0.02 | <0.001 | -0.17 | 0.052 | -7% | -0% | <0.001 |
| slow drift | 25 | +1.05 | <0.001 | +0.85 | <0.001 | +0.51 | <0.001 | -14% | -10% | <0.001 |
| pupil | 25 | +0.64 | <0.001 | +0.03 | <0.001 | -0.19 | <0.001 | -9% | -0% | <0.001 |

## 5. Time windows (the early window is exploratory)

30 mice. Median q (×1e-3): early 0.05–0.25 s +4.11 (shuffle -0.12); late 0.25–2.0 s +1.89 (shuffle -0.10). Early vs late paired Wilcoxon p = 0.001; mice with q > 0: early 28/30, late 21/30.
The early window is only 200 ms, so counts are low; D2 calibrated the 2 s window with 15 repeats and did not calibrate counts this low, so the early-window result is exploratory only.

![windows](fig_window_q.png)

## 6. Correlations between factors (collinearity)

| factor pair | median ρ | IQR | n mice |
|---|---|---|---|
| gain–speed | +0.60 | [+0.38, +0.74] | 30 |
| gain–t0 | +0.17 | [-0.05, +0.42] | 30 |
| speed–t0 | +0.02 | [-0.22, +0.11] | 30 |
| gain–pupil | +0.59 | [+0.49, +0.73] | 25 |
| speed–pupil | +0.52 | [+0.41, +0.68] | 25 |
| pupil–t0 | +0.30 | [+0.05, +0.44] | 25 |

![corr](fig_factor_corr.png)

## 7. Ranking and conclusions

Sorted by unique Δq (main set; more negative = larger unique contribution):

1. gain ÷ ĝ: unique -2.23 (Holm p <0.001), total -1.88, null +2.88
2. speed: unique +0.16 (Holm p 0.100), total +0.81, null -0.03
3. slow drift: unique +0.66 (Holm p <0.001), total +1.06, null +0.85

### Interpretation (speculative, to be discussed)

- **Only “dividing by ĝ” weakens saturation** (total -1.88, unique -2.23). Every other removal (speed, drift, pupil, LGd, and removing ĝ by regression) **raises** q.
- The same ĝ, removed in two ways, moves q in opposite directions: division -1.88, regression +1.20. One explanation: the noise produced by a multiplicative gain in condition c is (g−1)μ_c, and its along-signal term ¼ΔΔᵀ varies with the condition. A regression with fixed coefficients can only remove the part along the mean-response direction (which is orthogonal to the signal and was originally “helping”) and leaves the part along Δ, so q rises instead; division removes both parts together, so q falls. This agrees with Nellie's H2 identity ½(μ_Aμ_Aᵀ+μ_Bμ_Bᵀ) = mmᵀ + ¼ΔΔᵀ.
- Removing the “additive” shared fluctuations (speed, pupil, LGd) raises q, which shows that in V1 they lie mainly along directions orthogonal to the signal and “help”; they are not the source of saturation.
- V1 is still saturated after the three main factors are removed (Section 2), so there are other sources; this is left to SQ3 (noise along the signal direction).

## 8. Limitations

- ĝ and speed are highly correlated (see Section 6), so their total effects overlap heavily; read mainly the unique effects.
- The division version of gain changes the signal scale; q is scale-invariant but σ²∥ is not, so interpret the gain Δσ²∥ with caution.
- Regression removal only removes linear (and squared-term) relations; cross-validation prevents overfitting but also makes the removal incomplete, so the results are conservative.
- The absolute value of q depends strongly on the addition order (about ±1e-3), so only the paired Δq is interpreted.
- LGd has only 13 mice; the early window has not been calibrated.
