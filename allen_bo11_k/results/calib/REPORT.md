# Calibration batch 1: E1 (gain-removal methods) + E1b (B's estimator)

**Date:** 2026-12-14
**Run:** array job 26588045, 30/30 completed, about 2 minutes per mouse, no errors
**Code:** `src/calib/{ghat_reliability.py, e1_sim.py, e1_array.sbatch, e1_summary.py}`
**Result files:** `ghat_reliability.json`, `e1/e1_<sid>.json`, `e1_per_session.csv`, `e1_summary.json`, `fig_e1.png`

## How the synthetic data are built

- Each V1 mouse's real condition means, N and trial structure serve as the template.
- Two sets of coefficients are fitted to the real data:
  - multiplicative gain coupling k_i: residual ~ k_i · μ · (g − ḡ)
  - additive coupling b_i: i.e. A's β
- Private noise variance D = residual variance − gain part, with a floor of 20%.
- Residual saturation = D2's construction FF/(c · 1600), i.e. the q of scenario ①.
- True gain = ḡ + √R_full · (ĝ − ḡ); measured ĝ = true gain + noise.
- 20 repeats per mouse; within one repeat, all scenarios use the same noise draw.

## Reliability of ĝ (input)

- The non-visual units are split into two halves and one ĝ is computed from each; their (split-half) correlation has median 0.92.
- Converted to corr(ĝ, true gain): median **0.98**, interquartile range 0.96–0.99.
- This only shows that the non-visual units agree with each other; it does not mean that ĝ necessarily equals the gain V1 actually receives.

## E1 results (median of 30 mice, ×10⁻³)

| scenario | raw q | Δq, divide by ĝ | Δq, regress ĝ | ideal division | verdict |
|---|---|---|---|---|---|
| ① no gain | 1.25 | **+4.27** (30/30 up) | −0.02 | 0 | division **artificially raises** q and cannot create a spurious drop; regression barely moves |
| ② multiplicative gain only | 3.40 | −3.52 → q = −0.07 (not different from 0) | +1.11 | −3.40 | division removes it completely; regression raises q ✓ |
| ③ multiplicative gain + residual saturation | 4.36 | −3.22 → q = 1.30 | +1.15 | −2.95 | q after division does not differ from the true value 1.25 (difference −0.18, p = 0.3); 104% removed ✓ |
| ④ additive state noise only | −0.13 | **+6.51** | +1.27 (back near the true value 1.25) | 0 | additive noise "helps"; regression removes it correctly, division wrongly raises q |

**Scenario ⑤ (measurement error in ĝ):** the fraction of the gain saturation removed by division depends on corr(ĝ, true gain).

| corr(ĝ, true gain) | 0.5 | 0.7 | 0.85 | 0.95 | 1.0 |
|---|---|---|---|---|---|
| fraction removed | −7% | 23% | 57% | 97% | 118% |

## E1b results (B's estimator)

| set n½ | ∞ (ε = 0) | 4000 | 1600 | 800 | 400 |
|---|---|---|---|---|---|
| estimated slope / true slope (×10⁻³) | 0.02 / 0 | 0.67 / 0.59 | 1.49 / 1.44 | 2.79 / 2.70 | 4.85 / 5.03 |
| relative bias | — | +17% | +5% | +3% | +1% |
| Wilcoxon detection rate, 30 mice | 0/20 (0 false positives) | 95% | 100% | 100% | 100% |

B's estimator passes: essentially unbiased, no false positives.

## Conclusions

1. **The drop in q after dividing the real data by ĝ is not caused by the division itself.**
   - Without gain (①), division can only raise q.
   - The real data go down, so V1 really does contain a multiplicative gain that ĝ captures.
2. **The multiplicative vs additive explanation holds.**
   - Multiplicative gain: division removes saturation while regression makes it worse (②, ③), matching the directions in the real data: division −, regression +.
   - Additive noise (④): the directions are reversed.
3. **When ĝ is accurate enough (correlation ≥ 0.95), q after division is an unbiased estimate of the residual saturation** (③). So the remaining 0.86 in the real data can be read as "residual saturation".
4. **If the correlation between ĝ and the gain V1 actually receives is below 0.95, division removes too little** (⑤); if V1 also contains additive state noise, division pushes q up (①, ④). Both biases make the −53% in the real data **conservative**, so "about half" should be written as "**at least about half**".

## Limitations

- **The simulated saturation is stronger than the real one.**
  - In the simulation the raw q = 4.36, and division lowered q by 3.22.
  - In the real data the raw q is only 1.83, and division lowered it by only about 1.0.
  - So the real data are not purely multiplicative gain: they probably contain an additive part, or the gain coupling is weaker than fitted.
  - The conclusions above are therefore reliable in **direction**; the **share** "half" still needs a mixed model fitted to three numbers from the real data: raw 1.83, after division 0.86, regression +1.2.
- The noise is Gaussian, and apart from the gain it has only diagonal and along-signal terms; there is no other shared noise.
- This batch covers V1 only.
