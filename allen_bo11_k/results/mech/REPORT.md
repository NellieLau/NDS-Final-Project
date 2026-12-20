# Mechanism figure: why "regress ĝ" and "divide by ĝ" move saturation in opposite directions (30 V1 mice, Plan C pipeline)

Code: `src/mech/fan.py` (per mouse), `src/mech/fan_summary.py` (summary + `fig_fan.png`). q / intercept / slope come from Plan C (`results/exp_factors/fac_*_main.json`); the q after stimulus-dependent subtraction comes from Nellie (`results/prof/sub_real_per_mouse.csv`, `q_sub10`).

**Method**: for each adjacent direction pair (A, B) × each TF, the means of the other half of the trials define
- the mean axis m̂ = direction of (μ_A + μ_B)/2 (the large-noise direction, ≈ e₁ ≈ β)
- the signal axis ŝ = direction of Δμ = μ_B − μ_A after removing its m̂ component

Under a multiplicative gain, when ĝ is high A moves outward along ŝ towards −1 and B towards +1 (a "fan"; fan = 1 means fully multiplicative). Regression subtracts the same vector βĝ from A and B, so by construction the fan is unchanged; only division and stimulus-dependent subtraction can remove it.

| measure (median, 30 mice) | raw | regress ĝ | divide by ĝ | stimulus-dependent subtraction |
|---|---|---|---|---|
| stretch with ĝ along the mean axis (1 = stretched like the mean) | 0.86 | 0.10 (29/30 down) | −0.21 (30/30) | 0.01 (30/30) |
| fan on the signal axis | 0.90 | 0.91 (unchanged, 11/30 down, p = 0.07) | −0.04 (30/30) | −0.10 (30/30) |
| intercept 1/I∞ (×10⁻³) | 0.98 | 1.17 (30/30 up) | 0.38 (26/30 down) | — |
| slope 1/c | 0.363 | 0.349 (30/30 down) | 0.318 (29/30 down) | — |
| q (×10⁻³) | 2.52 | 3.62 (30/30 up) | 1.41 (27/30 down) | 1.18 (26/30 down) |

**Interpretation**: regression removes only the "large but not along the signal" stretch on the mean axis, which a decoder can already avoid at large N, so it raises information only at small N (slope down) while the intercept goes up → q up. Division removes the fan on the signal axis, so information at large N rises (intercept down) → q down. The fan accounts for only about 14% (median) of the trial variance on the signal axis: the variance is small but lies exactly along the signal direction. This is why "the largest noise is not along the signal" (SQ1 panel c) and "removing the gain weakens saturation" do not contradict each other.

**Exploratory (same trials, noisy q)**: Spearman ρ between the raw fan and Δq after division = −0.34 (p = 0.07), and with Δq after stimulus-dependent subtraction ρ = −0.38 (p = 0.04); between the fan's share of the variance and the division Δq ρ = −0.36 (p = 0.049). To be redone with separate trials, as the professor suggested.

**Note**: the size of the fan ∝ |Δμ|, i.e. it grows with the stimulus step (45°); the conclusions apply to 45° discrimination.

## Full comparison of the three gain-removal methods (`src/mech/three_methods.py` → `fig_three_methods.png`, `three_methods_summary.json`)

All inputs are Nellie's per-mouse results (Plan C pipeline; simulation = K's E1 generative model, 30 template mice × 20 repeats, Gaussian private noise); stimulus-dependent subtraction is the 10-fold cross-fitted version.

**Simulation (the professor's design, known no-gain ground truth)**

| | truth | uncorrected | regress ĝ | divide by ĝ | stimulus-dependent subtraction |
|---|---|---|---|---|---|
| q (true g / noisy ĝ) | 1.30 | 4.29 | 6.13 / 6.02 | 0.87 / 1.26 | **1.31 / 1.68** |
| I(n)/I_truth, n = 35 (true g / noisy ĝ) | 1 | 0.69 | 0.71 / 0.70 | 0.86 / 0.84 | **1.00 / 0.97** |
| applied to data without gain, q − truth | — | — | −0.02 | **+4.30** | −0.00 |

**Real V1, 30 mice**

| | raw | regress ĝ | divide by ĝ | stimulus-dependent subtraction |
|---|---|---|---|---|
| median q (×10⁻³) | 2.52 | 3.62 (0/30 down) | 1.41 (27/30 down, p = 1×10⁻⁴) | **1.18 (26/30 down, p = 3×10⁻⁷)** |
| q still > 0 after correction | 23/30 | 26/30 | 20/30 | 20/30 |
| information with all neurons / raw | 1 | 1.00 | 1.32 (29/30 up) | **1.43 (30/30 up)** |
| fan on the signal axis | 0.90 | 0.91 | −0.04 | −0.10 |
