# Ceiling or tax? Brain-wide gain and information saturation in mouse visual cortex

**Neural Data Science (NYU DS-GA 3000, Fall 2026), final project.** Two Allen Neuropixels datasets, one question: how much of the shared variability in mouse visual cortex limits linear information about grating direction, and how much of that comes from a brain-wide multiplicative gain?

| Part | Dataset | What it contains | Start here |
|---|---|---|---|
| Original analysis (H1–H3) | Functional Connectivity, 8 mice + 6 validation mice, 7 visual-cortical areas pooled | Gain mode identity (H1), uniform-gain ceiling theorem (H2), heterogeneous coupling (H3), surrogate positive controls | [`README_v0.md`](README_v0.md), [`reports/final_research_report.md`](reports/final_research_report.md) |
| BO1.1 scale-up (K) | Brain Observatory 1.1, 32 mice (30 with V1), 8 areas analysed separately | Saturation metric q = 1/n½ per area; plan A (V1: largest noise mode → remove the gain → what remains), plans B and C, calibration of the gain-removal methods | [`allen_bo11_k/README.md`](allen_bo11_k/README.md) |
| Gain correction (latest, 2026-12-14) | BO1.1, 30 V1 mice, Plan C pipeline | Professor's matched simulation, alignment analysis, additive vs multiplicative modulation, neuron-specific division, stimulus-dependent subtraction, fair 2×2 (method × cross-fitting folds), stimulus-label audit | [`allen_bo11_k/results/prof/REPORT.md`](allen_bo11_k/results/prof/REPORT.md) |

**Main results so far (BO1.1, V1, 30 mice).**

- The largest noise mode is the brain-wide gain: |cos(e₁, β)| = 0.94 (null 0.46), p = 6.5 × 10⁻⁸; consistent with H1 on the FC mice (0.97).
- Dividing responses by the gain estimate ĝ weakens saturation: median q 1.83 → 0.86 × 10⁻³ (23/30 mice, p = 0.002). Calibration on synthetic data shows that division cannot create this drop, so the gain accounts for at least about half of V1 saturation.
- The remaining saturation comes from low-variance, signal-aligned noise that accumulates with N in 7 of 8 areas, so it does not explain why only V1 saturates.

**Latest findings: gain correction (BO1.1, V1, 30 mice, Plan C pipeline; q in 10⁻³).** Full report: [`allen_bo11_k/results/prof/REPORT.md`](allen_bo11_k/results/prof/REPORT.md).

- **The gain is multiplicative and differs by neuron.** In cross-validated prediction, per-neuron multiplicative coupling beats additive coupling in 29/30 mice. A uniform coupling (k = 1, the assumption behind dividing by ĝ) is the worst model. Plan C's regression on ĝ (fixed coefficients) is therefore misspecified, and uniform division does not hold neuron by neuron.
- **The professor's simulation shows both existing corrections are biased.**
  - Regression raises q by about 4, because it cannot remove the stimulus-dependent, signal-aligned part of a multiplicative gain.
  - Division gets q roughly right but underestimates information I(n) by 13–16%.
  - Applied to data with no gain, division adds about 4 to q.
- **Stimulus-dependent subtraction recovers the gain-free information best.** The correction is r − k_i·μ_i(s)·(ĝ − ḡ_s), with k_i and μ_i(s) estimated on other folds.
  - In matched simulations its I(N) error is 3–4% under Gaussian or Poisson-like noise, against 9–13% for neuron-specific division.
  - A fair 2×2 shows that ≥92% of the improvement comes from the method, not from more training data.
  - It creates no artifacts on gain-free data. Real noise is close to Poisson-like (noise–gain exponent about 1.2), the regime where subtraction is exact. Only fully multiplicative noise would favour division.
- **Real V1: saturation falls after neuron-specific correction.**
  - Subtraction: q 2.52 → 1.18 (Δq −1.52 [−1.96, −1.06], 26/30 mice); information +34% at n = 10 and +43% at n = N.
  - Neuron-specific division: Δq −1.23 (25/30).
  - Saturation is not eliminated: q > 0 in 20/30 mice after correction.
- **Subtraction's estimate depends on stimulus labels.** It estimates the information of a gain-free counterfactual population and requires the stimulus label. A label-free linear decoder given ĝ cannot achieve it at Plan C's 45° steps: its I(N) is 27% lower, with q = 4.37. Division is label-free given ĝ, so its Δq of −1.23 is the figure achievable by a downstream readout.
- **Limitations.**
  - ĝ is a proxy from outside V1 (cross-area reliability about 0.81), so every method under-corrects and the gain's contribution is probably underestimated.
  - The simulations assume the fitted multiplicative model.
  - q varies widely across mice.
  - Only Plan C was analysed, and these corrections were not applied to the 8-mouse Functional Connectivity data.
  - An earlier note attributed the 10-fold advantage to more training data; the 2×2 shows it came from how ĝ was centred.

The two parts keep their own folders, code and results. `README_v0.md` is the original README of this repository, kept unchanged.
