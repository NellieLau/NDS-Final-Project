# State-dependent coding beyond the fitted gain model — EXPLORATORY extension (BO1.1, 30 V1 mice)

Code: `src/state/state_mouse.py` (per mouse: real data + matched simulations; `posthoc` mode for the post hoc checks), `src/state/summarize_state.py`.
Full tables: `table_state.md` (primary + secondary), `posthoc_table_state.md`; per mouse: `per_mouse_state.csv`, `posthoc_per_mouse.csv`.
Figures: `fig_state_encoding.png`, `fig_state_decoding.png`, `fig_state_posthoc.png`.

**Design.**
- **State.** State comes only from outside-V1 reference units, never from V1 or from decoding.
  - Encoding uses the Plan C ĝ, centred within condition and taken as a continuous variable.
  - Decoding uses a label-free state s = Σ reference activity / Σ reference means, split at its median into high and low.
- **Analysis 1 (encoding).** Fitted model MIX, b_i(s) = β_i + k_i μ_i(s), compared with INT = MIX + a ridge stimulus basis × state.
  - The basis has 4 direction harmonics and 4 TF contrasts; λ is chosen by inner CV.
  - Outer CV: 5-fold, condition-stratified, repeated 3 times. Score: held-out R² of within-condition variance.
- **Analyses 2–3 (decoding).**
  - Model: shrinkage LDA on raw responses, z-scored with training statistics only.
  - Tasks: binary adjacent pairs — direction pairs balanced over TF, TF pairs balanced over direction.
  - Matching: the same training size for every decoder, and the same test trials.
  - Train/test: in separate session-time blocks (primary).
  - Metric: decision-value d′.
- **Simulation and statistics.**
  - Matched gain-only simulation per mouse: MIX gain disattenuated for ĝ reliability, the real ĝ time course, real residual covariance, Poisson-like state-dependent noise, and gain-measurement error with the real reliability that also varies by condition.
  - Positive control: + a·k̄·(TF-tuning component)·δg, with a = 0.5 or 1.0.
  - Mice are the replicates. Tests are paired Wilcoxon of real vs simulation. Holm correction is applied across the 12 primary tests.
- **Freeze.** The design was frozen after a 2-mouse pilot. The pilot changes and their reasons are listed in the `state_mouse.py` docstring.
- **Post hoc.** The time-balanced state split and the correction-impact check were added after seeing the frozen results.

## Compact results (median over 30 mice; d′ = decision-value d′; real − sim with bootstrap 95% CI)

| Question | Statistic | Real V1 | Gain-only sim | Real − sim [95% CI] (mice real > sim) | p (Holm) | Known retuning a = 1.0 |
|---|---|---|---|---|---|---|
| 1 Encoding | ΔR² INT − MIX (% within-cond. var.) | **0.49** | −0.02 | **+0.51 [0.45, 0.67]** (29/30) | <0.001 | 0.05 (detected, p = 0.0002) |
| | … time-blocked CV / drift-controlled / beyond MIX+μ² | 0.38 / 0.49 / 0.42 | ≈ −0.02 | +0.39 / +0.48 / +0.44 | <0.001 each (secondary) | |
| | … direction harmonics only / TF contrasts only (post hoc) | 0.22 / 0.24 | | | <0.001 vs 0 | |
| 2 Readout | cross-state generalisation gap, direction | 0.42 | **0.24** (> 0, p < 10⁻⁶) | +0.21 [0.11, 0.37] (25/30) | <0.001 | 0.43 |
| | … time-balanced state split (post hoc) | 0.33 | 0.12 | +0.15 [0.01, 0.24] (21/30) | 0.004 (raw) | 0.21 |
| | cross-state generalisation gap, TF | 0.32 | **0.13** (> 0, p < 10⁻⁶) | +0.15 [0.11, 0.27] (26/30) | <0.001 | 0.23 |
| | … time-balanced state split (post hoc) | 0.14 | 0.07 | +0.08 [0.03, 0.15] (23/30) | <0.001 (raw) | 0.12 |
| | state-aware − pooled decoder, direction / TF | −0.53 / −0.25 | −0.26 / −0.25 | −0.27 / 0.00 | <0.001 (worse) / 1.0 | −0.28 / −0.21 |
| | within-state − pooled decoder, direction / TF | 0.34 / 0.16 | 0.36 / 0.05 | −0.03 / **+0.13 [0.08, 0.17]** | 1.0 / <0.001 | 0.45 / 0.11 |
| | gain-only decoder (proxy alone), direction / TF | 0.003 / 0.014 | | | 1.0 / 0.46 (vs 0) | |
| 3 Feature | state effect log(d′ high / d′ low), direction | 0.01 | 0.07 | −0.08 [−0.14, 0.02] | 0.46 | 0.01 |
| | state effect log(d′ high / d′ low), TF | 0.30 | 0.35 | −0.12 [−0.26, −0.03] (9/30) | 0.011 | **0.85** |
| | interaction TF − direction | 0.20 | **0.29** | −0.08 [−0.23, −0.01] (8/30) | 0.10 | **0.91** (p < 10⁻⁴) |
| Drift | early-vs-late generalisation gap, direction / TF | **1.17 / 0.49** | 0.08 / 0.03 | +1.13 / +0.42 | <0.001 (secondary) | |
| Correction | I(N): INT-based / MIX-based subtraction (post hoc) | **1.006 [1.003, 1.009]** | | ĝ shuffled within condition: 1.000 | | |
| | Δq (INT − MIX subtraction), ×10⁻³ | +0.04 [−0.005, 0.10] | | for scale: q 2.52 → 1.22 with the MIX-based gain subtraction | | |

Context (medians):
- State vs running Spearman 0.62. State vs session time 0.17. Lag-1 autocorrelation 0.73.
- Gain vs pupil 0.59 (K's results; 25 mice). Per-trial pupil is not cached.
- MIX R² 0.24. Linear session-time terms add a further 0.13 R².
- Training trials per state: 17 (direction), 27 (TF).
- Within-state d′: 6.3 (direction), 1.5 (TF).

## Direct answer

**What the existing gain model explains.**
- The fitted heterogeneous gain (MIX) accounts for most of the state-related structure.
- The gain-only simulation already reproduces the qualitative signatures that might be mistaken for switching:
  - a cross-state generalisation gap (direction 0.24, TF 0.13 d′; > 0 in the simulation);
  - no benefit from a state-aware decoder;
  - a feature asymmetry: high state helps TF discrimination more than direction (interaction 0.29 in the simulation).
- In real V1 that asymmetry is no larger than the gain predicts (0.20; if anything smaller). A known TF retuning would raise it to about 0.9.
- So rotation, cross-state failure and feature asymmetry are not evidence of different coding by themselves.

**What requires additional state-dependent coding.**
- **Encoding.** Stimulus-specific state effects beyond MIX are small but reproducible.
  - Held-out ΔR² is +0.5% of within-condition variance, about 2% of the variance MIX explains.
  - It appears in 29/30 mice and is absent in matched simulations.
  - It survives time-blocked CV, a stimulus-specific drift control, and a rate-nonlinear (μ²) gain.
  - Both the direction and the TF components carry it.
- **Readout.**
  - Cross-state generalisation is worse than gain predicts: +0.15 (direction) and +0.08 (TF) d′ with time-balanced splits. About 30–50% of the original excess (+0.21 / +0.15) was session-time composition.
  - For TF only, a decoder trained within a state beats a pooled decoder trained on the same number of trials by +0.07 to +0.13 d′ beyond the gain prediction.
- **Scale.**
  - These effects are 5–8× smaller than readout changes across session time. The early-vs-late gap exceeds the simulation by 1.13 / 0.42 d′ (1.17 / 0.49 real vs 0.08 / 0.03 simulated).
  - They are tied to the running-correlated part of the state. State residualised on running and time explains only 2% of variance, so that check has little power.

**How this changes the interpretation of our correction.**
- Very little.
- Also subtracting the extra stimulus × state terms (cross-fitted, the same folds as sub10) raises gain-free I(N) by 0.6% [0.3, 0.9] and leaves q essentially unchanged (+0.04 × 10⁻³). The gain correction itself raises I(N) by 44%. A shuffled-ĝ control gives no change.
- State-dependent coding beyond gain therefore contributes negligibly to the information-limiting "noise". It does not explain the saturation that remains after correction (q > 0 in 20/30 mice).
- The pooled-state information measure is distorted mainly by predictable gain, which we already correct. The larger non-gain nonstationarity is within-session drift, not state-specific recoding.
- The label caveat still applies: subtraction estimates a gain-free counterfactual population that only a label-informed estimate can reach.

**Altered representation/readout vs a different computational purpose.**
- **Representation and readout.** There is evidence of a modest change beyond gain in both:
  - small stimulus-specific encoding terms;
  - excess cross-state generalisation failure;
  - a small TF-specific benefit of state-specific readout.
- **A different computation.** There is no evidence for one:
  - no state-aware decoder advantage;
  - no feature-specific enhancement beyond the gain prediction;
  - the extra encoding terms are information-neutral at the population level;
  - cross-state readout changes are smaller than ordinary within-session drift.
- Fang et al. (eLife 103512) show that changing a single recurrent-gain parameter can switch what a network computes. That was only motivation here.
  - Our state is an outside-V1 activity and running signal, not a measure of recurrence.
  - Linear decoding of grating direction and TF cannot detect computations like predictive or barcode codes.
  - So this is absence of evidence under these tests, not evidence of absence.

## Limitations (specific)

- **State-aware decoder is uninformative.**
  - It has 2N features and only 17–27 training trials per state.
  - It is worse than pooled even in simulations, and the 1.0 retuning control gives it no direction advantage (p = 0.08).
  - The within-state vs pooled comparison is the informative readout test.
- **Encoding positive control lies mostly outside the INT basis.**
  - The TF-tuning retuning is detected only weakly (0.05%; detected at group level, not per mouse).
  - The real effect is 10× larger but of a different form. ΔR² measures effects within the compact basis only.
- **Locomotion and gain cannot be separated.**
  - State correlates with running at 0.62.
  - Per-trial pupil is not cached, so there is no pupil-residualised analysis.
- **The simulation slightly overpredicts the TF state benefit** (0.35 vs real 0.30). Real − simulation differences around 0.1 d′ are near this calibration error.
- **Pilot-stage changes** were made for estimability before the freeze:
  - Direction AUC-d′ hit its ceiling, so the primary metric became decision-value d′.
  - Random within-state splits shared temporal neighbours, so blocked splits became primary.
- **Post hoc checks** (not in the frozen family): the time-balanced split, the direction/TF split of ΔR², and the correction-impact check.
