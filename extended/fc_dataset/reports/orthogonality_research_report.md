# Research report: can multiplicative gain explain why the dominant noise mode is nearly orthogonal to the signal?

*Pre-registered three-stage analysis, Allen Visual Coding Neuropixels, 8 mice. Written 2026-12-13.*

- **Separate from** `reports/final_research_report.md`. None of the earlier analyses, results or conclusions were changed.
- **Pre-registration:** `reports/orthogonality_preregistration.md`. Its SHA-256 history and the code freezes are in `results/orthogonality/preregistration_sha256.txt`.

---

## 0. Bottom line

> **RQ.** Can the empirically measured multiplicative gain structure explain why the dominant noise mode is nearly orthogonal to orientation signals (Rumyantsev et al., Nature 2020)?

**Answer under the pre-registered decision logic: No, not as stated.** Each step of that verdict is graded in the table below.

| Step | Verdict | Key evidence |
|---|---|---|
| Is there near-orthogonality to explain? | **Cortex: yes, but it is generic.** The median angle between e₁ and the signal Δ is 81° (n = 100). | e₁ is not more orthogonal than a random direction; it is ≈ 2.5× *more aligned* (8 mice p = 0.039; validation 6 alone p = 0.16). **VISp (n = 40):** the premise fails at the pre-registered threshold (73°), so VISp stops at Stage 1. |
| Is e₁ the multiplicative gain mode β∘m? | **Not supported** at the pre-registered level. | β∘m captures 88% of the held-out top-mode variance that the data allow (criterion 90%). This is far better than uniform gain (8/8 mice), but no better than a stimulus-invariant mode. e₁ rotates with the stimulus only ≈ 27% as much as a pure gain mode predicts (p = 0.074). Single units are nonetheless multiplicative (multiplicative share 0.89–1.02). |
| Does the gain mode reproduce e₁'s alignment with the signal? | **Magnitude: yes** (A 2.6 vs 2.4). **Pair-by-pair pattern:** **not established.** After removing a shared-noise leak, r = 0.45 (6/8 mice, p = 0.074). | The first correlation test was invalidated by shared noise and has been corrected (§6.1). Where the pattern is measurable (4 mice), the gain mode predicts it almost perfectly (disattenuated r ≈ 1, [EXP]); in 3 mice it is not reproducible. |
| Why is the alignment small? | **Incidental cancellation.** | Per-neuron contributions cancel at random-sign level (Z = 1.2, p = 0.25; validation 1.0). The excess over 1/n is accounted for by magnitude structure (A_flip = 2.9), not by the signs of the contributions. Coupling is unrelated to stimulus preference (ρ = 0.01; β-shuffle R_β = 0.90, p = 0.95). |

**What this means.** In the full neuron space, the dominant noise mode's near-orthogonality to the orientation signal is no more special than high-dimensional random geometry. Neither the gain nor a gain–tuning arrangement is needed to explain it. Mathematically, the gain mode's alignment with a stimulus pair is set by the β-weighted response-energy difference between the two stimuli. Empirically, this reproduces the *size* of e₁'s alignment and, where measurable, its pair-by-pair pattern. Because e₁ is not cleanly identified with the gain mode (Stage 2), the gain cannot be credited as *the* explanation.

---

## 1. Scope, data and protocol

**Scope.**
- **Retained:** H1 of the final report (the dominant noise mode is the brain-wide gain).
- **Set aside:** H2, H3, the saturation ceiling and the κ framework.
- **No new datasets.** The Rumyantsev calcium data stay supplementary and were not used.

**Data.**
- Allen Visual Coding Neuropixels, functional-connectivity sessions; the same 8 mice as the final report:
  - development: M1 766640955, M2 767871931;
  - validation: M3 768515987, M4 771160300, M5 771990200, M6 774875821, M7 778240327, M8 778998620.
- Drifting gratings at contrast 0.8, **4 directions (0°, 45°, 90°, 135°) × 75 trials**, giving 6 stimulus pairs per mouse: three 45°, two 90° and one 135°.
- **Window:** spike counts in 0–2 s (0–1.11 s as a secondary window).
- **Units:** Allen QC and ≥ 0.5 Hz. Per mouse this leaves CTX 188–391, VISp 50–96 and non-visual 303–569 units.

**Populations.**
- **CTX** (pooled visual cortex): 10 random subsets of n = 100.
- **VISp:** 10 random subsets of n = 40.
- These are the H1 settings.
- **Gain reference:** non-visual units (as in H1).

**Protocol.**
1. Pre-registration written and hashed before any alignment, covariance or coupling quantity was computed.
2. Estimator self-test on synthetic data.
3. Code debugged on M1–M2 only, then frozen by hash before running M3–M8. This was done separately for each stage.
4. Stages evaluated in order, each against its pre-registered criteria before the next was run.

**Evidence classes.**

| Tag | Meaning |
|---|---|
| [PRE] | pre-registered test |
| [DIAG] | pre-declared diagnostic |
| [EXP] | exploratory |
| [CORR] | documented correction (§8) |

**Statistics.** The mouse is the unit of replication.
- Tests: exact Wilcoxon signed-rank, with 95% bootstrap CIs of the median over mice.
- Results are given for all 8 mice and for the 6 validation mice alone.
- Holm adjustment across the two populations is applied to the Stage 1 primary test.

**What Rumyantsev et al. reported.** The full text is paywalled; the abstract and Extended Data legends are public.
- **Data:** layer 2/3 V1, two-photon calcium imaging, 5 mice, gratings at ±30° (and ±6°), 217–332 trials per stimulus.
- **Claim:** "visual signals were perpendicular to the largest noise mode, which therefore did not limit coding fidelity".
- **Where it was measured:** in a **5-dimensional PLS subspace**, where "the eigenvector with the largest eigenvalue, e1, was the least well aligned with the signals, Δμ" (Extended Data Fig. 10c–e).
- **Why the space matters:** in 5 dimensions a random direction has E[cos²] = 1/5. In our full neuron space it has 1/n.

## 2. Critical evaluation of the rationale

**Notation.**
- Pair (A, B): Δ = μ_A − μ_B, m = (μ_A + μ_B)/2, Σ = (Σ_A + Σ_B)/2, e₁ = top eigenvector of Σ.
- Model: x = μ_s∘(1 + βη) + ε, with Var η = σ² and **unrestricted β**.

**(i) Covariance structure.**

  Σ = σ²[(β∘m)(β∘m)ᵀ + ¼(β∘Δ)(β∘Δ)ᵀ] + Ψ̄.

If the first term dominates, e₁ ≈ β∘m/‖β∘m‖ (Davis–Kahan). This is an empirical question, tested in Stage 2.

**(ii) Alignment identity.** Because m_iΔ_i = ½(μ_A,i² − μ_B,i²):

  cos(β∘m, Δ) = Σᵢ βᵢ mᵢ Δᵢ / (‖β∘m‖‖Δ‖) = ½ Σᵢ βᵢ (μ_A,i² − μ_B,i²) / (‖β∘m‖‖Δ‖).

- **Uniform β:** cos(m, Δ) = (‖μ_A‖² − ‖μ_B‖²) / (‖μ_A + μ_B‖ ‖μ_A − μ_B‖). This is zero exactly when ‖μ_A‖ = ‖μ_B‖: the diagonals of a parallelogram are perpendicular only for a rhombus.
- **So the gain fixes *which* direction dominates, but not its angle to Δ.** Orthogonality additionally requires the β-weighted response energy Σᵢ βᵢ μ_s,i² to be equal for both stimuli. Equivalently, the signed contributions uᵢ = βᵢ mᵢ Δᵢ must cancel across neurons.
- **Heterogeneity.** Write βᵢ = β̄(1 + δᵢ). Then

  Σ βᵢ mᵢ Δᵢ = β̄[½(‖μ_A‖² − ‖μ_B‖²) + n·Cov(δᵢ, mᵢΔᵢ)].

  Coupling changes the alignment only through its covariance with each neuron's A-vs-B energy preference.

**(iii) Random geometry.**
- A direction unrelated to Δ has E[cos²] = 1/n, i.e. about 85° at n = 100.
- **A sum of random-sign contributions** cancels to O(n^{-1/2}). Systematic structure either over-cancels (balanced preferences) or leaves an O(1) imbalance.
- **"Nearly orthogonal" in the full space is therefore the default.** It is informative only relative to A = n·cos² = 1, and to a sign-randomisation null.

**(iv) An exact decomposition** (used in Stage 3). For a unit vector w:

  A(w) = n(w·Δ)²/‖Δ‖² = **A_flip** × **Z**,

- A_flip = n·Σᵢ wᵢ²Δᵢ² / ‖Δ‖² is the alignment expected if the contributions had random signs. It exceeds 1 when heavily weighted neurons also have large |Δᵢ|.
- Z = (w·Δ)² / Σᵢ wᵢ²Δᵢ² is the sign structure: 1 = random signs, < 1 = systematic cancellation, > 1 = systematic imbalance.

**(v) Not analysed (set aside).** The same gain also creates ¼σ²(β∘Δ)(β∘Δ)ᵀ, which for uniform β lies exactly along Δ. This term belongs to the set-aside H2/H3.

**Verdict on soundness.**
- **Sound** as a two-part explanation:
  1. the dominant mode is β∘m;
  2. Σ βᵢ mᵢ Δᵢ cancels.
- **Part 2 does not follow from the gain.** It is a property of tuning and coupling.
- **Identifiability with our data:**
  - **Finite-trial bias.** Δ̂'s noise is largest along e₁, inflating naive cos² by ≈ λ₁(1/T_A + 1/T_B)/‖Δ‖². In the self-test the naive estimator gave A ≈ 1.6–4.0 when the truth was 0; we corrected for this (§3).
  - **Multiplicative vs additive** is identified only through the stimulus-dependent rotation of β∘m_p, which is small here (ρ_rot ≈ 0.10).
  - **β̂ is noisy:** only 150 training trials, read out against a weak non-visual gain.
  - **Space:** Rumyantsev's PLS-subspace setting is not reproduced.

## 3. Estimator (validated before any real data)

For a unit vector u computed without the Δ-half (T_A, T_B trials):

  ĉ²(u) = [(uᵀΔ̂)² − s²_A(u)/T_A − s²_B(u)/T_B] / [‖Δ̂‖² − Σᵢ(s²_A,i/T_A + s²_B,i/T_B)],   A(u) = n·ĉ².

- **[CORR 2] Aggregation:** ratio of means. Numerators and denominators are summed over the 20 split evaluations of each subset × pair before dividing.
- **Self-test** (`results/orthogonality/selftest.txt`): n = 100, 37 trials per stimulus, λ₁ = 40.

| Signal-to-noise | true A | per-evaluation ratio | **ratio of means** | naive | random vectors |
|---|---|---|---|---|---|
| 10 | 0 / 1 / 5 | −0.02 / 0.86 / 4.72 | **0.03 / 0.97 / 5.06** | 1.56 / 2.37 / 5.90 | 1.00 |
| 3 | 0 / 1 / 5 | −0.65 / 0.25 / 3.50 | **−0.11 / 0.97 / 4.83** | 3.98 / 4.71 / 7.25 | 1.0 |

- **Real data are in the validated range.** Median signal-to-noise is ≈ 20 (5th percentile ≈ 7).
- **Estimator check on real data:** for random vectors, A = 0.97–1.02 in every mouse and population.

---

## 4. Stage 1 — the geometric observation [PRE]

**Design.**
- **e₁:** pair-pooled noise covariance from one trial half (≈ 37 trials per stimulus).
- **Δ̂:** from the other half; then the halves are swapped.
- **Repetition:** 10 splits × 10 neuron subsets × 6 pairs.

**References (same estimator):**
- random directions (A = 1);
- noise eigenvectors e₂–e₁₀ (Rumyantsev's "least aligned" claim);
- the alignment a noise-like signal would have, A_noise = n·λ₁/trΣ.

**Quality:** split-half reliability of e₁ is |cos| = 0.95 (median).

**Results, primary analysis (0–2 s, 45° pairs).** Per mouse, `results/orthogonality/stage1_per_mouse.csv`:

| mouse | CTX A₁ | CTX angle | VISp A₁ | VISp angle |
|---|---|---|---|---|
| M1 (dev) | 14.8 | 67° | 3.9 | 72° |
| M2 (dev) | 2.4 | 81° | 4.1 | 71° |
| M3 | 6.5 | 75° | 6.4 | 66° |
| M4 | 2.9 | 80° | 1.1 | 80° |
| M5 | 0.0 | 90° | −0.1 | 90° |
| M6 | 2.7 | 81° | 2.9 | 74° |
| M7 | 1.2 | 84° | 2.1 | 77° |
| M8 | 1.7 | 83° | 6.9 | 65° |

Group results (`stage1_group.csv`; Wilcoxon of A₁ vs 1 is two-sided):

| population | cohort | A₁ median [95% CI] | p (Holm) | mice > 1 | angle | premise (≥ 75.5°) | vs random geometry |
|---|---|---|---|---|---|---|---|
| CTX | all 8 | **2.53** [1.24, 6.49] | 0.039 (0.047) | 7/8 | **81°** | **holds** | **more aligned than random** |
| CTX | validation 6 | 2.17 [0.63, 4.71] | 0.16 (0.19) | 5/6 | 82° | holds | inconclusive (replicates by the effect-size rule) |
| VISp | all 8 | 3.39 [1.09, 6.43] | 0.023 (0.047) | 7/8 | **73°** | **fails** | more aligned than random |
| VISp | validation 6 | 2.51 [0.50, 6.68] | 0.094 (0.19) | 5/6 | 75.5° | fails (borderline: median cos² 0.0627 vs 0.0625) | inconclusive |

**Secondary results.**
- **Relative to the noise.** The signal strongly avoids e₁ relative to a noise-like vector: A₁ ≈ 2.5 vs A_noise ≈ 40 in CTX and 17 in VISp; 8/8 mice, p = 0.0039, in both populations.
- **"Least aligned of the top modes"** (Rumyantsev): partly reproduced in CTX only.
  - CTX: A₁ < median A(e₂…e₁₀) = 4.6 in 6/8 mice (p = 0.125; validation 5/6, p = 0.031).
  - VISp: not reproduced (3/8, p = 0.77).
- **Robust across pairs and windows.**
  - 90° and 135° pairs: CTX A₁ = 2.7 (p = 0.016) and 2.4 (p = 0.0078, 8/8).
  - 0–1.11 s window, 45° pairs: CTX A₁ = 3.7 (p = 0.016, 7/8), angle 79°.

**Diagnostic: angle vs n** [EXP] (`src/orth_diag_n.py`; Fig. O1b). Medians over 8 mice, 45° pairs, 0–2 s:

| population | n | A₁ | angle | mice meeting the premise |
|---|---|---|---|---|
| CTX | 20 | 2.3 | 70° | 1/8 |
| CTX | 40 | 2.5 | 75.5° | 4/8 |
| CTX | 100 | 3.0 | 80° | 7/8 |
| CTX | 150 | 3.0 | 82° | 7/8 |
| VISp | 20 | 3.4 | 66° | 1/8 |
| VISp | 40 | 3.9 | 72° | 3/8 |

**Reading the diagnostic.**
- The absolute angle tracks the random-geometry curve arccos(n^{-1/2}), offset by a roughly constant factor A ≈ 2.5–4.
- VISp misses the premise mainly because it is analysed at n = 40. At matched n = 40, cortex sits exactly at the threshold.
- VISp is also somewhat more aligned than cortex (3.9 vs 2.5).

**Verdict, Stage 1.**
- **CTX:**
  - the premise holds (81°);
  - the near-orthogonality is **not** beyond random geometry: e₁ is ≈ 2.5× more aligned than a random direction (8 mice: p = 0.039, Holm 0.047);
  - in the validation 6 alone the direction holds (5/6, median 2.2) but is not significant (p = 0.16).
- **VISp:** the premise fails at the pre-registered absolute threshold.
  - The failure is marginal (the CI spans the threshold) and largely dimensional, so it is not credible evidence of non-orthogonality.
  - The continuation rule is nonetheless explicit, and VISp is **not carried into Stages 2–3**.

![O1](../figures/orthogonality/O1_geometry.png)

*O1. (a) Alignment of the signal with the dominant noise mode, other noise modes and a noise-like vector (A = n·cos²; dashed line = random direction). Hollow markers: development mice. Bars: medians. (b) [EXP] Angle between e₁ and Δ versus population size, against the random-direction curve.*

---

## 5. Stage 2 — is e₁ the multiplicative gain mode? [PRE] (CTX)

**Design** (no leakage).
- For each held-out pair p, β̂ (a free per-unit fit), the additive loading and the stimulus-invariant PC₁ are estimated **only from the complementary pair's 150 trials**.
- Test-pair means come from one half; the held-out covariance Ŝ and e₁ come from the other.

**Models compared:**
- single-unit axis;
- additive gain (fixed loading);
- invariant PC₁;
- uniform multiplicative (m);
- heterogeneous multiplicative (β∘m);
- β-shuffled control;
- data ceiling (e₁ of the same pair from independent trials).

**Metric:** V = held-out top-mode variance captured.

**Results** (`stage2_group.csv`; medians over 8 mice, all 6 pairs).

| | single unit | uniform m | additive | invariant PC₁ | **β∘m** | β shuffled | ceiling |
|---|---|---|---|---|---|---|---|
| V | 0.37 | 0.64 | 0.79 | 0.84 | **0.82** | 0.26 | 0.92 |
| cos²(·, held-out e₁) | — | 0.56 | 0.77 | 0.80 | 0.77 | — | 0.89 |
| off-diagonal cov. similarity | — | 0.54 | 0.70 | 0.71 | 0.73 | — | 0.89 |

| criterion | result | met? |
|---|---|---|
| (a) V(β∘m)/V(ceiling) ≥ 0.90 | **0.882** (validation 0.898) | **no** (narrowly) |
| (b) stimulus-specific rotation ΔV_spec > 0 | 6/8 mice, p = 0.074 (validation 4/6, p = 0.16) | no |
| (c) rotation fidelity F ≥ 0.5 | **0.27** [−0.14, 0.41] | no |
| power: predicted rotation ρ_rot ≥ 0.02 | 0.099 | powered |

- **Secondary comparisons:**
  - β∘m > uniform m: 8/8, p = 0.0039 (validation 6/6);
  - β∘m > β-shuffled: 8/8, p = 0.0039;
  - β∘m vs additive: 5/8, p = 0.16;
  - β∘m vs invariant PC₁: 3/8, p = 0.95.
- **45° pairs only:** V_norm 0.86, F 0.15.

**Pre-declared diagnostics.**
- **[DIAG] D1, cortical-complement gain reference.**
  - Result: V_norm 0.897; ΔV_spec 6/8, p = 0.055; F 0.35 [−0.08, 0.50]; β∘m vs additive p = 0.074.
  - By the pre-declared rule (both V_norm ≥ 0.90 *and* F ≥ 0.5 are required), the shortfall is **not** attributable to the gain reference.
- **[DIAG] D3, single-unit affine test across the 4 directions.**
  - Method: gain loading from one trial half, mean rate from the other. S_mult = within-unit slope / across-unit slope (1 = multiplicative, 0 = additive).
  - **Non-visual reference:** S_mult = 0.89 [0.79, 1.17]; > 0 in 8/8 (p = 0.0039); not different from 1 (p = 0.27).
  - **Cortical leave-one-out reference:** 1.02 [0.83, 1.13].
  - Replicates in the validation 6: 0.85 and 0.96.
  - **Verdict: multiplicative at the single-unit level.**

**Verdict, Stage 2: not supported** (pre-registered rule: criterion (a) fails).
- **What we can say.**
  - Single units couple multiplicatively to the shared gain, with heterogeneous coupling.
  - The heterogeneous gain mode β∘m is a far better description of e₁ than uniform gain (0.82 vs 0.64).
- **What we cannot say.** The population's dominant eigenvector is not *identified* as the multiplicative mode:
  - a stimulus-invariant mode predicts it equally well;
  - it rotates with the stimulus pair only about a quarter as much as a pure gain mode would.
- **Most likely reading** (not decided by these data): e₁ is the gain mode mixed with stimulus-invariant shared structure. The noisy β̂ is a contributing measurement limit (D1 moves F from 0.27 to 0.35).

**Continuation.** The stop rule is not triggered (V_norm 0.88 ≥ 0.80; upper CI of F 0.41 ≥ 0.25). Stage 3 runs, with the caveat that "e₁ = β∘m" holds only approximately.

![O2](../figures/orthogonality/O2_gain_mode.png)

*O2. (a) Held-out variance of the pair's dominant noise mode captured by each model (cortex, all 6 pairs). (b) Stimulus-specific rotation of the population mode (F; 0 = invariant, 1 = fully multiplicative) and the single-unit multiplicative share (S_mult).*

---

## 6. Stage 3 — origin of the alignment [PRE] (CTX)

**Inputs, all cross-fitted.** β̂ from the complementary pair; m̂ and Δ̂ from opposite halves.

### 6.1 3a — does the gain mode reproduce e₁'s alignment?

**Magnitude [PRE].** Valid as designed: the per-split unbiased estimates do not depend on shared noise.
- A_obs = 2.44, A(β∘m) = 2.61, A(uniform m) = 3.56.
- Median |ln(A_model/A_obs)| = 0.41 ≤ ln 2: **met** (validation 0.57).
- The uniform mode overestimates the alignment; β∘m is closer (A_model < A_unif in 7/8 mice, p = 0.023).
- **Caveat:** on 45° pairs in the validation 6 alone, the magnitude criterion is not met (1.14).

**Pair-by-pair correlation — original test [PRE], declared invalid [CORR 3].**
- Original result: r(s_obs, s_model) = 0.89, 8/8 mice, p = 0.0039; reliability 0.98.
- **Why it is invalid.** Within one split, the two quantities use independent halves. But averaging them over complementary splits makes both converge to projections of the *same* full-data Δ̂. Δ̂'s noise is concentrated along e₁ ≈ β∘m, so this shared noise is strongly correlated between the two estimates.
- **How it was detected.** A [CHECK] found that across-split deviations of s_obs and s_model correlate at −0.90: the complementary halves move in opposition.
- **Why we fixed it.** The original r and reliability could be inflated, so neither is used for inference.

**Corrected test [CORR 3]** (`stage3a_disjoint`; disjoint halves, 10 fixed partitions).
- s_obs is computed entirely within half I (with sub-splits inside it), and s_model entirely within half II, and vice versa.
- Correlations are taken only *across* halves.
- **Label-permutation control** (true Δ = 0, unnormalised projections):
  - the leaky within-half design gives r = **0.91**;
  - the disjoint design gives r = **−0.01**.

| cohort | r (disjoint halves), median | mice with r > 0 | p (one-sided) | reliability of s_obs | 3a correlation criterion |
|---|---|---|---|---|---|
| all 8 | **0.45** | 6/8 | **0.074** | 0.56 | **not met** (powered by the pre-registered rule, ≥ 0.3) |
| validation 6 | 0.16 | 4/6 | 0.22 | 0.26 | not met; underpowered (< 0.3) |
| permuted labels, all 8 | −0.01 (leaky design: 0.91) | 4/8 | 0.42 | 0.02 | leak demonstrated; fix verified |

**Per mouse** (`stage3a_corrected_per_mouse.csv`), r with the reliability of s_obs in parentheses:
- M1 0.91 (0.89)
- M2 0.64 (0.64)
- M3 0.86 (0.79)
- M4 −0.21 (0.03)
- M5 0.05 (−0.19)
- M6 0.26 (0.49)
- M7 −0.68 (−0.28)
- M8 0.79 (0.83)

**Where the pattern is measurable, it is predicted almost perfectly.** [EXP]
- In the four mice where e₁'s pair-by-pair alignment is reproducible across disjoint halves (reliability ≥ 0.6: M1, M2, M3, M8), the gain mode predicts it essentially perfectly: disattenuated r = 0.96–1.01.
- In M4, M5 and M7 the observed pattern does not reproduce across halves (reliability ≤ 0.03). The alignments there are too close to zero relative to the noise to be measured, so no prediction can be tested.
- The uniform mode m correlates at 0.57 (descriptive).

**Verdict, 3a: not met.**
- The magnitude criterion is met, but the pre-registered correlation criterion is not.
- **Reason category: mainly measurement.** The power is heterogeneous: high in half the mice, absent in the rest. There is no contradictory evidence: no mouse with a measurable pattern disagrees with the gain-mode prediction.
- **By the letter of §7,** this counts as "3a fails with adequate power", because the median reliability of 0.56 passes the ≥ 0.3 rule.

### 6.2 3b — systematic or incidental cancellation? [PRE]

**Statistic:** Z = mean T / mean G (sign-randomisation null = 1).
- Empirical sign-flip check: 0.997.

| cohort | Z median [95% CI] | p (vs 1) | mice > 1 | class |
|---|---|---|---|---|
| all 8 | 1.22 [0.77, 1.51] | 0.25 | 5/8 | **incidental (random-sign level)** |
| validation 6 | 1.01 [0.71, 1.40] | 0.84 | 3/6 | **incidental** |
| 45° pairs, all 8 | 1.10 [0.44, 1.53] | 0.74 | 5/8 | inconclusive (CI below 0.5) |

**Descriptive:**
- net |Σu| / Σ|u| = 0.32;
- 57% of Σ|u| comes from units preferring stimulus A.

**Exact decomposition** (`src/orth_checks.py`): A_model = A_flip × Z.
- A_flip = **2.92** [2.20, 4.15], > 1 in 8/8 (p = 0.0039); Z = 1.22.
- So the ≈ 2.5× excess alignment over a random direction comes from **magnitude structure**: units with large gain weight βᵢmᵢ also have large |Δᵢ|. It does not come from the signs of the contributions.

### 6.3 3c — does the β–tuning relationship shape the alignment? [PRE]

| cohort | A(β∘m) | A(β shuffled) | R_β median | p (two-sided) | class |
|---|---|---|---|---|---|
| all 8 | 2.61 | 3.40 | 0.90 | 0.95 | **no detectable contribution** |
| validation 6 | 2.28 | 3.40 | 0.78 | 0.56 | no detectable contribution |

**Descriptive:**
- Spearman ρ(β̂ᵢ, preference Δᵢ/mᵢ) = 0.01 (p = 0.74): coupling is unrelated to which stimulus a unit prefers.
- The heterogeneity term is 36% of |numerator|, but it is incidental.
- Coupling CV ≈ 1.6 (M7 is extreme because its gain is weak).

![O3](../figures/orthogonality/O3_origin.png)

*O3. (a) Signed alignment of e₁ with Δ (trial half I) against that of the gain mode β∘m (half II), for all mouse × pair points in one partition. (b) Alignment indices: observed e₁, gain mode, uniform mode, and the random-sign expectation A_flip. (c) Sign structure Z and β–tuning ratio R_β relative to their nulls.*

---

## 7. Overall answer (pre-specified logic, §7 of the pre-registration)

**The pre-specified logic.**
- "Yes" requires all of: the Stage 1 premise, Stage 2 (a)+(b), and 3a.
- "No" holds if Stage 2 (a) fails, or if 3a fails with adequate power.

**Outcome.**
- Stage 2 (a) failed (0.882 < 0.90), and the corrected 3a correlation test failed (p = 0.074). The pre-specified answer is therefore **No**, on two counts.
- The Stage 2 failure is narrow: the validation 6 alone reach 0.898, and the cortical reference 0.897. Both are still below 0.90.
- **Reason category, Stage 2:** partly *measurement* (noisy β̂ from 150 trials) and partly *genuine contradictory evidence*: e₁ does not rotate with the stimulus as a pure gain mode should (F ≈ 0.3), and a stimulus-invariant mode predicts it as well.
- **Reason category, 3a:** mainly *measurement*. The pair-by-pair alignment is not reproducible in 3–4 of 8 mice, and where it is reproducible the gain mode predicts it.

**The scientific content behind the "No".**
1. **There is little to explain.** In the full neuron space, near-orthogonality of e₁ and Δ is the default for any direction not built from the signal. e₁ is in fact slightly *more* aligned than chance.
2. **No design principle is needed.** The ≈ 2.5× excess over chance is accounted for by the random-sign expectation A_flip, i.e. by magnitude structure.
   - The signed contributions cancel only at chance level (Z ≈ 1).
   - Gain coupling is unrelated to stimulus preference (R_β ≈ 1, ρ ≈ 0).
3. **Given the gain mode, its alignment is partly predicted.**
   - The magnitude is reproduced: 2.6 vs 2.4.
   - The pair-by-pair pattern: near-perfectly predicted in the 4 mice where it is measurable (disattenuated r ≈ 1; [EXP]), but the pre-registered group test is not met (r = 0.45, 6/8, p = 0.074).
   - Mechanistically, it follows the β-weighted response-energy difference between the two stimuli, ½Σβᵢ(μ_A,i² − μ_B,i²).

**Established** (each holds in all 8 mice and replicates in the validation 6, unless noted):

| claim | evidence |
|---|---|
| The near-orthogonality of e₁ and Δ in full neuron space is generic, not beyond random geometry. | e₁ is ≈ 2.5× *more* aligned than a random direction. CTX: 8 mice p = 0.039 (validation p = 0.16; replicates by the effect-size rule). |
| The near-orthogonality depends on dimension. | The angle grows with n along the random-geometry curve [EXP]. |
| Single units couple multiplicatively to the shared gain. | S_mult ≈ 0.9–1.0. |
| The heterogeneous gain mode describes e₁ much better than uniform gain. | 8/8 mice, p = 0.0039. |
| The cancellation of per-neuron contributions is at chance level. | Z ≈ 1 (incidental). |
| The excess alignment comes from magnitude structure. | A_flip ≈ 2.9. |
| Gain coupling is unrelated to stimulus preference. | ρ ≈ 0. |
| Shuffling β across neurons does not change the alignment. | R_β ≈ 1. |
| The gain mode reproduces the magnitude of e₁'s alignment. | A 2.6 vs 2.4. |

**Not established:**
- that e₁ *is* the multiplicative gain mode (Stage 2 not supported; stimulus-specific rotation not detected, p = 0.074);
- that the gain mode predicts e₁'s pair-by-pair alignment at the group level (corrected r = 0.45, p = 0.074);
- anything about VISp beyond Stage 1;
- anything about Rumyantsev's claim in its native 5-D PLS subspace;
- whether the gain affects information. This question was set aside.

## 8. Corrections and deviations (complete log)

| # | when | what | why | effect |
|---|---|---|---|---|
| 1 | before any analysis | The design assumed 8 directions; the data have 4. Pairs, training set, specificity test and 3a were adapted. | factual error in the first draft | design only |
| 2 | after the synthetic self-test, before real data | Ratio-of-means aggregation of A. | per-evaluation ratio biased low (0.86 at A = 1) | removes bias (self-test) |
| 3 | **after the Stage 3 results** | The 3a correlation was recomputed from disjoint halves; the original r is declared invalid. | shared Δ̂ noise from split averaging (found by a check) | r 0.89 → 0.45 and p 0.0039 → 0.074; the 3a correlation criterion is no longer met (the leaky design gives r = 0.91 under permuted labels) |
| — | during development (M1–M2) | Added an SNR column, a population option and a [DIAG] option. | diagnostics | Stage 2 default output verified bit-identical |
| — | after Stage 1 | [EXP] angle-vs-n diagnostic; [DIAG] D1 and D3 after Stage 2 (pre-declared); [CHECK] leakage and decomposition. | interpretation | labelled; not used for decisions |

- **Unchanged after results were seen:** no threshold, null, inclusion rule or preprocessing step.
- **Hashes:** the code-freeze hash for each stage is in `results/orthogonality/preregistration_sha256.txt`.

## 9. Leakage, circularity and estimation bias

| risk | control | status |
|---|---|---|
| e₁ and Δ̂ from the same trials (inflates alignment) | independent halves plus the unbiased estimator; the naive estimator is shown in the self-test | controlled |
| Noise-like Δ̂ noise along e₁ | bias-corrected numerator and denominator; ratio of means | validated (self-test) |
| β estimated on the test stimuli | β̂, additive loading and invariant PC₁ from the complementary pair only | controlled |
| Model means and held-out covariance from the same trials | means from one half, Ŝ from the other | controlled |
| Gain reference shares units with the decoded population | non-visual reference (D1: disjoint cortical complement) | controlled |
| Shared noise between s_obs and s_model after split averaging | **found** by a check; corrected with disjoint partitions; demonstrated by the label-permutation control | corrected [CORR 3] |
| Development mice used to debug code | metrics fixed beforehand; code frozen by hash; validation 6 reported separately | controlled |

## 10. Limitations

1. **Space and modality differ from Rumyantsev.**
   - Full neuron space versus a supervised 5-D PLS subspace; spikes versus calcium; 45°–135° versus 60° pairs; n ≤ 150 versus up to ~2000.
   - **Not tested:** their claim in its native space. In 5-D, chance is 1/5 and "perpendicular" is genuinely non-trivial.
2. **The premise threshold was absolute** (75.5°) and does not scale with n. This, not VISp biology, is the main reason VISp stopped at Stage 1. With hindsight, the relative index A is the better premise criterion. We did not switch post hoc.
3. **Thin training set for β̂:** 4 directions leave 150 training trials. The predicted rotation (ρ_rot ≈ 0.1) is small, and F has a wide CI (−0.14 to 0.41).
4. **Weak gain in M7** (σ_g² 0.013): β̂ CV ≈ 33, and e₁ is not the mean-rate direction there.
5. **Little power for the validation-only tests:** 8 mice (6 for validation), so the minimum two-sided p is 0.0078 (0.031). Several validation-only tests are not significant even where the direction replicates.
6. **3a correlation was corrected post hoc.** The corrected design uses half the trials per estimate, so it is noisier.
7. **An additive input passed through an expansive output nonlinearity also produces rate-scaled loadings.** S_mult ≈ 1 does not distinguish a true multiplicative gain from this.

## 11. Biological interpretation

- **The dominant shared fluctuation is a brain-wide gain** (H1). Each neuron's coupling to it scales with its own stimulus-evoked rate, i.e. it is multiplicative at the unit level. Coupling strength varies widely across neurons.
- **Its population direction is a positive, rate-weighted vector.** The orientation signal Δ is a mixed-sign contrast vector.
- **In ~100 dimensions such vectors are nearly perpendicular by default.** The residual alignment is set by how much more β-weighted "response energy" one stimulus evokes than the other.
- **No orthogonalising design is detected.**
  - The cancellation across neurons is no tighter than chance.
  - Coupling is not arranged by stimulus preference.
  - This argues against reading the perpendicularity, at least in the full space and in these data, as a cortical design principle that steers gain fluctuations away from the signal.
- **What this does not imply about information.** That question depends on the small Δ-aligned components of the noise, set aside here.

## 12. Reproduction

```bash
python src/orth_cache.py data/raw/allen_fc/session_<id>.nwb          # per mouse: cache counts (data/interim, git-ignored)
python src/orthogonality.py selftest                                # estimator self-test
python src/orthogonality.py stage1 <id>                             # per mouse
python src/orthogonality_stats.py stage1
python src/orth_diag_n.py                                           # [EXP] angle vs n
python src/orthogonality.py stage2 <id> CTX                         # per mouse
python src/orthogonality_stats.py stage2
python src/orthogonality.py diag_complement <id>; python src/orth_diag_stage2.py     # [DIAG] D1, D3
python src/orthogonality.py stage3 <id> CTX
python src/orthogonality_stats.py stage3
python src/orth_checks.py                                           # [CHECK] leakage + decomposition
python src/orthogonality.py stage3a_disjoint <id> CTX               # [CORR 3]
python src/orthogonality_stats.py stage3a_corrected
python src/make_orthogonality_figures.py
```

**Outputs:** `results/orthogonality/`, with `*_stats.txt` for each stage, and `figures/orthogonality/O1–O3.png`. The whole pipeline runs in about 15 minutes for 8 mice.
