# Pre-registration: can multiplicative gain explain why the dominant noise mode is nearly orthogonal to the signal?

Written 2026-12-13, **before** any of the analyses below were run. The only data operation done beforehand was caching spike counts and counting included units/trials (`src/orth_cache.py`). The SHA-256 of this file is recorded in `results/orthogonality/preregistration_sha256.txt` when the first analysis starts; any later change to this file is listed in §8 of the report, with reasons.

---

## 0. Research question and scope

> **RQ.** Can the empirically measured multiplicative gain structure explain why the dominant noise mode is nearly orthogonal to orientation signals, as observed by Rumyantsev et al. (Nature 580:100, 2020)?

- **Retained:** H1 from the final report (the dominant noise mode is the brain-wide gain; split-half |cos| 0.95, 8/8 mice).
- **Set aside:** H2, H3, the saturation ceiling and the κ framework.
- No new datasets, hypotheses or frameworks.

**What Rumyantsev et al. reported.** From the accessible abstract and Extended Data legends:
- **Recording:** layer 2/3 V1, two-photon calcium imaging, 5 mice; gratings at ±30° (and ±6°); 217–332 trials per stimulus.
- **Claim:** "visual signals were perpendicular to the largest noise mode".
- **Where it was measured:** in a 5-dimensional PLS subspace. In it, "the eigenvector with the largest eigenvalue, e1, was the least well aligned with the signals, Δμ" (Extended Data Fig. 10c–e).
- **Chance level differs:** in 5 dimensions, a random direction has E[cos²] = 1/5. In the full n-neuron space it has 1/n.

## 1. Critical evaluation of the rationale (mathematics)

**Notation.**
- Two stimuli A and B: Δ = μ_A − μ_B and m = (μ_A + μ_B)/2.
- Noise covariance Σ = (Σ_A + Σ_B)/2; e₁ is its top eigenvector.

**Multiplicative model (coupling not assumed uniform).** x = μ_s ∘ (1 + βη) + ε_s, with Var η = σ².

- Each stimulus: Σ_s = σ² c_s c_sᵀ + Ψ_s, where c_s = β∘μ_s.
- Pooled over the pair:

  Σ = σ² [ (β∘m)(β∘m)ᵀ + ¼ (β∘Δ)(β∘Δ)ᵀ ] + Ψ̄.   (1)

- **Additive alternative:** Σ_s = σ² a aᵀ + Ψ_s, with a loading a that does not depend on the stimulus.

**P1. Dominant mode.**
- If σ²‖β∘m‖² is well separated from the rest of (1), then e₁ ≈ β∘m/‖β∘m‖.
- By Davis–Kahan, sin∠(e₁, β∘m) ≤ ‖rest‖ / gap.
- *Testable:* this needs held-out prediction of e₁ (Stage 2).

**P2. Alignment identity.** Because m_iΔ_i = ½(μ_A,i² − μ_B,i²):

  cos(β∘m, Δ) = Σ_i β_i m_i Δ_i / (‖β∘m‖ ‖Δ‖) = ½ Σ_i β_i (μ_A,i² − μ_B,i²) / (‖β∘m‖ ‖Δ‖).   (2)

- **Uniform β:**

  cos(m, Δ) = (‖μ_A‖² − ‖μ_B‖²) / (‖μ_A + μ_B‖ ‖μ_A − μ_B‖).

  This is zero exactly when ‖μ_A‖ = ‖μ_B‖: the diagonals of the parallelogram spanned by μ_A and μ_B are perpendicular only for a rhombus.
- **Consequence 1: the gain alone does not imply orthogonality.**
  - The gain fixes *which* direction dominates: the positive, rate-scaled β∘m.
  - Orthogonality then requires that the β-weighted response energy E_β(s) = Σ_i β_i μ_s,i² be equal for the two stimuli.
  - Equivalently, the signed contributions u_i = β_i m_i Δ_i must cancel: neurons preferring A contribute u_i > 0, neurons preferring B contribute u_i < 0.
- **Consequence 2: where heterogeneity enters.** Write β_i = β̄(1 + δ_i) with mean δ = 0. Then

  Σ β_i m_i Δ_i = β̄ [ ½(‖μ_A‖² − ‖μ_B‖²) + n · Cov_i(δ_i, m_iΔ_i) ].

  Heterogeneity changes the alignment only through the covariance between a neuron's coupling and its A-vs-B energy preference.

**P3. Random geometry.**
- For a direction u unrelated to Δ, E[cos²(u, Δ)] = 1/n, giving a typical angle of about 85° at n = 100 and 83° at n = 40.
- For a sum of n contributions with random signs, |Σu_i| ~ (Σu_i²)^{1/2}, so cos = O(n^{-1/2}). This is "incidental" cancellation.
- Systematic population structure moves the cosine away from this level in one of two ways:
  - balanced stimulus preferences give over-cancellation, o(n^{-1/2});
  - over-represented directions give a systematic imbalance, O(1).
- **Consequence 3.** "Nearly orthogonal" in the full neuron space is the generic expectation. It is meaningful only relative to 1/n and to a sign-randomisation null.

**P4. Note, not tested (set aside).**
- Eq. (1) also contains ¼σ²(β∘Δ)(β∘Δ)ᵀ. For uniform β this term lies exactly along Δ.
- The same gain therefore produces a large orthogonal mode and a small aligned mode. This belongs to the set-aside H2/H3 and is not analysed here.

**Verdict on soundness.**
- The rationale is mathematically sound once it is stated as a two-part explanation:
  1. the dominant mode is the gain mode β∘m;
  2. the signal is orthogonal to β∘m because the signed contributions β_i m_i Δ_i cancel.
- Part 2 is a property of tuning and coupling, not of gain per se.
- The RQ is therefore answered by three questions:
  - **Stage 1:** is the orthogonality real, and is it beyond random geometry?
  - **Stage 2:** is e₁ the multiplicative mode β∘m, distinguishable from an additive (stimulus-invariant) mode?
  - **Stage 3:** does β∘m reproduce the measured alignment, and is the cancellation systematic, incidental, or shaped by the β–tuning relationship?

## 2. Identifiability with our data

1. **Finite-trial bias.**
   - Δ̂ carries noise with covariance Σ_A/T_A + Σ_B/T_B. This noise is largest along e₁.
   - The naive cos²(ê₁, Δ̂) is therefore inflated by ≈ λ₁(1/T_A + 1/T_B)/‖Δ‖².
   - **Remedy:** an unbiased estimator (§3.1) with ê₁ and Δ̂ taken from independent trial halves.
2. **Precision.** The correction subtracts a large term, so single estimates are noisy. Inference is made at the mouse level after averaging over pairs, splits and neuron subsets.
3. **Multiplicative vs additive.**
   - The two models differ only in whether the dominant mode *rotates* with the stimulus pair: β∘m_p versus a fixed a.
   - Power depends on how much β∘m_p rotates between pairs. The predicted rotation ρ_rot is reported as a power diagnostic.
4. **Coupling estimate β̂.**
   - β̂ comes from regression on a gain read out from non-visual units (as in H1).
   - Attenuation scales all β̂ equally, so the direction is preserved.
   - Per-neuron sampling noise in β̂ biases the fit of the multiplicative model downward. This is conservative.
5. **Circularity and leakage.** No quantity is estimated from the trials on which it is evaluated:
   - β̂ and the additive loading come from the 2 *other* directions;
   - means come from one half of the test trials, and covariances and e₁ from the other half;
   - ê₁ and Δ̂ always come from different halves.
6. **Space.** Rumyantsev measured orthogonality in a supervised 5-D PLS subspace; we measure it in the full neuron space. This difference is a stated limitation and is not reproduced.

**Results already seen before this pre-registration** (not blind):
- H1 (final report):
  - e₁ is aligned with the non-visual gain loading at |cos| 0.95 (split-half);
  - e₁ is aligned with the mean-rate direction at 0.76;
  - e₁ holds 38% of noise variance.
- `noise_modes.py` (v1, same-trial, no bias correction, 0–1.11 s, all separations pooled):
  - mean |cos(ê₁, Δ̂)| ≈ 0.30–0.38;
  - e₁ holds 0.1–1% of d′².
- These numbers are biased upward (§2.1) and are not used as evidence.

## 3. Design (fixed)

**Data.**
- 8 mice:
  - development: M1 766640955, M2 767871931;
  - validation: M3 768515987, M4 771160300, M5 771990200, M6 774875821, M7 778240327, M8 778998620.
- Stimuli: drifting_gratings_75_repeats, contrast 0.8, 4 directions (0°, 45°, 90°, 135°), 75 trials each.
- **Pairs:** all 6 pairs, ordered so that Δ = μ_lower − μ_higher. There are three 45° pairs, two 90° pairs and one 135° pair.
  - **Stage 1 primary:** the 45° pairs. This is the final-report convention and the closest to Rumyantsev's 60°. The 90° and 135° pairs are secondary.
  - **Stages 2–3 primary:** all 6 pairs. The model tests need varied geometry. The 45° subset is also reported.
  - Every pair p has exactly one complementary pair q, made of the other two directions and sharing no stimulus with p.
- **Window:** 0–2 s is primary; 0–1.11 s is secondary and used for Stage 1 only.
- **Units:** Allen QC with mean rate ≥ 0.5 Hz in the window.
- **Populations:**
  - **CTX**, pooled visual cortex: 10 random subsets of n = 100 units;
  - **VISp**: 10 random subsets of n = 40 units.
  - These are the H1 settings. A mouse with fewer units than n is excluded for that population.
- **Gain reference (Stages 2–3):** non-visual units (not cortex, LGd or LP), as in H1.
- **Splits:** for each subset, 10 random half-splits of each pair's trials, stratified by stimulus. Every split is used in both directions.
- **Seeds:** fixed.

**Protocol.**
- The code is written and debugged on M1–M2 only.
- Its SHA-256 is then frozen and it is run once on M3–M8.
- Any change made after M1–M2 results were seen is documented.
- Statistics are reported for all 8 mice and for the validation 6 alone.

### 3.1 Estimator used throughout

For a unit vector u that was computed without the Δ-half Q (with T_A, T_B trials):

  ĉ²(u) = [ (uᵀΔ̂)² − s²_A(u)/T_A − s²_B(u)/T_B ] / [ ‖Δ̂‖² − Σ_i (s²_A,i/T_A + s²_B,i/T_B) ]

- s²_s(u) is the sample variance (ddof = 1) of uᵀx over Q's trials of stimulus s.
- The numerator and denominator are each unbiased for (uᵀΔ)² and ‖Δ‖².
- **Alignment index:** A(u) = n · ĉ²(u). Random geometry gives A = 1.
- **Signed version** (Stage 3): s(u) = uᵀΔ̂ / ‖Δ‖_unb. This is linear in Δ̂, so it needs no correction.
- **Sign convention:** e₁ and model modes are oriented so that Σ_i u_i > 0.

## 4. Stage 1 — the geometric observation

**Quantities**, per pair and split direction (e₁ from half P, Δ̂ from half Q, then swapped):
- **Primary:** A₁ = A(ê₁), where ê₁ is the top eigenvector of the pair's pooled within-stimulus covariance in P.
- Per mouse, A₁ is the mean over pairs, splits and subsets. Per mouse, also the angle θ₁ = arccos √max(mean ĉ², 0).
- **Nulls and references** (same estimator):
  - A(random unit vectors): 20 per evaluation, expected 1. This doubles as an estimator check.
  - A(ê_k) for k = 2…10: the within-spectrum comparison, i.e. Rumyantsev's "least aligned" claim.
  - A_noise = n · λ̂₁ / tr Σ̂: the alignment a signal would have if it were distributed like the noise.
- **Quality check:** split-half reliability |cos(ê₁ᴾ, ê₁ᵠ)|.

**Decision rules** (each population separately):
- **S1-abs, the premise.** "Near-orthogonal" means the group median of per-mouse mean ĉ² ≤ 0.0625, i.e. |cos| ≤ 0.25 and θ ≥ 75.5°.
- **S1-rand,** relative to random geometry. Two-sided exact Wilcoxon signed-rank test of A₁ vs 1 across mice:
  - "more orthogonal than random": median A₁ ≤ 0.5 and p < 0.05;
  - "more aligned than random": median A₁ ≥ 2 and p < 0.05;
  - "consistent with random geometry": p ≥ 0.05 and the 95% bootstrap CI of the median lies within [0.5, 2];
  - "inconclusive": otherwise.
- **Secondary:**
  - A₁ < median(A₂…A₁₀), one-sided Wilcoxon (Rumyantsev's claim);
  - A₁ < A_noise, one-sided;
  - the same metrics for the 0–1.11 s window.
- **Replication:** a classification counts as replicated if the validation 6 give the same classification by effect size, with ≥ 5/6 mice on the same side of 1.
- **Continue** to Stage 2 if S1-abs holds. If not, the premise of the RQ is not reproduced: stop Stages 2–3 for that population and report.

## 5. Stage 2 — does the multiplicative model predict the held-out dominant mode?

**Setup**, for each held-out pair p = (A, B) and split:
- **Training:** the other 2 directions, i.e. the complementary pair q (all 150 of its trials).
  - ĝ comes from the non-visual reference, using leave-one-out condition means within the training trials.
  - β̂_i is a free least-squares fit of x − μ on (ĝ − 1)μ (`infolimit.coupling`).
  - The additive loading is â_i = Cov(x_i, ĝ | s) / Var(ĝ | s).
  - ê₁,train is the pooled within-stimulus top eigenvector of the training trials.
- **Test:**
  - half Q1 gives μ̂_A and μ̂_B;
  - half Q2 gives Ŝ (the pair-pooled covariance), λ̂₁ and ê₁(Q2);
  - then the halves are swapped.

**Models**, each giving one predicted unit direction û:

| | model | û |
|---|---|---|
| M0 | diagonal (floor) | axis of the unit with the largest training variance |
| M1 | additive gain | unit(â) |
| M2 | stimulus-invariant mode | ê₁,train |
| M3 | uniform multiplicative | top eigenvector of ½(μ̂_Aμ̂_Aᵀ + μ̂_Bμ̂_Bᵀ) |
| M4 | heterogeneous multiplicative | top eigenvector of ½(ĉ_Aĉ_Aᵀ + ĉ_Bĉ_Bᵀ), with ĉ_s = β̂∘μ̂_s |
| M4-shuf | control | M4 with β̂ permuted across units (20 permutations) |
| ceiling | — | ê₁(Q1), the data-driven mode of the same stimuli from independent trials |

**Metrics.**
- **Primary:** held-out variance captured, V(û) = ûᵀŜû / λ̂₁(Ŝ). Normalised version: V_norm = V(M4) / V(ceiling).
- **Stimulus specificity (multiplicative vs additive):**
  - ΔV_spec = V(û_p; Ŝ_p) − V(û_q; Ŝ_p), where q is the complementary pair of p and û_q is M4's prediction for q (random half of q's trials).
  - Predicted rotation: ρ_rot = 1 − cos²(û_p, û_q).
  - Rotation fidelity per mouse: F = mean ΔV_spec / mean ρ_rot.
  - What F means: 1 = the mode rotates as fully as M4 predicts; 0 = no rotation, i.e. additive or invariant. Any stimulus-invariant mode gives E[ΔV_spec] ≈ 0.
- **Secondary:**
  - cos²(û, ê₁(Q2)), against the ceiling cos²(ê₁(Q1), ê₁(Q2));
  - off-diagonal covariance similarity: the uncentred cosine between the off-diagonal elements of Ŝ and of the model's shared covariance (M1: ââᵀ; M2: ê₁ê₁ᵀ; M3: ½Σμ̂μ̂ᵀ; M4: ½Σĉĉᵀ), against the noise ceiling sim(Ŝ_Q1, Ŝ_Q2).

**Decision rules** (each population; Wilcoxon signed-rank across mice, exact):
- **(a) Capture:** median V_norm ≥ 0.90.
- **(b) Stimulus dependence:** ΔV_spec > 0, one-sided p < 0.05, in ≥ 6/8 mice.
- **(c) Practical size:** median F ≥ 0.5.
- **(d), secondary:** V(M4) > V(M1) and V(M4) > V(M2), one-sided.
- **(e), secondary:** V(M4) > V(M3) (heterogeneous vs uniform) and V(M4) > V(M4-shuf).
- **Power diagnostic:** if median ρ_rot < 0.02, (b) and (c) are underpowered, and the result is inconclusive by measurement limitation.

**Verdict.**
- **Supported:** (a), (b) and (c).
- **Partially supported:** (a) and (b) without (c), i.e. a mixed multiplicative + additive structure.
- **Not supported:** (a) fails, or (b) fails with adequate power and the upper 95% bootstrap CI of F is < 0.25.
- **Inconclusive:** anything else.

**Continuation.**
- **Stop** Stage 3 if (a) fails (median V_norm < 0.80), or if there is credible evidence against stimulus dependence (upper CI of F < 0.25).
- If (b) is underpowered, continue with the caveat that "multiplicative vs additive" is not identified.

## 6. Stage 3 — origin of the orthogonality

**Inputs, all cross-fitted.**
- β̂ comes from the 2 training directions of the complementary pair (as in Stage 2).
- w = β̂∘m̂, with contributions u_i = β̂_i m̂_i Δ̂_i.
- m̂ and Δ̂ come from opposite halves.
- **Observed alignment:** s_obs = ê₁(Q1)ᵀΔ̂(Q2) / ‖Δ‖_unb.
- **Model alignment:** s_model = unit(w(m̂ from Q2))ᵀ Δ̂(Q1) / ‖Δ‖_unb.

  This construction means the two share no Δ̂ noise.

**3a. Does the gain mode reproduce the measured alignment?**
- **Quantities:**
  - per mouse, Pearson r between s_model and s_obs across the 6 pairs (split-averaged);
  - secondary: the pooled slope of s_obs on s_model over all mouse × pair points, with a mouse-level bootstrap CI;
  - A_model = A(unit(w)) and A_unif = A(unit(m̂)), compared with A₁ from Stage 1.
- **Criterion:**
  - r > 0 in ≥ 6/8 mice, one-sided Wilcoxon on Fisher-z, p < 0.05;
  - and the median |ln(A_model / A₁)| ≤ ln 2.
- **Reliability diagnostic:** the split-half r of s_obs across pairs. If its median is < 0.3, 3a is underpowered.

**3b. Systematic vs incidental cancellation (sign-randomisation null).**
- **Statistic:** Z = mean_p T / mean_p G.
  - T is the unbiased estimate of (wᵀΔ)², by the §3.1 correction with u = w.
  - G = Σ_i w_i² (Δ̂_i² − v̂_A,i/T_A − v̂_B,i/T_B) is unbiased for Σ_i w_i²Δ_i².
  - Under independent random signs of the contributions, E = 1 exactly. Equivalently, T/G is the squared net contribution relative to the random-sign expectation.
- **Check:** an empirical sign-flip null, flipping signs per unit in the Δ-half (100 flips).
- **Classification** (two-sided Wilcoxon of Z vs 1):
  - systematic over-cancellation: median Z ≤ 0.5 and p < 0.05;
  - systematic imbalance: median Z ≥ 2 and p < 0.05;
  - incidental: the CI lies within [0.5, 2] and p ≥ 0.05;
  - otherwise inconclusive.
- **Descriptive:** the net-to-gross ratio |Σu| / Σ|u|, and the shares of Σ|u| from A-preferring and B-preferring units.

**3c. Does the β–tuning relationship shape the alignment?**
- **Statistic:** R_β = mean A_model / mean A_shuf (per mouse), where A_shuf uses β̂ permuted across units (200 permutations per evaluation, with m̂ and Δ̂ fixed).
- **Also reported:**
  - A_unif (β ≡ 1);
  - the decomposition N = β̄[N_unif + N_het];
  - the Spearman correlation between β̂_i and the unit's preference index m_iΔ_i / (m_i²).
- **Classification:**
  - β–tuning relationship *promotes* orthogonality: median R_β ≤ 0.75 and two-sided Wilcoxon of (A_model − A_shuf) p < 0.05;
  - *promotes alignment*: median R_β ≥ 1.33 and p < 0.05;
  - otherwise no detectable contribution.

## 7. Overall answer (pre-specified logic)

- **"Yes, the gain structure explains the orthogonality"** requires all of:
  - S1-abs holds;
  - Stage 2 is supported, or at least meets (a) and (b);
  - 3a is met.
- **The *kind* of explanation** is then given by 3b and 3c:
  - **incidental + no β contribution:** orthogonality is the generic high-dimensional outcome of a positive, rate-weighted gain mode facing a mixed-sign contrast vector;
  - **systematic over-cancellation:** balanced population response energy across stimuli;
  - **R_β ≠ 1:** a β–tuning relationship.
- **"No"** if Stage 2 (a) fails, or 3a fails with adequate power.
- **"Inconclusive"** otherwise, with the reason classified as one of:
  - power (trials or units);
  - measurement (gain reference, β̂ noise);
  - genuine contradictory evidence.

## 8. Statistics and reporting

- **Unit of replication:** the mouse.
- **Tests:** exact Wilcoxon signed-rank, with 95% bootstrap CIs of the median over mice (10 000 resamples).
- **Primary tests:**
  - S1-rand;
  - Stage 2 (b);
  - Stage 3a, 3b and 3c.
- **Multiplicity:** Holm adjustment across the two populations is reported alongside uncorrected p for each primary test. Secondary metrics are descriptive.
- **Exploratory analyses:** anything not listed here is labelled [EXP].
- **Diagnostics allowed if a stage is inconclusive** (pre-declared):
  - complement-cortex gain reference;
  - single-unit affine test: across the 8 directions, the split-half slope and intercept of the gain loading versus the mean rate;
  - more neuron subsets.

---

## Correction made before any analysis was run

- **What changed.** The first draft of this file assumed 8 directions and 8 adjacent 45° pairs.
- **Why.** The cached stimulus table (`src/orth_cache.py`) has 4 directions (0°, 45°, 90°, 135°) with 75 trials each at contrast 0.8. The H1–H3 analyses used the same table.
- **Updated design:**
  - Pairs: 6 per mouse (three 45°, two 90°, one 135°).
  - Training set for β̂: the 2 complementary directions.
  - Specificity test: against the single complementary pair.
  - 3a correlation: over 6 pairs per mouse.
- **When.** The change was made before any alignment, covariance or coupling quantity had been computed.
- **Inclusion** (0–2 s, ≥ 0.5 Hz):
  - CTX: 188–391 units per mouse;
  - VISp: 50–96 units per mouse;
  - non-visual reference: 303–569 units per mouse.
  - All 8 mice qualify for both populations at n = 100 (CTX) and n = 40 (VISp).

## Correction after the first hash, before any real-data analysis (estimator aggregation)

- **Trigger.** The synthetic self-test (`python src/orthogonality.py selftest`, output in `results/orthogonality/selftest.txt`) was run before any real data. It showed that averaging the *per-evaluation* ratio ĉ² = num/den is biased downward.
- **Size of the bias:** at true A = 1, the estimate is 0.86 at realistic SNR (‖Δ‖² = 10× its sampling noise) and 0.25 at SNR 3.
- **Cause:** the large-λ₁ noise component enters both num and den.
- **Rule adopted.** Every alignment index A(u) is computed as a ratio of means:
  - first, A = n · Σ num / Σ den over the 20 split evaluations (10 splits × 2 directions) of each subset × pair;
  - then the mean over subsets and pairs (per mouse) is taken.
- **Validation of the rule:** this recovers the truth within one SE at both SNRs (A = 0.03 / 0.97 / 5.06 at SNR 10; −0.11 / 0.97 / 4.83 at SNR 3).
- **Scope of the change.** It replaces "mean of per-evaluation n · ĉ²" in §4 and §6. Z = mean T / mean G (§6, 3b) was already a ratio of means.
- **Unchanged:** all thresholds, nulls and tests.
