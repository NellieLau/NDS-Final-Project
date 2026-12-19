# Final research report: does heterogeneous gain coupling weaken the information limit set by shared variability?

**NDS final project (NYU, Fall 2026).** Scope frozen on 2026-12-13. This report closes the validation phase and precedes the 5-page paper and the 10-minute talk.

**Contents.** §0 Scope and evidence classes · §1 Critical evaluation of the question and hypotheses · §2 QDAFI framework · §3 H1 · §4 H2 · §5 H3 · §6 Overall saturation vs the gain ceiling · §7 Leakage, circularity and estimation bias · §8 Evidence table · §9 Statistical summary · §10 Limitations · §11 Conclusion: established vs not established · §12 Optional supplementary material · §13 Reproduction.

---

## 0. Scope, data and evidence classes

**Research question.**

> Does heterogeneity in neuronal gain coupling weaken the information-limiting effects of shared neural variability?

**Hypotheses** (frozen; not modified below).

| | statement |
|---|---|
| **H1** | The dominant noise mode is associated with brain-wide shared gain. |
| **H2** | Uniform multiplicative gain imposes a theoretical ceiling on linear discriminability. |
| **H3** | Heterogeneous gain coupling can weaken this ceiling effect. |

**Data** (course dataset only for every claim below).

- **Source:** Allen Brain Observatory Visual Coding – Neuropixels, 8 functional-connectivity sessions.
- **Stimulus:** `drifting_gratings_75_repeats`, contrast 0.8, 4 directions × 75 trials, 2 s. Pairs of directions 45° apart.
- **Units:** "Cortex" (CTX) is the 7 visual-cortical areas pooled; VISp is analysed separately.

**Mice as replicates.**

- Every across-mouse test is a one-sided Wilcoxon signed-rank test on per-mouse values.
- The smallest attainable p is 0.0039 with 8 mice and 0.0156 with 6 mice.
- Mouse labels are fixed in every new figure:

| label | session | cohort |
|---|---|---|
| M1 | 766640955 | pilot |
| M2 | 767871931 | pilot |
| M3 | 768515987 | validation |
| M4 | 771160300 | validation |
| M5 | 771990200 | validation |
| M6 | 774875821 | validation |
| M7 | 778240327 | validation |
| M8 | 778998620 | validation |

**Evidence classes.** Every result is tagged with one of these classes.

| class | definition | what the 6 validation mice mean for it |
|---|---|---|
| **[PRE]** pre-specified | Fixed in `reports/proposal_v1.md` before mice M3–M8 were processed: the noise-mode cosine with non-visual gain, the T5 φ test with the outside reference and b = 1, and the direct check d′² > 4/σ². | Genuine out-of-sample replication. |
| **[POST]** post hoc | Introduced in v2 after all 8 mice had been seen: the b-adjusted prediction, the complement reference as primary, n = 100 for R, the trial jackknife and the coupling-CV surrogate sweep. | The 6-mouse split is reported, but it is **not** independent validation. |
| **[VAL]** validation round | Defined in this round (2026-12-13) before being run, on data already seen: split-half H1, H2 exact checks and calibration, estimator comparison, leakage test and saturation analysis. | Confirmatory in design, not pre-registered. |
| **[EXP]** exploratory | Generated while aggregating: the surrogate-at-measured-CV comparison and across-mouse correlations. | Hypothesis-generating only. |

**Out of scope** (scope freeze):

- The κ law, spike thinning and the calcium (Rumyantsev 2020) comparison are optional supplementary material (§12) and were not developed further.
- No new hypotheses or frameworks were added.

---

## 1. Critical evaluation of the question and hypotheses

The three hypotheses form one argument: identify the shared variability (H1), derive what it does to information if it were uniform (H2), and test whether heterogeneity changes that (H3). The chain is coherent, but five points must be made explicit for it to be defensible. None of them changes a hypothesis; they fix how each one is tested.

1. **H1 alone does not imply any information limit.**
   - The dominant noise mode carries almost no information: in the validation mice, e₁ accounts for 0.04% of d′² (CTX, n = 100) [PRE].
   - The link from H1 to an information limit is mathematical, not empirical. A *multiplicative* gain contains an exact differential-correlation term ¼ΔΔᵀ (T1, §4).
   - So H1 identifies *which* shared variability is studied. The information-limiting part is the small, stimulus-dependent component of that gain, not the dominant mode itself.
   - H1 therefore must test multiplicativity (loading ∝ rate), not only alignment.
2. **H2 is a theorem, not an empirical hypothesis.**
   - It can be verified (proof plus numerical check) and its assumptions can be listed, but data cannot "support" it.
   - Its empirical content is the question whether cortex satisfies its assumptions. That question is the test of H3 (R > 1 rejects them).
3. **H3 ("can weaken") is an existence claim.** Theory alone settles "can". To give it empirical content, it is operationalized as three predictions, tested separately:
   - **P3a** (controlled): at fixed gain variance, increasing coupling heterogeneity monotonically raises R and lowers φ.
   - **P3b** (real data): cortex is not in the ceiling regime (R > 1 and φ < 1), and it departs from its own uniform-gain surrogate.
   - **P3c** (attribution): the measured coupling heterogeneity is large enough to explain the departure.
   - P3b alone is **not specific**. Any departure from "uniform multiplicative gain of the measured size", for example an additive admixture, also gives R > 1 (§4.6).
4. **The research question is narrower than "shared variability".** Only the information limit *generated by the gain* is tested (the b²σ_g²/4 term). Other information-limiting correlations (Moreno-Bote et al. 2014) are not tested. The answer applies to the gain component only.
5. **"Information saturation" and "the gain ceiling" are different claims.**
   - *Overall saturation:* 1/d′²(n) → ε_real > 0 from any source.
   - *Gain ceiling:* 1/d′²(n) ≥ b²σ_g²/4 at **every** n, a specific floor with a known value.
   - A population can saturate without hitting the gain ceiling, and vice versa within the recorded n. They are tested separately (§6).

**Verdict on coherence.** The hypotheses are coherent and defensible with three conditions:

- H1 includes the multiplicative signature.
- H2 is treated as a verified theorem whose assumptions are tested through H3.
- H3 is split into P3a–P3c, with P3c the only part that attributes the real-data effect to heterogeneity specifically.

---

## 2. QDAFI framework

| | content |
|---|---|
| **Q** | Rumyantsev et al. (2020) found that linear information in mouse V1 saturates and that the largest noise mode is "harmless", without identifying that mode. If the shared variability is a multiplicative gain, it carries an exact information-limiting term that would impose a hard ceiling d′² ≤ 4/(b²σ_g²) if every neuron coupled to it equally. **Does heterogeneous gain coupling weaken this information limit in mouse visual cortex?** |
| **D** | Course dataset: Allen Visual Coding – Neuropixels, 8 functional-connectivity mice (2 pilot, 6 validation). Drifting gratings at contrast 0.8, 75 trials per direction, spike counts in 0–2 s (main) and 0–1.11 s (Rumyantsev's window). 188–391 cortical units per mouse (≥ 0.5–1 Hz, QC-passed). The gain is read out from 303–569 non-visual units (H1), or from the cortical units not being decoded (the "complement", H3). |
| **A** | (i) Noise PCA (eigendecomposition of within-condition covariance) and gain-loading regression on independent trial halves. (ii) The uniform-gain theorem (T1–T3), verified exactly and checked against a known ground truth. (iii) Linear decoding: bias-corrected linear Fisher information, plus a cross-validated Ledoit–Wolf decoder as a lower bound. (iv) Direct ceiling statistic R = d′²σ_g²/4 with a trial jackknife. (v) Gain-attributable intercept φ. (vi) Real-noise surrogates with injected uniform or heterogeneous gain at matched σ_g². (vii) Across-mouse Wilcoxon tests. |
| **F** | **H1:** the top noise eigenvector aligns with the gain loading measured on *other trials* (\|cos\| 0.95 vs null 0.49, 8/8 mice). **H2:** the ceiling holds exactly (max R = 0.987 in 3,000 random instances) and breaks once coupling is heterogeneous. **H3:** cortical d′² exceeds the uniform-gain ceiling (R median 1.46, 7/8 mice), the uniform-gain surrogate of the same recording never does (max 0.85), and heterogeneity injected at matched σ_g² reproduces the effect. |
| **I** | Gain does limit information, but it costs information in proportion (a "tax", 22–39% at n = 120) instead of capping it. Uniform coupling is rejected; heterogeneity at the measured level is *sufficient* to explain the group-level departure, but it is not shown to be the per-mouse cause. Next experiment: perturb or select coupling heterogeneity (cell-type-specific or state-dependent coupling) and test the predicted change in R. |

---

## 3. H1 — the dominant noise mode is associated with brain-wide shared gain

### 3.1 Theoretical rationale and assumptions

- **Model:** r_i = μ_i(s)(1 + β_iη) + ε_i (notation in `docs/derivations.md` §0).
- **Within-condition covariance, pooled over conditions:**

  Σ_w = Σ₀ + σ_g² · (1/S) Σ_s (β∘μ_s)(β∘μ_s)ᵀ = Σ₀ + σ_g² [ (β∘m̄)(β∘m̄)ᵀ + tuning-modulation terms ].

- **Why a top-eigenvector signature is expected:** when σ_g²‖β∘m̄‖² exceeds the largest eigenvalue of the remaining terms, the top noise eigenvector e₁ tends to β∘m̄.
- **Assumptions:**
  - a scalar trial gain η, shared brain-wide;
  - η independent of private noise given the stimulus;
  - the gain can be read out from neurons that are not decoded (non-visual areas). This is what makes the claim "brain-wide".

### 3.2 Mathematical prediction

- **Gain loading.** It is estimated by regression on the measured gain:

  c = Cov(r, ĝ | s) / Var(ĝ | s) ∝ β∘m̄

  (attenuated by Var δ/(σ_g² + Var δ) in amplitude, not in direction).
- **Prediction 1:** |cos(e₁, c)| ≈ 1.
- **Prediction 2 (multiplicative signature):** cᵢ ∝ βᵢm̄ᵢ, so loadings are mostly positive and rank-correlate with firing rate. An additive shared mode predicts no rate dependence.
- **Discriminating corollary:** under *uniform* coupling c ∝ m̄, so |cos(e₁, c)| = |cos(e₁, m̄)|. A gap |cos(e₁, c)| > |cos(e₁, m̄)| means the noise mode follows β∘m̄, not m̄.

### 3.3 Experimental design ([VAL], `src/h_validation.py` part A)

- **Independent halves.** Trials are split into two halves, stratified by direction; 10 random splits × 5 random neuron subsets. Populations: CTX n = 100, VISp n = 40.
- **Within each half separately:**
  - residuals and e₁ are computed from that half only;
  - ĝ comes from non-visual units only, with leave-one-out condition means computed inside the half;
  - the loading c is estimated in that half.
- **Independent alignment.** |cos(e₁ᴬ, cᴮ)| and |cos(e₁ᴮ, cᴬ)|, averaged. e₁ and c share no trials, and ĝ shares no neurons with e₁.
- **Null and alternative.**
  - Null: ĝ permuted across trials within condition. This null is not ≈ 0, because a random projection of anisotropic residuals already leans toward e₁.
  - Alternative direction: the mean response m̄.
- **Further metrics:** split-half reliabilities, held-out variance captured, and Spearman ρ(loading, rate).
- **Windows:** 0–2 s and 0–1.11 s.
- **[PRE] replication:** the v1 full-data cosine test (`noise_modes.py`) on the 6 validation mice.

### 3.4 Quantitative metrics and criteria (fixed before aggregation)

H1 is **supported** if, in CTX:

1. cross-alignment exceeds the permuted null in ≥ 7/8 mice with Wilcoxon p < 0.05;
2. it also exceeds the mean-direction alignment;
3. the held-out variance captured by cᴬ is ≥ 0.9 of that captured by e₁ᴬ (median);
4. ρ(loading, rate) > 0 across mice (p < 0.05).

The same criteria are applied to the 6 validation mice alone, and to VISp as a secondary population.

### 3.5 Empirical results (Fig. F1; `results/final/h1_group.csv`, `h1_splithalf_per_mouse.csv`)

| population, window | cohort | \|cos(e₁, c_other)\| | null | mean-dir. | gain > null | gain > mean-dir. | held-out var. ratio | ρ(loading, rate) |
|---|---|---|---|---|---|---|---|---|
| CTX, 0–2 s | all 8 | **0.947** | 0.494 | 0.757 | 8/8, p = 0.0039 | 8/8, p = 0.0039 | 0.970 (min 0.74) | 0.60, 8/8 > 0, p = 0.0039 |
| CTX, 0–2 s | validation 6 | 0.937 | 0.502 | 0.757 | 6/6, p = 0.0156 | 6/6, p = 0.0156 | 0.974 | 0.63, 6/6, p = 0.0156 |
| CTX, 0–1.11 s | all 8 | 0.951 | 0.454 | 0.790 | 8/8, p = 0.0039 | 8/8, p = 0.0039 | 0.967 | 0.62, 8/8 |
| CTX, 0–1.11 s | validation 6 | 0.951 | 0.471 | 0.785 | 6/6, p = 0.0156 | 6/6, p = 0.0156 | 0.967 | 0.63, 6/6 |
| VISp, 0–2 s | all 8 | 0.947 | 0.496 | 0.782 | 7/8, p = 0.0078 | 6/8, p = 0.074 | 0.970 | 0.62, 8/8 |
| VISp, 0–2 s | validation 6 | 0.947 | 0.486 | 0.782 | 5/6, p = 0.031 | 5/6, p = 0.156 | 0.970 | 0.66, 6/6 |

**Split-half quality and noise spectrum (CTX, 0–2 s).**

- Split-half reliabilities: e₁ 0.976, c 0.979.
- e₁ holds 38% of noise variance; λ₁/λ₂ = 3.4.
- 79% of loadings are positive.

**Weaker mice.** CTX alignment is lowest in M8 (0.68) and M7 (0.84). The one VISp failure is M7 (0.32 vs null 0.50). M7 also has the weakest gain in the dataset (σ_g² = 0.013, vs 0.034–0.082 in the others).

**[PRE] replication on the 6 validation mice** (full-data cosine, non-visual gain):

| population | cos(e₁, gain) | null | mice | p |
|---|---|---|---|---|
| CTX, n = 100 | 0.974 | 0.500 | 6/6 | 0.0156 |
| VISp, n = 40 | 0.978 | 0.473 | 6/6 | 0.0156 |

In these mice:

- e₁ holds 0.04% of d′²;
- the gain explains 34% of noise variance;
- r(ĝ, running speed) = 0.82.

![F1](../figures/final/F1_h1_splithalf.png)

*F1. Alignment between the top noise eigenvector of one trial half and three candidate directions from the other half (CTX and VISp, 0–2 s). Hollow markers: pilot mice. Bars: medians.*

### 3.6 Verdict: **Supported**

- All four criteria are met in CTX, in all 8 mice and in the 6 validation mice alone, in both windows. The [PRE] test replicates 6/6.
- In VISp, three criteria are met. The alignment exceeds the mean-response direction in only 6/8 mice (p = 0.074), and one mouse fails.

### 3.7 Biological interpretation

- The largest shared fluctuation in visual cortex is a gain that is read out equally well from hippocampus, midbrain and non-visual thalamus, and that tracks locomotion (r = 0.82). It is a brain-wide state signal, not a local visual-circuit fluctuation.
- **Multiplicative.** Its loadings scale with firing rate (ρ = 0.60; 79% positive), as a gain should.
- **Not uniform.** The noise mode is better described by the measured loadings β∘m̄ (|cos| 0.95) than by the mean-rate direction m̄ (0.76). In the median mouse this implies an angle of at least ≈ 22° between c and m̄ (cos(c, m̄) ≲ 0.93), whereas uniform coupling predicts cos(c, m̄) ≈ 1, up to the 0.98 reliability of c. This is the first, indirect sign of heterogeneous coupling. The interpretation is added in this report; the measurement was in the design.
- This mode is Rumyantsev's "harmless" large mode. It is harmless in the sense that e₁ carries ≈ 0% of d′². Whether its gain nonetheless limits information is the subject of H2/H3.

---

## 4. H2 — uniform multiplicative gain imposes a theoretical ceiling

### 4.1 Theoretical rationale and assumptions

Full derivations: `docs/derivations.md` §T1–T3. Notation: Δ = μ_A − μ_B, m = ½(μ_A + μ_B), Σ = ½(Σ_A + Σ_B), d′² = ΔᵀΣ⁻¹Δ.

**T1 (identity).**

½(μ_Aμ_Aᵀ + μ_Bμ_Bᵀ) = mmᵀ + ¼ΔΔᵀ.

So, with uniform coupling b,

Σ = Σ₀ + b²σ_g²(mmᵀ + ¼ΔΔᵀ).

A multiplicative gain therefore contains an exact differential correlation along Δ, of strength b²σ_g²/4.

**T2 (closed form).** Let J = Δᵀ(Σ₀ + b²σ_g²mmᵀ)⁻¹Δ. Sherman–Morrison gives

**1/d′² = 1/J + b²σ_g²/4.**

**T3 (ceiling, any readout, any n).** For any weights w, let a = wᵀμ_A and c = wᵀμ_B. Then

wᵀΣw ≥ b²σ_g² · ½(a² + c²) and (a − c)² ≤ 2(a² + c²),

so

**d′²(w) ≤ 4/(b²σ_g²).**

**Assumptions required:**

- **(A1)** a multiplicative gain;
- **(A2)** uniform coupling β_i = b on the decoded neurons;
- **(A3)** a scalar gain with the same variance for both stimuli;
- **(A4)** gain independent of the remaining noise given the stimulus;
- **(A5)** Σ₀ positive semidefinite;
- **(A6)** a linear readout evaluated with Σ = ½(Σ_A + Σ_B).

**Not required:** Gaussian noise, independent private noise, the absence of other information-limiting correlations, or n → ∞.

### 4.2 Mathematical prediction

- Under A1–A6, **R(n) = d′²(n) b²σ_g²/4 ≤ 1 at every n and for every linear decoder.**
- R > 1 therefore falsifies A1–A6 for that population, without any extrapolation in n.
- R ≤ 1 is uninformative: the population may simply be too small to reach the ceiling.
- If A2 fails, the differential term becomes ¼(β∘Δ)(β∘Δ)ᵀ, which is no longer parallel to Δ. The bound disappears (§5.2).

### 4.3 Experimental design ([VAL], `src/h2_theory_validation.py`)

**(a) Exact verification.**

- 3,000 random instances with n = 2–299.
- Arbitrary PSD Σ₀ (random low-rank plus diagonal), with explicit information-limiting correlations εΔΔᵀ added in half of them.
- Random positive tuning; b ∈ [0.3, 2]; σ_g² ∈ [0.005, 0.2].
- Checks: T1 and T2 to machine precision; T3 for the optimal decoder and for 20 random decoders per instance.

**(b) Which assumption carries the ceiling.** The same instances (n ≥ 150) with A2 or A1 replaced:

- heterogeneous coupling, CV 1.5, same mean;
- additive shared noise with the same variance;
- no shared noise.

**(c) Estimators with known truth.**

- **Generative model:** doubly stochastic Poisson counts (Poisson × gamma private noise), gain g ~ Gamma(mean 1, variance σ_g² = 0.035), T = 75 trials per stimulus, n = 100 decoded neurons plus 300 reference neurons.
- **Exact truth:** the true mean and covariance are computed by exact quadrature over the gain (20,000 nodes).
- **Two arms:** uniform coupling, and heterogeneous CV 1.5.
- **Replicates:** 300 per arm.
- **Regime matching:** the parameters were chosen *before running the estimators* so that the true R matches the data regime (uniform-arm R ≈ 0.7, like the real-noise uniform surrogate).

**(d) Empirical check of the pipeline under uniform gain** ([POST], `src/ceiling_test.py`).

- Each recording's gain is divided out and a uniform gain is re-injected, keeping the real private and shared noise.
- By T3 this surrogate must give R ≤ 1, whatever else is in Σ₀.

### 4.4 Quantitative metrics and criteria

The theorem is **verified** if all of the following hold:

- T1 and T2 relative errors < 10⁻¹⁰;
- max R ≤ 1 over all instances and all decoders;
- under uniform gain, the estimators produce R > 1 rarely (false-positive rate ≤ 5% per single estimate);
- the real-noise uniform surrogates give R < 1 in every mouse.

### 4.5 Empirical results (Fig. F2; `results/validation/h2_theory_validation.txt`)

**(a) Exact verification.**

| check | result |
|---|---|
| T1 identity, max relative error | 4.3 × 10⁻¹⁶ |
| T2 closed form, max relative error | 2.2 × 10⁻¹⁵ |
| T3, optimal decoder, max R over 3,000 instances | **0.987** (≤ 1) |
| T3, random decoders, max R | 0.764 |

**(b) Assumptions** (1,527 instances with n ≥ 150).

| condition | fraction with R > 1 | median R |
|---|---|---|
| uniform multiplicative gain | **0.000** | 0.61 |
| heterogeneous coupling, CV 1.5 | 0.547 | 1.24 |
| additive shared noise | 0.616 | 1.65 |
| no shared noise | 0.617 | 1.65 |

**(c) Calibration with known truth** (n = 100, T = 75; 300 replicates).

| arm | true d′² | true R | bias-corrected d′²: mean/true (SD) | cross-validated d′²: mean/true (SD) | σ̂_g²: mean/true | single estimates with R̂ > 1: bias-corrected | single estimates with R̂ > 1: cross-validated |
|---|---|---|---|---|---|---|---|
| uniform | 79.4 | 0.695 | 0.976 (0.20) | **0.628** (0.12) | 1.020 | **2.3%** | 0.0% |
| heterogeneous CV 1.5 | 149.6 | 1.309 | 1.006 (0.23) | 0.629 (0.12) | 1.031 | **88.3%** | 20.3% |

**(d) Real-noise uniform-gain surrogates** (CTX, n = 100, 0–2 s):

- R < 1 in **8/8 mice** (median 0.73, max 0.85; jackknife CI below 1 in 7/8).
- Also R < 1 in 8/8 at 0–1.11 s and at n = 120 (max 0.89).

![F2](../figures/final/F2_h2_theory.png)

*F2. (a) Exact R over 3,000 random populations: uniform multiplicative gain never exceeds 1, while heterogeneous or additive shared noise does. (b) Estimators against known truth: bias-corrected estimates centre on the truth; cross-validated estimates sit about 37% below it.*

### 4.6 Verdict: **Supported (verified as a theorem; assumptions identified)**

- The ceiling holds exactly for every linear readout at every n, under A1–A6 only.
- The estimators respect it under uniform gain: a 2.3% single-estimate false-positive rate, and 0/8 real-noise surrogates exceed it.

**What H2 cannot say.** It says nothing on its own about cortex. Whether cortex satisfies A2 is tested in H3.

**Specificity caveat (from b).** R > 1 is produced by *any* violation of "uniform multiplicative gain of the measured size":

- heterogeneous coupling;
- a shared fluctuation that is partly additive (stimulus-independent);
- no gain at all.

### 4.7 Biological interpretation

- The ceiling does not come from the gain being the largest noise source. It comes from the gain's covariance **depending on the stimulus**, through the ¼ΔΔᵀ term.
- A shared fluctuation of the same size that does not scale with the tuning curve (additive) is as harmless as no shared noise at all (median R 1.65 vs 1.65).
- So a neuron population that gain-modulated all its members identically would have a hard, state-dependent bound on discriminability: 4/σ_g² ≈ 100 for σ_g² = 0.04, which is reached at ≈ 70 cortical neurons in these recordings.

---

## 5. H3 — heterogeneous gain coupling can weaken this ceiling

### 5.1 Theoretical rationale and assumptions

- With coupling βᵢ, T1 applied to β∘μ_s gives

  Σ = Σ₀ + σ_g²[(β∘m)(β∘m)ᵀ + ¼(β∘Δ)(β∘Δ)ᵀ].

- The information-limiting term now points along β∘Δ, not Δ. A decoder can partly avoid it.
- **Exact result** (Sherman–Morrison, dropping the β∘m term):

  d′² = I₀ − (σ_g²/4)𝒜² / (1 + (σ_g²/4)𝒞),

  with I₀ = ΔᵀΣ₀⁻¹Δ, 𝒜 = ΔᵀΣ₀⁻¹(β∘Δ) and 𝒞 = (β∘Δ)ᵀΣ₀⁻¹(β∘Δ).

- **Consequences:**
  - d′² ≥ I₀(1 − ρ²), where ρ is the cosine between Δ and β∘Δ in the Σ₀⁻¹ metric.
  - d′² grows without bound whenever β∘Δ is not parallel to Δ (ρ < 1).
  - The gain then costs a *proportion* of information instead of capping it.

- **Assumptions:** A1, A3–A6 as in H2, with A2 replaced by a coupling vector β (mean b, coefficient of variation CV_β).

### 5.2 Mathematical predictions

- **P3a (controlled).** At fixed σ_g², R increases and φ decreases monotonically as CV_β grows. Here:
  - **φ** = ε₀/ε₀*;
  - **ε₀** is the fitted intercept of Δ_g(n) = 1/d′²_real − 1/d′²_gain-normalized = ε₀ + c/n;
  - **ε₀*** = ((2b − 1)σ_g² − Var δ)/4 is the uniform-coupling prediction (`docs/derivations.md` §T5);
  - φ ≈ 1 means a ceiling, φ ≈ 0 a proportional tax.
- **P3b (real data).** Cortex is not in the ceiling regime:
  - R > 1 at the largest testable n, against the H2 bound of 1;
  - real R exceeds that of the uniform-gain surrogate built from the same recording;
  - φ < 1.
- **P3c (attribution).** The measured CV_β, injected into the uniform-gain surrogate at matched σ_g², reproduces the real R and φ.

### 5.3 Experimental design

**P3a [POST]** (`src/surrogate_control.py`).

- Real-noise surrogate: X₀ = X/ĝ_all, then multiplied by (1 + βᵢη) with β = 1 + CV·z, normalized to mean 1.
- The same η, z, trials and neurons in every arm. Only CV changes: 0, 0.25, 0.5, 1.0 or 1.5.
- Analysed with the identical pipeline (complement and outside references, CTX, n ≤ 120).

**P3b [POST]** (`src/ceiling_test.py`, `src/h_validation.py` part B).

- Complement reference: σ_g² is estimated from the cortical units *not* decoded, so b = 1 by construction. Measured b_half = 0.91–1.11 across mice.
- 30 random subsets of 100 units (94 in M5, which has 188 cortical units); 45° pairs; 0–2 s (primary) and 0–1.11 s.
- Per-mouse 95% CI from a 10-fold trial jackknife, stratified by direction.
- The uniform-gain surrogate of each recording serves as the matched control.
- **Estimator comparison [VAL]:** the same subsets are analysed with the cross-validated Ledoit–Wolf decoder, a conservative lower bound.
- **φ** comes from the scaling runs (n = 20–120).

**P3c [EXP]** (`src/final_stats.py` §H3d).

- Each mouse's split-half, attenuation-corrected CV_β (complement reference, `src/complement_coupling.py`) is used to read the surrogate R and φ off its sweep (linear interpolation; clipped at CV = 1.5).
- These are compared with the real values.

### 5.4 Quantitative metrics and criteria

| prediction | criterion |
|---|---|
| **P3a** | R(CV 1.5) > R(CV 0) and φ(CV 1.5) < φ(CV 0) across mice (Wilcoxon p < 0.05); monotone trend in most mice. |
| **P3b, primary** | log R > 0 across mice (Wilcoxon p < 0.05) at n = 100, 0–2 s. |
| **P3b, secondary** | Per-mouse jackknife CI above 1; real > surrogate (paired Wilcoxon); φ < 1 (ε₀ upper CI < ε₀*). |
| **P3c** | No systematic difference between real and surrogate-at-measured-CV (two-sided), **and** a positive across-mouse association between surrogate-predicted and real R. |

### 5.5 Empirical results

**P3a — controlled heterogeneity** (complement reference; Fig. F3b–c; `results/final/h3_surrogate_sweep_per_mouse.csv`).

| injected CV_β | 0 | 0.25 | 0.5 | 1.0 | 1.5 |
|---|---|---|---|---|---|
| R, median of 8 mice | 0.75 | 0.87 | 1.15 | 1.60 | 1.80 |
| φ, median of 8 mice | 0.82 | 0.67 | 0.45 | 0.19 | 0.10 |

- **CV 1.5 vs CV 0, all 8 mice:** R is higher (p = 0.0039) and φ is lower (p = 0.0039).
- **Validation 6:** both p = 0.0156.
- **Monotonicity:**
  - φ decreases strictly monotonically in **8/8 mice**.
  - R increases strictly monotonically in 5/8 mice. In the other 3 it plateaus or dips slightly between CV 1.0 and 1.5.
  - In M5 (n_max = 80) R barely moves (0.69 → 0.78), consistent with the smaller population.
- **Outside reference:** the same pattern (R 0.55 → 1.25; φ 1.03 → 0.06; p = 0.0039 and 0.0156).

**P3b — real data vs the uniform ceiling** (Fig. F3a and `figures/fig3_ceiling_test.png`; `results/final/h3_ceiling_group.csv`, `h3_estimators_per_mouse.csv`).

| test | cohort | real R, median [bootstrap CI] | real R > 1 (jackknife CI > 1) | p (log R > 0) | uniform surrogate, median (max) | real > surrogate |
|---|---|---|---|---|---|---|
| **CTX, n = 100, 0–2 s (primary)** | all 8 | **1.46** [1.20, 1.93] | 7/8 (6/8) | **0.027** | 0.73 (0.85) | 7/8, p = 0.0078 |
| | validation 6 | 1.49 [0.95, 2.33] | 5/6 (5/6) | **0.078** | 0.73 (0.85) | 5/6, p = 0.031 |
| CTX, n = 120, 0–2 s | all 8 | 1.80 | 7/8 (5/8) | 0.012 | 0.73 (0.89) | 8/8, p = 0.0039 |
| | validation 6 | 1.60 | 5/6 (4/6) | 0.047 | 0.73 (0.89) | 6/6, p = 0.0156 |
| CTX, n = 100, 0–1.11 s | all 8 | 1.28 | 6/8 (3/8) | **0.074** | 0.69 (0.74) | 8/8, p = 0.0039 |
| | validation 6 | 1.32 | 4/6 (3/6) | 0.156 | 0.69 | 6/6, p = 0.0156 |
| VISp, n ≈ 35, 0–2 s | all 8 | 0.64 | 1/8 | 0.99 | 0.61 | 3/8, p = 0.37 |

Note on the n = 120 rows: M5 is capped at n = 94, so its n = 120 values equal its n = 100 values.

**Estimator comparison** (CTX, n = 100, 0–2 s; the same 30 subsets).

| estimator | cohort | real R, median | real R > 1 | surrogate R, median (max) | real / surrogate | real > surrogate |
|---|---|---|---|---|---|---|
| bias-corrected | all 8 | 1.46 | 7/8, p = 0.027 | 0.73 (0.84) | 2.00 | 7/8, p = 0.0078 |
| cross-validated (lower bound) | all 8 | 0.82 | 3/8 (M3 1.005, M6 1.48, M8 1.11), p = 0.90 | 0.52 (0.59) | 1.63 | 7/8, p = 0.012 |
| bias-corrected | validation 6 | 1.50 | 5/6, p = 0.078 | 0.73 | 2.12 | 5/6, p = 0.031 |
| cross-validated | validation 6 | 0.87 | 3/6, p = 0.78 | 0.52 | 1.73 | 5/6, p = 0.047 |

- **Size of the cross-validated shortfall.** In real data the cross-validated / bias-corrected d′² ratio is 0.56 (range 0.52–0.60). The calibration with known truth gave 0.63 (§4.5c), consistent with the cross-validated estimate being a strong underestimate at n = 100, T = 75.
- **The one non-exceeding mouse is M7.** Real R = 0.71, equal to its surrogate (0.71). This mouse has the weakest gain (σ_g² = 0.013), so its ceiling 4/σ_g² ≈ 310 lies far above its measured d′² ≈ 220. The test is uninformative there, not contradicting (§4.2).

**φ, the gain-attributable intercept** (complement reference, 45°).

| cohort | φ, median [bootstrap CI] | ε₀ upper CI < ε₀* | p |
|---|---|---|---|
| all 8 | **0.14** [0.06, 0.22] | 8/8 | 0.0039 |
| validation 6 | 0.19 [0.07, 0.35] | 6/6 | 0.0156 |

- Other references (all 8 mice, b-adjusted [POST]): outside φ = 0.04, non-visual φ = 0.05.
- The information cost of the gain at n = 120 (1 − d′²_real/d′²_norm) is 39% (complement), 25% (outside) and 22% (non-visual).

**[PRE] tests on the 6 validation mice** (outside reference, b = 1 assumed; `results/final/prespecified_v1_validation_mice.csv`).

| criterion | CTX | VISp |
|---|---|---|
| ε₀ upper CI < σ_g²/4 | 6/6, p = 0.0156 | 6/6, p = 0.0156 |
| d′²(120) > 4/σ_g² | 6/6, p = 0.0156 (median 1.32) | 2/6 (n_max 50–80) |

Both pre-specified criteria assume b = 1. The attenuation-corrected outside-reference coupling is b < 1 in M4 (0.66) and M7 (0.23). After b-adjustment, d′²b²σ_g²/4 > 1 holds in 4/6 CTX mice (M4 ≈ 0.99, M7 ≈ 0.08). The complement reference, with b = 1 by construction, resolves this confound. That reference is [POST].

**P3c — is the measured heterogeneity enough?** [EXP] (Fig. F3b–c; `results/final/h3_real_vs_sweep_per_mouse.csv`).

| mouse | M1 | M2 | M3 | M4 | M5 | M6 | M7 | M8 |
|---|---|---|---|---|---|---|---|---|
| measured CV_β | 1.49 | 1.26 | 1.04 | 1.47 | 1.05 | 1.10 | 1.96 | 0.99 |
| real R (n_max) | 1.79 | 1.95 | 1.89 | 1.23 | 1.17 | 3.28 | 0.79 | 2.28 |
| surrogate R at measured CV | 1.85 | 2.53 | 1.93 | 1.91 | 0.78 | 1.40 | 1.74 | 1.21 |
| real φ | 0.11 | 0.06 | 0.19 | 0.22 | 0.18 | 0.07 | 0.49 | 0.06 |
| surrogate φ at measured CV | 0.01 | 0.11 | 0.15 | 0.11 | 0.32 | 0.19 | 0.19 | 0.37 |

- **Group level, close match.** R median 1.84 real vs 1.79 surrogate (two-sided p = 1.0); φ 0.14 vs 0.17 (p = 0.74). The uniform surrogate gives R 0.75.
- **Per mouse, no predictive relation.**
  - Real/surrogate ratio: 0.46–2.33.
  - Spearman ρ(surrogate R, real R) = +0.07 (p = 0.87), and the same for φ.
- **Across mice:**
  - Measured CV_β does **not** correlate positively with R: ρ = −0.55 (p = 0.16); with jackknife R, ρ = −0.69 (p = 0.058).
  - R tracks σ_g² instead (ρ = +0.86, p = 0.007), while d′² does not fall with σ_g² (ρ = −0.43, p = 0.29). In the ceiling regime d′² would fall as 1/σ_g².
  - With 8 mice these correlations are underpowered and confounded (σ_g², I₀ and CV all vary together).

![F3](../figures/final/F3_h3_heterogeneity.png)

*F3. (a) Ceiling statistic R for real data and for each recording's uniform-gain surrogate, with both estimators. Filled markers: validation mice. (b, c) Matched-σ_g² sweep of injected coupling heterogeneity (aqua: single mice and median), with each mouse's real value placed at its measured CV_β (blue).*

### 5.6 Verdict

| part | verdict | basis |
|---|---|---|
| **P3a** (controlled) | **Supported** | 8/8 mice, p = 0.0039; φ monotone in 8/8. Consistent with the exact theory (§4.5b). |
| **P3b** (real data) | **Supported in the primary analysis; replication on the validation mice alone is directional, not significant at α = 0.05 in the primary configuration** | All 8: R > 1, p = 0.027; real > surrogate p = 0.0078; φ = 0.14, p = 0.0039. Validation 6: 5/6 mice individually above 1 (jackknife), group p = 0.078 (n = 100) and 0.047 (n = 120); real > surrogate p = 0.031. Not significant at 0–1.11 s (p = 0.074). The cross-validated lower bound exceeds 1 in only 3/8 mice, but still separates real from surrogate (7/8, p = 0.012). |
| **P3c** (attribution) | **Inconclusive** | Group-level magnitudes match; per-mouse magnitudes are not predicted, and the across-mouse correlation is not in the predicted direction (exploratory, n = 8). |

**H3 overall: supported as a mechanism** (theory plus controlled manipulation), **with the real-data uniform ceiling rejected**. The claim that the *measured* heterogeneity is what breaks the ceiling in each animal is **not established**.

### 5.7 Biological interpretation

- In mouse visual cortex the brain-wide gain does not act as a hard cap on stimulus discriminability. Populations of 100–120 cortical neurons already carry ≈ 1.5–1.8× (median R) the most linear information any uniformly modulated population could carry.
- The gain still costs information (22–39% at n = 120, gain-normalized vs real), but as a proportional tax, not a ceiling.
- A biologically plausible reason is that neurons differ widely in how strongly they follow the state signal (CV_β ≈ 1–2; about 20% of neurons have negative loadings). The information-limiting covariance therefore points along β∘Δ rather than the signal direction, and a downstream linear reader can partly route around it.
- **What the data cannot yet separate:**
  - this heterogeneous multiplicative coupling, from
  - a partly additive state signal (§4.6), or
  - other structure in the shared fluctuations.

---

## 6. Overall information saturation vs the gain-specific ceiling

These are two different quantities, tested separately ([VAL], `src/final_stats.py` §S; Fig. F4). Setting: CTX, complement reference, 45° pairs, n = 20–120. 1/d′²(n) = ε + a/n is fitted per mouse with a bootstrap over 40 random subsets.

| quantity | definition | uniform-gain prediction | result (all 8) | result (validation 6) |
|---|---|---|---|---|
| **Overall saturation** ε_real | intercept of 1/d′²_real | ≥ σ_g²/4 | CI > 0 in **3/8** mice (M3, M5, M7); Wilcoxon p = 0.125 | CI > 0 in 3/6; p = 0.047 |
| Saturation relative to the ceiling | ε_real / (σ_g²/4) | ≥ 1 | median **0.04** (range −0.08 to 0.44); ε_real < σ_g²/4 in 8/8 (CI), p = 0.0039 | median 0.13; 6/6, p = 0.0156 |
| Finite-n floor (no extrapolation) | (1/d′²(n_max)) / (σ_g²/4) = 1/R | ≥ 1 at every n | below 1 in 7/8 mice | 5/6 |
| Saturation after gain normalization, ε_norm | intercept of 1/d′²_norm | ≥ Var δ/4 | CI > 0 in **0/8** mice (CI < 0 in 3/8) | 0/6 |
| Gain-attributable intercept ε_real − ε_norm | = ε₀ of the φ test | ≈ σ_g²/4 | CI > 0 in 7/8; φ = 0.14 | φ = 0.19 |

**Interpretation.**

1. **Overall saturation is weak and inconsistent** within n ≤ 120. It is detectable in 3/8 mice; across mice it is significant only in the validation subset (p = 0.047), not in all 8 (p = 0.125).
2. **Where saturation exists, it is not the gain ceiling.** Its size is a median 4% of the uniform-gain value, and every mouse is below the ceiling.
3. **The saturation that does exist is attributable to the gain.** After gain normalization no mouse shows a positive intercept. The gain therefore produces a small intercept (φ ≈ 0.14 of the uniform prediction) rather than a ceiling.
4. **This does not show that cortical information is unbounded.** With n ≤ 120 the extrapolated intercepts are fragile. Three gain-normalized intercepts are significantly *negative*, which means the a/n + ε model does not fit exactly. A small bound (ε < 0.002, i.e. an asymptote d′² > 500) cannot be excluded.

![F4](../figures/final/F4_saturation.png)

*F4. (a) 1/d′² scaled by the uniform-gain floor σ_g²/4 (thin lines: mice; thick: median; dashed: fitted extrapolation). Real spikes cross the floor at n ≈ 70. (b) Per-mouse intercepts relative to the ceiling, with 95% bootstrap CIs.*

---

## 7. Stimulus-label leakage, circularity and estimation bias

| risk | where it could enter | check | result |
|---|---|---|---|
| **Label leakage** | ĝ uses leave-one-out *condition means*, so stimulus labels enter the gain estimate and the normalization. | Labels permuted within each 45° pair and ĝ re-estimated with the permuted labels: 10 subsets × 8 pairs × 5 permutations per mouse ([VAL]). | Permuted d′²_real = −0.08 to +0.08 (true labels: 89–226). Max \|permuted\|/true = 0.06%. Permuted d′²_norm = +0.38 to +1.65 (true: 137–348), a small systematic positive bias ≤ 0.9% of the true value. It has no bearing on R, which uses d′²_real. |
| **Circularity, H1** | e₁ and the gain loading estimated from the same trials share noise. | Split-half design: e₁ and c come from disjoint trials; ĝ comes from disjoint (non-visual) neurons; within-condition permutation null. | The independent alignment (0.95) is close to the full-data value (0.97). Same-trial noise did not inflate it. |
| **Circularity, H3** | σ_g² estimated from the decoded neurons would correlate with d′² errors. | Complement reference: σ_g² comes only from cortical units *not* in the decoded subset. σ_g² is a split-half covariance (independent noise across halves). | b_half = 0.91–1.11, consistent with b = 1. |
| **Pipeline artefact** | Finite n/T, the bias correction or the σ̂_g² estimator could push R above 1. | Real-noise uniform-gain surrogate through the identical pipeline; known-truth calibration. | Surrogate R < 1 in 8/8 mice (max 0.85–0.89). Calibration: 2.3% single-estimate false positives. Each mouse's R averages 30 subsets × 8 pairs, so its false-positive rate is lower still. |
| **Estimator bias, d′²** | The bias-corrected estimator assumes approximately Gaussian sampling; the cross-validated estimator is pessimistic. | Calibration with Poisson × gamma counts. | Bias-corrected d′²: 0.98–1.01 × truth. Cross-validated: 0.63 × truth (0.56 of bias-corrected in real data). Conclusions are stated for the bias-corrected estimator, with the cross-validated one as a lower bound. |
| **Estimator bias, σ_g²** | Split-half covariance. | Calibration. | +2–3% upward, which inflates R by 2–3%. Small compared with the observed R ≈ 1.5. |
| **Subset dependence** | 30 random subsets share trials. | 10-fold trial jackknife per mouse (stratified, Efron–Stein conservative). | Per-mouse CIs above 1 in 6/8. |
| **Post hoc choices** | Complement reference, b-adjustment, n = 100, jackknife and sweep were chosen after seeing the 8 mice. | Report [PRE] tests separately; report every configuration (two windows, two n, three references, both estimators). | [PRE] tests replicate 6/6 in CTX. The b = 1 confound in them is disclosed (§5.5). All configurations are shown, including the non-significant ones. |

---

## 8. Hypothesis-by-hypothesis evidence table

| | prediction | key statistic (all 8 mice) | validation 6 | class | verdict |
|---|---|---|---|---|---|
| **H1** | Top noise mode of one trial half ≈ gain loading of the other half | \|cos\| 0.947 vs null 0.494; 8/8, p = 0.0039 | 6/6, p = 0.0156 | [VAL] | **Supported** |
| | …better than the mean-rate direction | 0.947 vs 0.757; 8/8, p = 0.0039 | 6/6, p = 0.0156 | [VAL] | Supported (CTX); VISp 6/8, p = 0.074 |
| | Multiplicative signature (loading ∝ rate) | ρ = 0.60; 8/8 > 0, p = 0.0039 | 6/6 | [VAL] | Supported |
| | Full-data cosine (v1 test) | — | 0.974 vs 0.500; 6/6, p = 0.0156 | [PRE] | Replicated |
| **H2** | T1–T3 exact | max errors 4 × 10⁻¹⁶; max R = 0.987 | — | [VAL] | **Verified** |
| | Ceiling needs uniform coupling | R > 1 in 0% (uniform), 55% (CV 1.5), 62% (additive) | — | [VAL] | Verified; R > 1 not specific to heterogeneity |
| | Pipeline respects the ceiling under uniform gain | surrogate R < 1 in 8/8; false-positive rate 2.3% | 6/6 | [POST] / [VAL] | Supported |
| **H3** | P3a: R ↑ and φ ↓ with injected CV (matched σ_g²) | R 0.75 → 1.80, φ 0.82 → 0.10; p = 0.0039 | p = 0.0156 | [POST] | **Supported** |
| | P3b: real R > 1 (primary) | 1.46; 7/8, p = 0.027 | 1.49; 5/6, **p = 0.078** | [POST] | Supported (all 8); not significant in validation 6 alone |
| | P3b: real > uniform surrogate | 7/8, p = 0.0078 | 5/6, p = 0.031 | [POST] | Supported |
| | P3b: φ < 1 | 0.14; 8/8, p = 0.0039 | 0.19; 6/6, p = 0.0156 | [POST] | Supported |
| | P3b: cross-validated lower bound > 1 | 3/8, p = 0.90 | 3/6 | [VAL] | Not supported (estimator ≈ 37% pessimistic) |
| | P3b: cross-validated, real > surrogate | 7/8, p = 0.012 | 5/6, p = 0.047 | [VAL] | Supported |
| | P3b: 0–1.11 s window | 1.28; 6/8, p = 0.074 | p = 0.156 | [POST] | **Not significant** |
| | P3c: measured CV reproduces real R/φ | group medians match (1.84 vs 1.79); per mouse ρ = 0.07 | — | [EXP] | **Inconclusive** |
| | Across mice: more heterogeneity → larger R | ρ = −0.55, p = 0.16 | — | [EXP] | **Not supported** (underpowered, confounded) |
| **S** | Overall saturation (ε_real > 0) | 3/8 mice; p = 0.125 | 3/6; p = 0.047 | [VAL] | Weak, inconsistent |
| | Saturation is far below the gain ceiling | ε_real/(σ_g²/4) median 0.04; 8/8, p = 0.0039 | 6/6, p = 0.0156 | [VAL] | Supported |

---

## 9. Statistical summary

- **Unit of inference:** the mouse.
  - Per-mouse values are averages over random neuron subsets and direction pairs.
  - Per-mouse uncertainty comes from a trial jackknife (R) or a bootstrap over subsets (ε, φ). The bootstrap is conditional on the recorded trials.
- **Tests:**
  - **Across mice:** one-sided Wilcoxon signed-rank tests in the predicted direction, and two-sided where no direction is predicted (P3c).
  - **Medians:** bootstrap over mice for the CI.
- **Multiplicity.** There is one primary test per hypothesis:
  - H1: CTX gain vs null, 0–2 s;
  - H3/P3b: log R > 0, CTX, n = 100, 0–2 s;
  - P3a: CV 1.5 vs 0.

  All other rows are secondary and are reported in full, including the non-significant ones. No correction is applied. A Bonferroni correction over the three primaries (α = 0.0167) leaves H1 (p = 0.0039) and P3a (p = 0.0039) significant, but **not** P3b (p = 0.027).
- **Effect sizes:**
  - **H1:** median alignment gain over null +0.45 (cos units).
  - **H3, real data:** real R is 2.0× its uniform surrogate (median per-mouse ratio, bias-corrected) and 1.63× with the cross-validated estimator. Median φ = 0.14.
  - **H3, controlled sweep:** R rises 2.4× from CV 0 to CV 1.5.
- **Machine-readable outputs:** `results/final/*.csv` and `results/final/final_stats.txt` (complete printout).

---

## 10. Limitations

1. **Small population and trial counts.**
   - n ≤ 100–120 decoded units (94 and 80 in M5), with 75 trials per direction.
   - The ceiling test is one-sided. R ≤ 1 cannot show that a ceiling exists, so VISp (n ≈ 35) and M7 (weak gain) are uninformative rather than negative.
2. **Validation-set power.**
   - The primary P3b test on the 6 validation mice alone gives p = 0.078. Five of the 6 are individually above 1, but the replication is not significant at α = 0.05 in that configuration.
   - After a Bonferroni correction over the three primaries, the 8-mouse P3b test (p = 0.027) is also not significant.
3. **Window dependence.** The absolute ceiling violation is not significant in Rumyantsev's 0–1.11 s window (p = 0.074). The real-vs-surrogate comparison is significant there (8/8, p = 0.0039).
4. **Post hoc analysis choices.**
   - The complement reference, b-adjustment, n = 100 and jackknife were chosen after seeing the data.
   - The [PRE] tests replicate, but they carry the b = 1 confound.
5. **Specificity.** R > 1 rejects a uniform multiplicative gain of the measured size. It does not distinguish heterogeneous multiplicative coupling from an additive admixture, a multi-dimensional gain or stimulus-dependent gain variance. The split-half CV_β measurement cannot separate these either, because an additive component appears as rate-dependent β.
6. **Attribution (P3c).**
   - The surrogate uses i.i.d. Gaussian β, which ignores any relation between coupling and tuning.
   - The measured CV_β does not predict per-mouse R. Heterogeneity is shown to be sufficient at the group level only.
7. **Behavioural-state confound.**
   - Gain variance comes mostly from locomotion: r(ĝ, speed) = 0.75–0.85, and σ_g² drops 3–4× when the mouse is stationary.
   - In stationary trials R < 1 (median 0.91, 3/7 mice) and the test lacks power.
   - The conclusions are about state-driven gain across mixed behaviour.
8. **Extrapolation.** Saturation intercepts come from n ≤ 120 and depend on the a/n + ε model, which misfits in some mice (negative intercepts). A weak information bound is not excluded.
9. **Calibration regime.** Estimator calibration was done at one parameter regime matched to the data. The bias factors (1.0 for bias-corrected, 0.63 for cross-validated) may differ elsewhere.
10. **Gain normalization is a divisive readout used as an analysis tool.** It shows that information is recoverable, not that downstream circuits recover it.
11. **Scope.** Only the gain-generated information limit is tested. Other differential correlations, other areas (LP and LGd are excluded for too few units) and other stimuli are not addressed.

---

## 11. Conclusion — what is and is not established

**Answer to the research question.** In theory, yes. Heterogeneous coupling turns the hard ceiling of a uniform gain into a proportional cost, and this is shown exactly and in controlled real-noise surrogates. In mouse visual cortex the uniform-gain ceiling is not realized; the data are consistent with heterogeneity being the reason, but do not prove it.

**Established** (in this dataset, at the stated strength):

1. **H1.** The dominant within-condition noise mode of mouse visual cortex is aligned with a brain-wide, locomotion-linked shared gain read out from non-visual areas. This holds on independent trial halves: |cos| 0.95 vs null 0.49, 8/8 mice, and 6/6 validation mice. The gain loads multiplicatively (∝ firing rate) and carries ≈ 0% of the information.
2. **H2.** A uniform multiplicative gain imposes the exact ceiling d′² ≤ 4/(b²σ_g²) for every linear readout at every population size. The ceiling needs uniform coupling and multiplicativity, and nothing else on the list in §4.1. Our estimators respect it under uniform gain, in synthetic data with known truth and in real-noise surrogates.
3. **H3 (mechanism).** At matched gain variance, heterogeneous coupling monotonically weakens the ceiling in surrogates built from every recording: R 0.75 → 1.80 and φ 0.82 → 0.10 as CV_β goes 0 → 1.5.
4. **H3 (real data, all 8 mice).**
   - Cortical populations of 100 units exceed the uniform-gain ceiling (median R 1.46; 7/8 mice; p = 0.027) and their own uniform-gain surrogates (7/8; p = 0.0078).
   - The gain-attributable intercept is 14% of the uniform-coupling prediction (8/8; p = 0.0039).
   - The gain costs 22–39% of information at n = 120 rather than capping it.
5. **Saturation vs ceiling.** Whatever saturation exists within n ≤ 120 is far below the gain ceiling (median 4% of it) and disappears after gain normalization.

**Not established:**

1. That the **measured** coupling heterogeneity is what breaks the ceiling in each mouse. Group-level magnitudes match, but per-mouse values are not predicted and the across-mouse correlation is not in the predicted direction.
2. That the shared modulation is purely multiplicative: heterogeneous multiplicative coupling is not distinguished from an additive admixture.
3. Independent replication of the primary ceiling test on the 6 validation mice alone at α = 0.05 (p = 0.078).
4. A ceiling violation in Rumyantsev's 0–1.11 s window, in VISp alone, or in the stationary state. These tests are underpowered or non-significant.
5. Whether cortical information is unbounded. Overall saturation is weak and inconsistent, and a small bound beyond n = 120 cannot be excluded.
6. Any causal or downstream claim: heterogeneity was not manipulated in vivo, and nothing shows downstream areas exploit it.

---

## 12. Optional supplementary material (not developed further; scope freeze)

These analyses exist in the repository (`reports/proposal_v2.md`, `figures/fig4`, `fig5`, `figS1`). They are listed only to the extent that they bear on the central argument.

- **Calcium comparison** (Rumyantsev 2020 data, Zenodo).
  - The same pipeline gives φ ≈ 1 in 4/5 calcium mice.
  - It is a real-data case in which the gain-ceiling signature *is* detected, which supports the claim that the pipeline is not biased toward "tax".
  - It is not course data and not a replication: different stimulus and layers.
- **κ law and spike thinning.**
  - A first-order closed form, 1/d′² = 1/I₀ + (b²σ_g²/4)/(1 + κ) with κ = CV_β²b²σ_g²I₀/4, predicts that heterogeneity matters only when σ_g²I₀ is large.
  - This qualitatively matches the thinning series and the M7 case.
  - It is approximate (median error 0.9%, max 17%) and fails in the stationary state and quantitatively in M7. It is not used for any claim above.

---

## 13. Reproduction

```bash
# per mouse (≈ 10 min each), after scripts/download_data.py --allen
python src/h_validation.py data/raw/allen/session_<id>/session_<id>.nwb
# theory and calibration (no data needed, ≈ 3 min)
python src/h2_theory_validation.py
# aggregation and figures (requires the existing scaling / surrogate / ceiling results)
python src/final_stats.py          # -> results/final/*.csv, results/final/final_stats.txt
python src/make_final_figures.py   # -> figures/final/F1–F4
```

**New in this round.**

| type | files |
|---|---|
| scripts | `src/h_validation.py`, `src/h2_theory_validation.py`, `src/final_stats.py`, `src/make_final_figures.py` |
| per-mouse outputs | `results/validation/` (`{sid}_h1_splithalf.csv`, `{sid}_h3_estimators.csv`, `{sid}_leakage.csv`, `{sid}_validation.txt`) |
| theory outputs | `results/validation/h2_*` |
| aggregated outputs | `results/final/` |
| figures | `figures/final/` |

No earlier result or script was modified.

**Paper mapping** (5 pages; suggestion only):

- **Fig. 1:** theory, from F2a plus `figures/fig1_theory.png`a.
- **Fig. 2:** H1, from F1.
- **Fig. 3:** ceiling test, from `figures/fig3_ceiling_test.png` plus F3a.
- **Fig. 4:** heterogeneity and saturation, from F3b–c plus F4b.
- **Talk:** follows Q → H1 → H2 → H3 → what is and is not established.
