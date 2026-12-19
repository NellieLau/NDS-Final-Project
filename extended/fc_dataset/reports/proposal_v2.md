# Ceiling or tax? What a shared gain does to the information in mouse visual cortex

**A multi-area Neuropixels test of Rumyantsev et al. (2020, *Nature* 580:100–105)**

Draft v2, 2026-12-13. Supersedes v1 (2 pilot mice). This version covers:

- 8 Allen functional-connectivity (FC) mice from the course dataset;
- 3 gain references;
- 2 controls built from the recordings themselves;
- a closed-form law tested on spikes, thinned spikes, surrogates, and Rumyantsev's calcium data.

All statistics are reproducible with `src/run_session.sh` plus the four summary scripts (§8).

---

## 0. One-paragraph version

Rumyantsev et al. imaged 1,000–2,000 V1 neurons. They reported that linear information saturates at d′ ≈ 5.7. They also found that the largest noise mode is ~10× bigger than the rest but harmless, and they did not identify that mode. Using simultaneous Neuropixels recordings of visual cortex and **non-visual** structures (8 mice, almost the same grating), we show the following:

- **(a) The largest noise mode is a brain-wide multiplicative gain.** A gain read out only from hippocampus, midbrain and non-visual thalamus aligns with cortex's top noise eigenvector at |cos| = 0.97 (median, 8 mice). The trial-permutation null gives 0.49 (p = 0.004).
- **(b) We derive when gain caps information and when it only taxes it.** Gain caps information when coupling is uniform. It only taxes information when coupling is heterogeneous. One dimensionless number, **κ = CV_β² σ_g² I₀/4**, decides which.
- **(c) In spikes the uniform-gain ceiling is broken directly.** Cortical populations of 100 units carry more information than *any* uniformly gain-modulated population could: d′² σ_g²/4 = 1.46 (median), above 1 in 7/8 mice, p = 0.027. A uniform gain injected into the same recordings never crosses 1 (8/8).
- **(d) In Rumyantsev's calcium data, gain does act as a ceiling.** The κ law predicts this from their lower per-neuron information and lower coupling heterogeneity. Binomially thinning our spikes moves them continuously from the tax regime into the ceiling regime, as predicted.

## 1. Q — Question

> **Is the shared variability in mouse visual cortex a *ceiling* on linear information about grating direction, or only a *tax*? What is its largest component? What decides between the two?**

## 2. D — Data

**Course dataset: Allen Visual Coding – Neuropixels.** The lab-9 session (715093703) belongs to this dataset. We use 8 of its functional-connectivity sessions, downloaded from the Allen public S3 bucket.

- **Block:** `drifting_gratings_75_repeats`: 4 directions (0/45/90/135°) × 2 contrasts (0.8, 0.1) × 75 repeats, 0.04 cpd, 2 Hz, 2 s. Rumyantsev used ±30° at 0.04 cpd and 50°/s (= 2 Hz) for 2 s. **The stimulus is essentially the same.**
- **Mice:** all wild type, male, P108–P142 (from NWB metadata).
- **Unit QC:** Allen defaults (ISI violations < 0.5, amplitude cutoff < 0.1, presence ratio > 0.9) and at least 0.5 Hz in the analysis window.

| session | cortex (7 areas) | VISp | LGd | LP | non-visual |
|---|---|---|---|---|---|
| 766640955 | 310 | 51 | 77 | 102 | 381 |
| 767871931 | 283 | 96 | — | 89 | 387 |
| 768515987 | 338 | 71 | 53 | 22 | 442 |
| 771160300 | 318 | 79 | — | 42 | 569 |
| 771990200 | 188 | 50 | 62 | 31 | 303 |
| 774875821 | 318 | 65 | — | — | 362 |
| 778240327 | 391 | 93 | — | 54 | 388 |
| 778998620 | 357 | 72 | — | 82 | 398 |

- **Stationary trials:** wheel speed < 0.5 cm/s. Session 778240327 has fewer than 25 stationary trials per direction, so stationary analyses use 7 mice.

**Comparison dataset:** Rumyantsev's own data (Zenodo 12522419, CC BY 4.0, md5 verified). It has 5 mice, 1,031–2,191 neurons, 435–662 trials, 0–1.86 s. The course rule requires a course dataset, and all core analyses use one. The calcium data serve only as the comparison regime (see §9).

## 3. A — Analysis

**Notation:**

- r ∈ ℝⁿ: spike counts; stimuli A and B.
- Δ = μ_A − μ_B, m = ½(μ_A + μ_B), Σ = ½(Σ_A + Σ_B) (Rumyantsev's definition).
- Gain model: r_i = μ_i(s)(1 + β_i η) + ε_i, with Var η = σ_g², mean coupling b, CV_β = sd(β)/b, and gain-free covariance Σ₀ = Cov(ε).
- I₀ = ΔᵀΣ₀⁻¹Δ: the information without gain.

**A1. Unbiased linear information** (Kanitscheider et al. 2015)
$$\widehat{d'^2} = \tfrac{\nu-n-1}{\nu}\,\hat\Delta^\top\hat\Sigma^{-1}\hat\Delta - n\big(\tfrac1{T_A}+\tfrac1{T_B}\big),\qquad \nu=T_A+T_B-2 .$$
This is cross-checked against a cross-validated Ledoit–Wolf decoder, which gives a lower bound (Fig. S2).

**A2. Gain estimation**

- The gain is
$$\hat g_t=\frac{\sum_{j\in\mathcal R}x_{tj}}{\sum_{j\in\mathcal R}\mu_{s(t),j}},$$
computed with leave-one-out condition means, from a reference population 𝓡 disjoint from the decoded neurons.
- Three choices of 𝓡:
  - **outside:** all units outside the decoded group;
  - **nonvisual:** units outside visual cortex, LGd and LP only;
  - **complement:** the decoded group's own remaining units. This is the same-field-of-view design that single-area calcium data allow, and it gives b = 1 by construction.
- **Gain variance (model-free split-half):** σ̂_g² = Cov(ĝ₁, ĝ₂ | s) over random halves of 𝓡. The estimation noise of the full-reference ĝ is Var δ.
- **Coupling:** β_i comes from regressing r_i − μ_i on (ĝ − 1)μ_i. CV_β is taken from the split-trial covariance of β, and b is attenuation-corrected.
- **Validation of both estimators:** on surrogates with known injected CV they recover it (0.14, 0.30, 0.54, 1.05, 1.60 for injected 0, 0.25, 0.5, 1, 1.5).

**A3. Theory**

*T1, identity.* ½(μ_Aμ_Aᵀ + μ_Bμ_Bᵀ) = m mᵀ + ¼ΔΔᵀ. A uniform gain therefore creates an exact differential-correlation term, b²σ_g²/4 · ΔΔᵀ.

*T2, uniform coupling.* 1/d′² = 1/J + b²σ_g²/4. This is Rumyantsev's functional form, saturating at 4/(b²σ_g²).

*T3, ceiling for every linear readout.* Because (a − b)² ≤ 2(a² + b²), every w gives
$$d'^2(w)\le \frac{4}{b^2\sigma_g^2}\quad\text{at every } n .$$
This is directly testable without extrapolation (A4b).

*T4 / T6, heterogeneous coupling: the κ law (new).* Treat β as independent of the neurons' information weights. Then Sherman–Morrison on the rank-one gain term along β∘Δ gives
$$\boxed{\;\frac{1}{d'^2_{\rm real}(n)}=\frac{1}{I_0(n)}+\frac{b^2\sigma_g^2/4}{1+\kappa(n)},\qquad \kappa(n)=\frac{\mathrm{CV}_\beta^2\,b^2\sigma_g^2\,I_0(n)}{4}\;}$$

- **κ → 0:** the T2 ceiling. **κ → ∞:** d′² → I₀ · CV²/(1 + CV²), i.e. unbounded growth with a fixed **tax of 1/(1 + CV_β²)** (T4 with ρ² = 1/(1 + CV²)).
- Dividing by ĝ leaves residual coupling β − 1 and the estimation noise δ, so
$$\Delta_g(n)\equiv\frac1{d'^2_{\rm real}}-\frac1{d'^2_{\rm norm}}=\frac{(2b-1)\sigma_g^2/4}{1+\kappa(n)}-\frac{\mathrm{Var}\,\delta}{4}.$$
- **Numerical check against exact linear algebra:** error ≤ 3% at most points and 17% at worst (intermediate κ). The gap comes from the β∘m term that the formula drops.

**A4. Tests**

- **(a) Extrapolation test (T5).** Fit Δ_g(n) = ε₀ + c/n over n ≥ 20. Compare with the uniform-coupling prediction ε₀* = ((2b − 1)σ̂_g² − Var δ)/4. Report **φ = ε₀/ε₀*** (φ ≈ 1 ceiling, φ ≈ 0 tax), only where b ≥ 0.75 (otherwise ε₀* is too small for a stable ratio).
- **(b) Direct test (T3).** R = d′²(n) σ̂_g²/4 with the complement reference (b = 1). **R > 1 rejects uniform coupling.** R ≤ 1 is uninformative, since it can also mean the ceiling is not yet reached. CIs use a delete-a-group jackknife over trials (10 folds, stratified by direction), recomputing both d′² and σ̂_g² in each fold. The jackknife is conservative by the Efron–Stein inequality.
- **(c) Zero-parameter κ test.** For every condition, use the measured σ̂_g², Var δ, b, CV_β and the gain-normalized curve d′²_norm(n), inverted to I₀(n). From these the closed form predicts the whole d′²_real(n) curve, the tax and φ. **d′²_real is never used**, so the prediction is out of sample.

**A5. Controls**

- **Real-noise surrogate** (`surrogate_control.py`).
  - Remove the recorded gain: x₀ = x/ĝ_all.
  - Re-inject a synthetic gain with known variance (each mouse's own σ̂_g²) and injected CV_β ∈ {0, 0.25, 0.5, 1, 1.5}.
  - This keeps all of the data's tuning, non-Gaussian count noise, non-gain shared noise and trial counts. It tests whether the pipeline recovers a ceiling when one exists.
- **State:** all trials vs stationary. **Contrast:** 0.8 vs 0.1. **Separations:** 45°, 90°, 135°. **Windows:** 0–2 s (main) and 0–1.11 s (Rumyantsev's).
- **Binomial thinning** of spikes (p = 0.3, 0.1, 0.05). It lowers per-neuron SNR and preserves the multiplicative gain exactly, so it is a controlled manipulation of κ.

## 4. F — Findings (8 mice)

Unless noted: contrast 0.8, all trials, 45° direction pairs, group = all 7 visual-cortical areas pooled ("cortex"). Group statistics are across mice, using Wilcoxon signed-rank tests and a bootstrap-over-mice CI for the median.

**F1. The largest noise mode is the brain-wide gain** (Fig. 2; 0–1.11 s; 20 subsets × 6 pairs per mouse)

| | cortex, n = 40 | cortex, n = 100 | VISp, n = 40 |
|---|---|---|---|
| λ₁ share of noise variance | 0.42 | 0.39 | 0.41 |
| \|cos(e₁, gain loading c)\| | **0.93** | **0.97** | **0.96** |
| same, with ĝ permuted within condition (null) | 0.47 | 0.49 | 0.47 |
| \|cos(e₁, mean-response direction)\| | 0.80 | 0.79 | 0.82 |
| e₁ share of d′² | 0.5% | 0.04% | 0.4% |
| share of noise variance explained by gain | 30% | 30% | 29% |

- Gain beats the null in 8/8 mice (p = 0.004 for each column) and beats the mean-response direction (p = 0.004, 0.004, 0.020).
- ĝ is read from non-visual units only and tracks running speed: r = 0.82 (0.74–0.90).
- This reproduces Rumyantsev's "largest mode is harmless" and **identifies** that mode.

**F2. The pipeline recovers a ceiling when one exists** (positive control; real-noise surrogates, 8 mice)

| injected CV_β | φ, complement ref | φ, outside ref | R = d′²σ²/4 median (max) | recovered CV̂_β |
|---|---|---|---|---|
| 0 (uniform) | 0.82 | 1.03 | 0.75 (0.89) | 0.14 |
| 0.25 | 0.67 | 0.77 | 0.87 (1.27) | 0.30 |
| 0.5 | 0.45 | 0.48 | 1.15 (1.91) | 0.54 |
| 1.0 | 0.19 | 0.15 | 1.60 (2.62) | 1.05 |
| 1.5 | 0.10 | 0.06 | 1.80 (2.46) | 1.60 |

- With a uniform gain, φ ≈ 0.8–1.0, and **R never exceeds 1 in any mouse**. The unbiased estimator does not inflate d′² past the ceiling, even with real spike noise at n/ν ≈ 0.8.
- φ falls monotonically with heterogeneity.

**F3. In spikes, the uniform-gain ceiling is rejected** (Figs. 3–4)

*Extrapolation test, cortex:*

| reference | φ median [95% CI over mice] | mice with ε₀ upper CI < ε₀* | Wilcoxon p (ε₀ < ε₀*) | tax at n = 120 |
|---|---|---|---|---|
| complement | 0.14 [0.06, 0.22] | 8/8 | 0.004 | 39% |
| outside | 0.04 [0.01, 0.09] | 7/8 | 0.008 | 25% |
| non-visual | 0.05 [0.02, 0.13] | 7/8 | 0.008 | 22% |

- The same holds at 90° and 135° separations: complement φ = 0.09 and 0.11, 8/8, p = 0.004.
- It also holds at contrast 0.1: complement φ = 0.31, 8/8, p = 0.004.
- VISp alone (n ≤ 40–80) gives φ = 0.28 (outside) and 0.23 (non-visual), p = 0.020.

*Direct test (T3), cortex, complement reference, trial jackknife:*

| window, n | median R (range) | R > 1 | CI above 1 | Wilcoxon p (log R > 0) | uniform surrogate R |
|---|---|---|---|---|---|
| 0–2 s, n = 100 (primary) | 1.46 (0.71–2.73) | 7/8 | 6/8 | **0.027** | 0.65–0.85, 8/8 below 1 |
| 0–2 s, n = 120 | 1.80 (0.72–3.07) | 7/8 | 5/8 | 0.012 | 0.67–0.89 |
| 0–1.11 s, n = 100 | 1.28 (0.72–1.93) | 6/8 | 3/8 | 0.074 (n.s.) | 0.59–0.74 |

- **Exception, session 778240327.** Its cortex is weakly coupled to the brain-wide gain: b = 0.23 relative to the outside reference. Its own internal gain is small (σ̂² = 0.013, against 0.034–0.082 in the others), so its ceiling 4/σ² ≈ 310 lies beyond reach at n = 100. In that situation R < 1 is uninformative.
- **Caveat on the shorter window:** in Rumyantsev's 0–1.11 s window the direct test is not significant across mice.

**F4. In Rumyantsev's calcium data, gain behaves like a ceiling** (Fig. 4; Fig. S1)

| mouse | σ̂_g² | CV_β | κ(n_max) | φ measured | φ predicted (κ law) | tax measured / predicted | R |
|---|---|---|---|---|---|---|---|
| L347 | 0.058 | 0.66 | 0.26 | 0.75 [0.65, 0.83] | 0.84 | 0.32 / 0.32 | 0.40 |
| L354 | 0.023 | 0.81 | 0.14 | 1.13 [0.57, 1.49] | 0.89 | 0.15 / 0.14 | 0.18 |
| L355 | 0.030 | 0.66 | 0.09 | −0.60 | 0.93 | −0.05 / 0.16 | 0.23 |
| L362 | 0.036 | 0.51 | 0.07 | 1.04 [0.85, 1.23] | 0.95 | 0.23 / 0.19 | 0.20 |
| L363 | 0.014 | 0.81 | 0.04 | 1.71 [0.68, 2.51] | 0.97 | 0.08 / 0.05 | 0.06 |

- In 4/5 mice φ ≈ 1, and the κ law predicts both φ and the tax from independent measurements.
- R ≪ 1 throughout: d′² ≈ 16–30 is far below 4/σ². So in calcium, the gain term is in its ceiling regime and accounts for ~15–40% of the inverse-information asymptote.
- L355 does not fit, as already noted in v1.

**F5. Thinning moves spikes from tax to ceiling, as the κ law predicts** (Fig. 5; 6 mice with b ≥ 0.75 under the outside reference)

| cortex, outside ref | raw | p = 0.3 | p = 0.1 | p = 0.05 | calcium |
|---|---|---|---|---|---|
| κ(n_max), median | 4.2 | 1.7 | 0.63 | 0.31 | 0.09 |
| φ measured | 0.04 | 0.25 | 0.73 | 0.84 | 1.04 |
| φ predicted (zero parameters) | 0.13 | 0.32 | 0.59 | 0.74 | 0.93 |

VISp follows the same pattern, with φ = 0.28 → 0.67 → 0.80 → 0.95.

**F6. How well the κ law predicts across all conditions** (`results/kappa_test.csv`; cortex, VISp and calcium V1 conditions from Allen, surrogates and calcium: 292 for the tax, 235 with a defined φ)

- **Class medians** sit near the identity line (Fig. 5b). Surrogates fall slightly below it at intermediate CV, thinned spikes slightly above.
- **Per condition:** r(φ_meas, φ_pred) = 0.54 and r(tax_meas, tax_pred) = 0.75. The median absolute errors are 0.16 (φ) and 0.08 (tax).
- **It fails in the stationary state.** Measured φ ≈ 0.02 (outside reference) against a predicted 0.34. With the complement reference the agreement is closer (0.22 vs 0.31; 4/7 mouse CIs contain the prediction). Stationary σ̂_g² is 3–6× smaller, so φ is noisy (per-mouse CI ±0.3). The systematic sign under the outside reference suggests that a cortex-internal gain component in quiet wakefulness is missed by the brain-wide reference. This is open.
- **It under-predicts φ with the complement reference**, all trials: measured 0.14 against a predicted 0.06 (median). Both are ≪ 1, but the law expects slightly more tax than observed.
- **The law also misses session 778240327** (complement): measured φ = 0.49 against a predicted ≈ 0.

**F7. Spiking cortex exceeds the calcium asymptote with ≤ 120 units** (Fig. S2b)

- In Rumyantsev's cumulative 0–1.11 s window, the cross-validated lower bound for cortex at n = 120 is d′² = 65 (median; range 44–96, 8 mice). Their V1 asymptote is ≈ 33.
- This holds even though our direction pairs are closer (45° against their 60°).
- In the instantaneous 0.83–1.11 s window: 25 (16–56), against their 16–20.

**F8. Static gratings on the lab-9 session** (side observation, unchanged from v1)

- VISp saturates by n ≈ 40 for 30° pairs.
- Stimulus history explains only 0.6% of noise variance.

## 5. I — Interpretation

- **Rumyantsev's harmless ~10× noise mode is the animal's brain-wide state gain.** It is harmless *because neurons couple to it heterogeneously* (CV_β ≈ 1–2 in cortex). With uniform coupling, the same gain would cap information at 4/σ_g² (T3). The spiking cortex already exceeds that cap at n = 100.
- **Whether gain is a ceiling or a tax is not a fixed property of the circuit.** It is set by κ = CV_β² σ_g² I₀/4: heterogeneity × gain variance × information.
  - Calcium imaging has lower per-neuron information and lower measured heterogeneity, which keep κ ≪ 1. Over the measurable range of n, the gain term then looks exactly like a ceiling.
  - Spikes have κ ≈ 3–5. There the gain costs a proportional tax, 1/(1 + CV²) asymptotically, measured at 22–39%.
  - Thinning spikes reproduces the calcium regime from the same neurons.
- **Consequence for the "fundamental bound".** Part of the saturation reported from calcium data is the gain term in its low-κ regime. As written, the κ law predicts that the gain-induced share of the bound would shrink at higher per-neuron SNR. In calcium, however, I₀ itself saturates (other limits), so κ stays small. Our data therefore do not contradict a genuine bound. They only show that **its gain component is not fundamental**.
- **Limits.**
  - The largest n is 120 per mouse.
  - The κ law is first-order (independence of β and information weights). It agrees at the class level, not mouse by mouse, and it misses the stationary state.

## 6. Status

| # | Step | Status |
|---|---|---|
| 1 | Theory T1–T6 with numerical checks | done |
| 2 | Estimators validated (simulation; real-noise surrogates) | done |
| 3 | 8 mice × 3 references × 2 states × 2 contrasts × 3 separations; thinning | done |
| 4 | Direct ceiling test with trial jackknife; uniform-surrogate null | done |
| 5 | κ-law test across Allen, thinned, surrogate and calcium data | done |
| 6 | Paper (5 figures + 2 supplementary) and 10-min QDAFI talk | next |
| 7 | Optional: info-weighted CV_β; factor-model σ_g² for calcium; stationary-state discrepancy | if time |

## 7. Risks and caveats

- **n range.** With 75 trials per direction, n ≤ 120 (ν − n − 1 ≥ 27). The jackknife folds at n = 120 leave ν − n − 1 ≈ 12, which is why n = 100 is primary. The uniform surrogate shows that the estimator does not cross the ceiling spuriously (R ≤ 0.89 in 8/8 mice).
- **The subset bootstrap is conditional on trials.** Per-mouse φ CIs ignore trial-sampling noise. Across-mouse tests are the primary inference. The direct test uses a proper trial jackknife.
- **Window dependence.** The direct ceiling violation is significant at 0–2 s but not at 0–1.11 s (p = 0.074).
- **κ law.**
  - It is first-order and uses the unweighted CV_β, whereas the theory calls for the information-weighted one.
  - Its per-condition agreement is moderate (r = 0.54 for φ).
  - It misses the stationary state and one mouse.
- **Calcium σ̂_g²** uses the same split-half estimator (no Poisson assumption), but a factor-model cross-check is still to do.
- **Gain normalization is a divisive readout.** It shows the information is recoverable, not that downstream areas use it.
- **Cross-dataset comparison.** The stimulus is full-field rather than 50°, recordings span all layers rather than L2/3, and the mice differ. It is a comparison, not a replication.
- **LP and LGd** have too few units in most mice. LP results were inconsistent (φ > 1 at low contrast), so they are dropped from the claims.
- **References.** Except Rumyantsev 2020, citations are from memory; verify them before submission.

## 8. Files and reproduction

- **Per mouse:** `zsh src/run_session.sh data/raw/allen_fc/session_<id>.nwb` runs:
  - `run_scaling.py` (15 conditions);
  - `validate_cv.py`, `noise_modes.py`, `complement_coupling.py`;
  - `surrogate_control.py`;
  - `ceiling_test.py` (3 configurations).
- **Across mice, in order:** `summarize.py`, then `summarize_controls.py`, then `kappa_test.py`, then `make_figures.py`.
- **Calcium:** `rumyantsev_reanalysis.py`. **Theory curves:** `phi_theory.py` (analytic; superseded for β < 0 by the κ law), `gain_theory_check.py`.
- **Figures (PNG):**
  - `fig1_theory`, `fig2_gain_mode`, `fig3_ceiling_test`, `fig4_eps0_vs_ceiling`, `fig5_kappa_law`;
  - `figS1_rumyantsev_data`, `figS2_estimator`.
  - The 2-mouse pilot figures are archived in `figures/archive_v0_2mice/`.

## 9. Decision on the Rumyantsev re-analysis

It is **scientifically significant**, so it moves into the main paper as the comparison regime:

- It is the only dataset with φ ≈ 1.
- The κ law's central claim is that one formula covers both regimes. Without the calcium data that claim cannot be tested.

All core analyses still use only the course dataset (Allen Visual Coding – Neuropixels). The calcium data appear as points in Figs. 4–5 and in F4. The raw re-analysis curves stay supplementary (Fig. S1).

## References

Rumyantsev 2020 was checked against the full text. The others are from memory; verify before submission.

- Rumyantsev O.I. et al. (2020) Fundamental bounds on the fidelity of sensory cortical coding. *Nature* 580, 100–105.
- Moreno-Bote R. et al. (2014) Information-limiting correlations. *Nat. Neurosci.* 17, 1410–1417.
- Kafashan M. et al. (2021) Scaling of sensory information in large neural populations shows signatures of information-limiting correlations. *Nat. Commun.* 12, 473.
- Kanitscheider I., Coen-Cagli R., Kohn A., Pouget A. (2015) Measuring Fisher information accurately in correlated neural populations. *PLoS Comput. Biol.* 11, e1004218.
- Lin I.-C., Okun M., Carandini M., Harris K.D. (2015) The nature of shared cortical variability. *Neuron* 87, 644–656.
- Goris R.L.T., Movshon J.A., Simoncelli E.P. (2014) Partitioning neuronal variability. *Nat. Neurosci.* 17, 858–865.
- Stringer C. et al. (2019) Spontaneous behaviors drive multidimensional, brainwide activity. *Science* 364, eaav7893.
- Stringer C. et al. (2021) High-precision coding in visual cortex. *Cell* 184, 2767–2778.
- Siegle J.H. et al. (2021) Survey of spiking in the mouse visual system reveals functional hierarchy. *Nature* 592, 86–92.
- Efron B., Stein C. (1981) The jackknife estimate of variance. *Ann. Stat.* 9, 586–596.
