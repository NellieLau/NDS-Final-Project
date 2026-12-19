# Ceiling or tax? What shared gain does to the information in mouse visual cortex

**A multi-area Neuropixels test of Rumyantsev et al. (2020, *Nature* 580:100–105)**

Draft v1, 2026-12-13. The pilot covers 2 Allen functional-connectivity (FC) mice, the lab-9 session, and a supplementary re-analysis of Rumyantsev's own data. Numbers marked **[pilot]** will be updated as more mice are analysed (6 more are downloading).

---

## 0. One-paragraph version

Rumyantsev et al. imaged 1,000–2,000 layer 2/3 neurons in V1 with calcium imaging. They reported three things:

1. Linear information saturates, following (d′)² = s·n / (1 + ε·n), with d′∞ ≈ 5.7 for ±30° gratings.
2. The largest noise mode is about 10× larger than any other, yet orthogonal to the signal.
3. Weaker modes aligned with the signal set the ceiling.

They did not identify the large mode. We use simultaneous Neuropixels recordings from visual cortex, thalamus and **non-visual** structures, with an almost identical grating (0.04 cpd, 2 Hz, 2 s). We show:

- **(a) The large mode is a brain-wide multiplicative gain.** A gain read out *only from hippocampus and midbrain* aligns with cortex's top noise eigenvector at |cos| = 0.95–0.97 in both mice. It follows locomotion (r = 0.82–0.83).
- **(b) We derive when gain caps information and when it only taxes it.** With uniform coupling, gain imposes an exact ceiling of 4/σ_g² on any linear readout. With heterogeneous coupling, it removes only a proportional share. The two cases make *different formula-level predictions*: 1/d′²_real − 1/d′²_norm = ε₀ + c/n, where ε₀ = σ_g²/4 under a cap and ε₀ = 0 under a tax.
- **(c) In spikes the cap is rejected; in calcium it is not.** For Neuropixels, ε₀ ≈ 0, far below σ̂_g²/4, in all 16 tests (2 mice × cortex/V1 × 2 states × 2 contrasts). In Rumyantsev's own data (4 of 5 mice), ε₀ ≈ σ̂_g²/4: there, gain acts as a cap and accounts for about 17–41% of their information limit.
- **(d) Spiking V1 reaches their asymptote with 40–80 units.** With the same 0–1.11 s window, cross-validated, spiking V1 populations of 40–80 units reach or exceed the imaging asymptote, and pooled cortex keeps rising past it.

## 1. Q — Question

> **Is the shared variability in mouse visual cortex a *ceiling* on the linear information about grating direction, or only a *tax*? What is its largest component?**

The formula that decides it:

$$\underbrace{\frac{1}{d'^2_{\rm real}(n)}-\frac{1}{d'^2_{\rm gain\text{-}norm}(n)}}_{\text{information removed by gain}} \;=\; \varepsilon_0+\frac{c}{n},\qquad
\begin{cases}\varepsilon_0=\sigma_g^2/4 & \text{ceiling (uniform coupling)}\\ \varepsilon_0=0 & \text{tax (heterogeneous coupling)}\end{cases}$$

**Why it matters.** Rumyantsev 2020 (bounded at about 1,000 neurons) and Stringer et al. 2021 (no saturation, thresholds ~100× better than behaviour) are the two poles of a live debate. Rumyantsev's Discussion explicitly asks for multi-area recordings under varied behavioural state, which is the Allen Neuropixels dataset.

## 2. D — Data

**Course dataset (lab 9): Allen Visual Coding – Neuropixels.** The lab-9 session (715093703) is one of the 58 sessions. We use more sessions of the same dataset, from the Allen public S3 bucket.
- Block: `drifting_gratings_75_repeats` (functional-connectivity sessions). It has 4 directions (0/45/90/135°) × 2 contrasts (0.8, 0.1) × 75 repeats, with spatial frequency 0.04 cpd, temporal frequency 2 Hz and 2 s presentations.
- Rumyantsev used ±30° gratings at 0.04 cpd and 50°/s (= 2 Hz) for 2 s, so **the stimulus is essentially the same**.
- Pilot mice:
  - 766640955: wild type, 310 cortical / 77 LGd / 102 LP / 377 non-visual units.
  - 767871931: wild type, 283 cortical / 89 LP / 384 non-visual units; no LGd.
- QC: Allen defaults (ISI violations < 0.5, amplitude cutoff < 0.1, presence ratio > 0.9) and a firing rate of at least 0.5 Hz.
- Stationary trials: mean wheel speed below 0.5 cm/s. That is 81% and 69% of trials in the two mice.

**Lab-9 session, static gratings:** 6 orientations × 5 spatial frequencies × 4 phases × about 49 repeats. Used as a second paradigm.

**Supplementary (needs the professor's OK, because it is not a class dataset):** Rumyantsev's own data (Zenodo 12522419, CC BY 4.0, md5 verified). It has 5 mice, 1,031–2,191 neurons, 435–662 stationary trials, and 14 time bins covering 0–1.86 s.

## 3. A — Analysis

**Notation:** r ∈ ℝⁿ spike counts; stimuli A and B; Δ = μ_A − μ_B; m = ½(μ_A + μ_B); Σ = ½(Σ_A + Σ_B), which is Rumyantsev's definition.

**A1. Unbiased linear information** (Kanitscheider et al. 2015)
$$\widehat{d'^2} = \tfrac{\nu-n-1}{\nu}\,\hat\Delta^\top\hat\Sigma^{-1}\hat\Delta - n\big(\tfrac1{T_A}+\tfrac1{T_B}\big),\quad \nu=T_A+T_B-2 .$$
- Simulation check: at n = 130 with 75 trials per class, plug-in gives 207, unbiased gives 20.7, true value 20.
- *Our Dec-3 feasibility numbers used plug-in and are superseded.*
- Cross-checked against a cross-validated Ledoit–Wolf decoder, which is a conservative lower bound.

**A2. Scaling law** (Rumyantsev 2020; Kafashan et al. 2021)
$$1/d'^2(n) = a/n + \varepsilon,\qquad d'^2_\infty = 1/\varepsilon .$$

**A3. Noise modes and identifying the top mode** (Rumyantsev Fig. 4)
$$d'^2=\sum_\alpha\frac{(\Delta\cdot e_\alpha)^2}{\lambda_\alpha},\qquad
\hat g_t=\frac{\sum_{j\in\mathcal R}x_{tj}}{\sum_{j\in\mathcal R}\mu_{s(t),j}},\qquad
c=\frac{\mathrm{Cov}(r,\hat g\,|\,s)}{\mathrm{Var}(\hat g\,|\,s)} .$$
- 𝓡 is the non-visual reference population (hippocampus, midbrain, non-visual thalamus).
- Condition means are computed leave-one-out.
- The Poisson contribution to Var(ĝ) is subtracted.

**A4. Theory (our derivation; checked numerically in `src/gain_theory_check.py`)**

*Model:* r = g·μ(s) + η, with Var g = σ_g².

- **(T1) Identity.** ½(μ_Aμ_Aᵀ + μ_Bμ_Bᵀ) = m mᵀ + ¼ΔΔᵀ. So gain creates an exact differential-correlation term, (σ_g²/4)·ΔΔᵀ (Moreno-Bote et al. 2014).
- **(T2) Closed form.** 1/d′² = 1/J + σ_g²/4, with J = Δᵀ(Σ₀ + σ_g² m mᵀ)⁻¹Δ. This is exactly Rumyantsev's functional form, saturating at **4/σ_g² regardless of n**.
- **(T3) Ceiling for any linear readout.** With a = wᵀμ_A and b = wᵀμ_B, (a − b)² ≤ 2(a² + b²), so d′²(w) ≤ 4/σ_g² for every w. Numerically: the optimal w gives 38.6 against a ceiling of 40.
- **(T4) Heterogeneous coupling.** With gᵢ = 1 + βᵢξ, the bound is I₀(1 − ρ²) ≤ d′² ≤ I₀, where ρ² is the alignment between Δ and span{β∘m, β∘Δ}. This is a tax, not a ceiling. Simulation with σ_g² = 0.1 and n = 2,000:
  - uniform coupling: 39.6;
  - CV(β) = 0.3: 379;
  - CV(β) = 1: 1,698 (Fig. 1).
- **(T5) Test.** Fit Δ_g(n) = 1/d′²_real − 1/d′²_norm = ε₀ + c/n. Compare ε₀ with σ̂_g²/4, which is measured independently from the reference population. 95% CIs come from bootstrapping over neuron subsets.

**A5. Controls**
- **State:** all trials vs stationary only.
- **Contrast:** 0.8 vs 0.1. A ceiling gives the same 4/σ_g² at both.
- **Windows:** Rumyantsev's three decoders (instantaneous 0.83–1.11 s, cumulative 0–1.11 s, integrated 0–2 s).
- **Stimulus history:** regression on the previous orientation (static gratings).
- **Reference choice:** for the theory test, other areas; for the mode identification, non-visual areas only.

## 4. F — Pilot findings

**F1. The largest noise mode is a brain-wide gain** (Fig. 3; 0–1.11 s; 20 subsets × 6 pairs).

| Mouse | Population | λ₁ share of noise variance | λ₁/λ₂ | \|cos(e₁, c_gain)\| | e₁ share of d′² | r(ĝ, running) |
|---|---|---|---|---|---|---|
| 1 | cortex, n = 100 | 35% | 3.0 | **0.97** | 0.1% | 0.83 |
| 1 | VISp, n = 40 | 42% | 2.3 | **0.96** | 0.6% | 0.83 |
| 2 | cortex, n = 100 | 32% | 2.5 | **0.96** | 0.0% | 0.82 |
| 2 | VISp, n = 40 | 37% | 2.3 | **0.84** | 0.6% | 0.82 |

The gain is estimated *only from non-visual units* (377 and 384 units). It explains 21–29% of cortical noise variance. This reproduces Rumyantsev's "largest mode is harmless" and **identifies** that mode.

**F2. Gain is behavioural and heterogeneously coupled.**
- σ̂_g² = 0.035–0.050 across all trials, against 0.009–0.017 when stationary (cortex and VISp).
- The lab-9 session shows the same pattern: 0.038 against 0.012.
- Coupling CV(β) is 0.8–2.5 across areas. The split-half reliability of β is 0.91–0.96, so this is not estimation noise.

**F3. In spikes, gain is a tax, not a ceiling** (T5; `results/summary_gain_test_sep45.csv`; 45° pairs, contrast 0.8).

| Mouse | Population | State | ε₀ [95% CI] | ceiling prediction σ̂_g²/4 | tax at n_max |
|---|---|---|---|---|---|
| 1 | cortex | all | 0.0006 [0.0001, 0.0010] | 0.0089 | 23% |
| 1 | cortex | stationary | 0.0004 [0.0001, 0.0007] | 0.0029 | 8% |
| 2 | cortex | all | 0.0001 [−0.0003, 0.0005] | 0.0101 | 31% |
| 2 | cortex | stationary | −0.0001 [−0.0007, 0.0005] | 0.0044 | 5% |
| 2 | VISp (n ≤ 80) | all | 0.0017 [0.0011, 0.0023] | 0.0087 | 46% |
| 2 | VISp | stationary | 0.0000 [−0.0005, 0.0005] | 0.0041 | 16% |

- In **all 16** cortex/V1 tests, the upper 95% CI of ε₀ lies below the ceiling prediction. Where ε₀ is positive at all, it is 2.5–110× smaller.
- Direct check: measured d′² = 167–187 at n = 120 already *exceeds* the uniform ceiling 4/σ̂_g² ≈ 100–110.

**F4. Rumyantsev's own data: there, gain behaves like a ceiling** (supplementary; Figs. 4–5; `results/rumyantsev_reanalysis_summary.csv`).
- Our estimator reproduces their saturation. Fitted asymptotes d′²∞ = 31–39 in 3 of 5 mice, matching their d′∞ ≈ 5.7.
- Gain is estimated from a disjoint set of their own neurons. Then:

| Mouse | ε₀ (gain) | σ̂_g²/4 | ε_real | share of ε explained by gain | asymptote, real → gain-normalised |
|---|---|---|---|---|---|
| L347 | 0.0126 | 0.0147 | 0.0306 | 41% | 33 → 56 |
| L362 | 0.0112 | 0.0091 | 0.0320 | 35% | 31 → 48 |
| L363 | 0.0045 | 0.0035 | 0.0259 | 17% | 39 → 47 |
| L354 | 0.0064 | 0.0058 | no saturation within n ≤ 400 | — | — |
| L355 | −0.0014 | 0.0076 | no saturation within n ≤ 300 | — | — |

- In 4 of 5 mice, ε₀ ≈ σ̂_g²/4, which is the ceiling regime.
- *Hypothesis, not yet tested:* calcium imaging adds a nearly uniform multiplicative factor, such as neuropil, z-motion or excitation-power fluctuations, that a uniform-coupling gain model fits. Spikes do not have such a factor.

**F5. Matched-window comparison** (cross-validated lower bound, 0–1.11 s, 45° direction pairs; their pairs are 60°).

| | mouse 1 | mouse 2 |
|---|---|---|
| VISp, n = 40 | 25 | 39 |
| VISp, n = 80 | — | 55 |
| cortex, n = 120 | 57 | 84 |

- Their asymptotes are d′² ≈ 33 (cumulative) and 16–20 (instantaneous).
- In the instantaneous window, VISp at n = 80 gives 13–17, which only *matches* theirs; pooled cortex at n = 120 gives 25–41.
- Theory note: private noise, such as calcium measurement noise, lowers information per cell but **not** the asymptote 1/ε.

**F6. Hierarchy and the LP result** (not robust yet).
- In mouse 1, LP showed real < shuffled at n = 100 (38 vs 56), an information-limiting signature. **This did not replicate in mouse 2** (real > shuffled).
- The hierarchy question waits for more mice.

**F7. Static gratings on the lab-9 session.**
- VISp saturates by n ≈ 40 (30° pairs: real 4.2 vs shuffled 7.2).
- Stimulus history explains only 0.6% of noise variance.
- Gain normalisation recovers part of the gap. This is a different regime (250 ms, back-to-back stimuli) and is left as a side observation.

## 5. I — Interpretation (provisional)

- **The ~10× "harmless" noise mode is the animal's brain-wide state gain.** It is harmless *because neurons couple to it heterogeneously*. With uniform coupling, the same gain would impose a hard ceiling of 4/σ_g² (T1–T3).
- **Ceiling vs tax depends on the measurement.**
  - In spiking populations, gain charges a proportional tax: 5–16% when stationary, 23–46% including running. It does not cap linear information.
  - In Rumyantsev's calcium data, the gain term matches the ceiling prediction and explains a sizeable share (17–41%) of their information limit.
  - This suggests that part of the reported "fundamental bound" may reflect how calcium measurements express shared gain. Genuine differential correlations would then be weaker than estimated.
- **Limits of our claim.** Our largest n is 120 per mouse, which is below their half-saturation n of about 500. So we cannot rule out a weaker ceiling in spikes at larger n. **We frame this as "ceiling vs tax", not "refuted".**

## 6. Plan

| # | Step | Status |
|---|---|---|
| 1 | Theory T1–T4 plus numerical check | done |
| 2 | Estimators (unbiased, cross-validated), validated by simulation | done |
| 3 | Pilot: 2 FC mice + lab-9 session + Rumyantsev re-analysis | done |
| 4 | Run 6 more wild-type FC mice (downloading) through `run_scaling.py`, `validate_cv.py`, `noise_modes.py` | running |
| 5 | Group statistics: paired test of ε₀ vs σ̂_g²/4 across mice; tax stationary vs all; bootstrap CIs for the Rumyantsev mice | next |
| 6 | Robustness: gain from non-visual areas only for T5 as well; 90°/135° pairs; drop the Poisson correction for calcium | next |
| 7 | **Ask the professor** whether the Rumyantsev re-analysis may appear as a supplementary figure | to do |
| 8 | Paper (5 pages, 4 figures: theory, gain mode, ceiling-vs-tax, scaling) + 10-min QDAFI talk | after 5 |

## 7. Risks and caveats

- **n ceiling.** With 75 trials per direction, the unbiased estimator needs n < 147. The cross-validated estimates are conservative. We make claims about ε only within the measured range.
- **The calcium-gain estimate.** Its Poisson correction assumes count noise. Deconvolved calcium is not Poisson, so σ̂_g² there is approximate (the direction of the bias is unclear). The near-identity in Fig. 4 should be tested with an alternative estimator, such as a factor model.
- **Gain normalisation is a nonlinear (divisive) readout.** It shows the information is *recoverable*, not that downstream areas use it.
- **Comparison with Rumyantsev.** Our stimulus is full-field rather than 50°; we record all layers rather than L2/3; mice differ. It is a comparison, not a replication.
- **Course rule.** The core uses only the class Allen dataset. The Rumyantsev re-analysis stays supplementary pending approval.

## 8. Files

- **Code (`src/`):**
  - `infolimit.py`: loader and estimators.
  - `run_scaling.py`, `validate_cv.py`, `noise_modes.py`, `summarize.py`: main analyses.
  - `gain_theory_check.py`, `pilot_static.py`, `rumyantsev_reanalysis.py`: theory check and pilots.
  - `make_pilot_figures.py`: figures.
- **Figures:** `figures/fig1_theory.png` … `fig5_rumyantsev_data.png` (PNG only).
- **Results:** `results/*.csv`.

## References

Rumyantsev 2020 was checked against the full text and Figs. 3–4. The other citations are from memory; check them before submission.

- Rumyantsev O.I. et al. (2020) Fundamental bounds on the fidelity of sensory cortical coding. *Nature* 580, 100–105.
- Moreno-Bote R. et al. (2014) Information-limiting correlations. *Nat. Neurosci.* 17, 1410–1417.
- Kafashan M. et al. (2021) Scaling of sensory information in large neural populations shows signatures of information-limiting correlations. *Nat. Commun.* 12, 473.
- Kanitscheider I., Coen-Cagli R., Kohn A., Pouget A. (2015) Measuring Fisher information accurately in correlated neural populations. *PLoS Comput. Biol.* 11, e1004218.
- Lin I.-C., Okun M., Carandini M., Harris K.D. (2015) The nature of shared cortical variability. *Neuron* 87, 644–656.
- Goris R.L.T., Movshon J.A., Simoncelli E.P. (2014) Partitioning neuronal variability. *Nat. Neurosci.* 17, 858–865.
- Stringer C. et al. (2019) Spontaneous behaviors drive multidimensional, brainwide activity. *Science* 364, eaav7893.
- Stringer C. et al. (2021) High-precision coding in visual cortex. *Cell* 184, 2767–2778.
- Siegle J.H. et al. (2021) Survey of spiking in the mouse visual system reveals functional hierarchy. *Nature* 592, 86–92.
