> **Earlier work, not the submitted analysis.** This was the original README of the repository (Functional Connectivity sessions, 8 + 6 mice, H1–H3), kept as of commit b12a0ab (2026-12-13). On 2026-12-19 it moved here with all FC code and outputs, unchanged except for the notes on the orthogonality direction (added 2026-12-13, previously uncommitted) and three link fixes. Paths below are relative to this folder (`extended/fc_dataset/`). The submitted analysis and the grader overview are in the top-level [`README.md`](../../README.md).

# Ceiling or tax? What a shared gain does to the information in mouse visual cortex

**Neural Data Science (NYU, Fall 2026), final project.** A multi-area Neuropixels test of Rumyantsev et al. (2020, *Nature* 580:100–105), "Fundamental bounds on the fidelity of sensory cortical coding".

- **Author:** Xinyu. **Started:** 2026-12-03.
- **Status (2026-12-13):** research scope **frozen**; validation complete on 8 mice; paper and talk not yet written.
- **Start here:** [`reports/final_research_report.md`](reports/final_research_report.md), the final research report. It contains the frozen question and hypotheses H1–H3, the QDAFI framework, hypothesis-by-hypothesis evidence, statistics, limitations, and an explicit list of what is and is not established.
- **Earlier full write-up:** [`reports/proposal_v2.md`](reports/proposal_v2.md). It covers the 8-mouse findings F1–F6 below, plus the κ law and calcium comparison, which are now supplementary.
- **All derivations:** [`docs/derivations.md`](docs/derivations.md).
- **New direction (2026-12-13), H1 and orthogonality:** [`reports/orthogonality_research_report.md`](reports/orthogonality_research_report.md).
  - **Question:** can multiplicative gain explain why the dominant noise mode is nearly orthogonal to the orientation signal?
  - **Method:** pre-registered three-stage analysis; the pre-registration is [`reports/orthogonality_preregistration.md`](reports/orthogonality_preregistration.md).
  - **Code:** `src/orth_cache.py`, `src/orthogonality.py`, `src/orthogonality_stats.py`, plus diagnostics.
  - **Outputs:** `results/orthogonality/` and `figures/orthogonality/`.
  - **Scope:** H2, H3 and the ceiling are set aside for this direction. The final report is unchanged.

---

## Contents

1. [Motivation and question](#1-motivation-and-question)
2. [Key findings](#2-key-findings)
3. [Methodology](#3-methodology)
4. [Limitations and open problems](#4-limitations-and-open-problems)
5. [Repository layout](#5-repository-layout)
6. [Reproducing everything](#6-reproducing-everything)
7. [Guide to the results files](#7-guide-to-the-results-files)
8. [Next steps for the team](#8-next-steps-for-the-team)
9. [Course context and rules](#9-course-context-and-rules)
10. [Data provenance and licences](#10-data-provenance-and-licences)
11. [Log](#11-log)
12. [References](#12-references)

---

## 1. Motivation and question

Rumyantsev et al. imaged 1,000–2,000 layer-2/3 V1 neurons and reported three things:

1. **Linear information saturates.** It follows 1/d′² = a/n + ε, with d′ ≈ 5.7 for ±30° gratings, which they argued is a fundamental bound on cortical coding.
2. **The largest noise mode is ~10× larger than the rest**, yet nearly orthogonal to the signal, and so harmless.
3. **Weaker modes aligned with the signal set the bound.**

They did not identify what the large mode is. Stringer et al. (2021), using the same technique, found no such saturation. Rumyantsev's Discussion explicitly calls for multi-area recordings under varying behavioural state, which is exactly what the Allen Neuropixels dataset (our course dataset) provides.

**Our question.**

> Is the shared variability in mouse visual cortex a *ceiling* on linear information about grating direction, or only a *tax*? What is its largest component, and what decides between ceiling and tax?

**Why a gain matters.** A shared multiplicative gain η that scales every neuron's response is the textbook candidate for the large mode (Goris et al. 2014; Lin et al. 2015). The identity ½(μ_Aμ_Aᵀ + μ_Bμ_Bᵀ) = mmᵀ + ¼ΔΔᵀ shows that such a gain creates an exact information-limiting ("differential") correlation along the signal direction Δ. So whether the gain mode is harmless or bound-setting is a precise, testable question.

**Frozen question and hypotheses (2026-12-13).** These supersede the broader framing above; nothing below is retracted.

> Does heterogeneity in neuronal gain coupling weaken the information-limiting effects of shared neural variability?

- **H1.** The dominant noise mode is associated with brain-wide shared gain.
- **H2.** Uniform multiplicative gain imposes a theoretical ceiling on linear discriminability.
- **H3.** Heterogeneous gain coupling can weaken this ceiling effect.

**Verdicts** (details in the final report):

- **H1:** supported, on independent trial halves, in 8/8 mice and in the 6 validation mice.
- **H2:** verified as a theorem; its assumptions are identified.
- **H3:**
  - supported as a mechanism (controlled surrogates, 8/8 mice);
  - in real data, the uniform ceiling is rejected (8 mice, p = 0.027; validation mice alone p = 0.078);
  - attribution to the *measured* heterogeneity is inconclusive.

The κ law, spike thinning and the calcium comparison are optional supplementary material only.

## 2. Key findings

These are 8 Allen functional-connectivity mice. Unless stated otherwise: contrast 0.8, all trials, 45° direction pairs, and "cortex" means the 7 visual-cortical areas pooled. Group statistics are across mice (Wilcoxon signed-rank tests; bootstrap over mice for the median).

**F1. The largest noise mode is a brain-wide multiplicative gain** (`figures/fig2_gain_mode.png`).

- The gain is read out *only* from hippocampus, midbrain and non-visual thalamus.
- Its loading vector aligns with cortex's top noise eigenvector at **|cos| = 0.97** (median, n = 100). A trial-permutation null gives 0.49 (p = 0.004, 8/8 mice).
- This top mode carries ~40% of noise variance but < 0.5% of d′².
- The gain tracks running speed (r = 0.82).

**F2. The pipeline finds a ceiling when one exists** (positive control).

- Each recording's own gain is removed and a synthetic gain is re-injected, keeping the real noise.
- With uniform coupling the pipeline recovers φ ≈ 0.8–1.0, and the direct ceiling ratio R never exceeds 1 (8/8 mice).
- With heterogeneous coupling φ falls monotonically (φ ≈ 0.1 at CV_β = 1.5).

**F3. In spikes, the uniform-gain ceiling is rejected** (`figures/fig3_ceiling_test.png`, `figures/fig4_eps0_vs_ceiling.png`).

- **Extrapolation test.** The realized fraction of the ceiling is:
  - φ = 0.14 [0.06, 0.22] with the gain taken from the same area: 8/8 mice below the ceiling, p = 0.004;
  - φ = 0.04–0.05 with gain from outside or non-visual references: p = 0.008.
  - This holds at 90° and 135° separations and at low contrast.
- **Direct test, no extrapolation.** Any uniformly gain-modulated population must satisfy d′² ≤ 4/σ_g² at every n. Cortical populations of 100 units exceed it:
  - R = d′²σ_g²/4 = 1.46 (median), R > 1 in 7/8 mice, Wilcoxon p = 0.027 (0–2 s window);
  - the uniform-gain surrogate built from the same recordings stays below 1 in 8/8 mice.
- The tax on information at n = 120 is 22–39%, depending on the reference.

**F4. In Rumyantsev's calcium data, gain behaves like a ceiling.** φ ≈ 1 in 4 of 5 mice (`figures/fig4_eps0_vs_ceiling.png`, `figures/figS1_rumyantsev_data.png`).

**F5. A closed-form law explains both regimes** (`figures/fig5_kappa_law.png`; derivation in `docs/derivations.md` §T6):

$$\frac{1}{d'^2_{\rm real}(n)}=\frac{1}{I_0(n)}+\frac{b^2\sigma_g^2/4}{1+\kappa(n)},\qquad \kappa(n)=\frac{\mathrm{CV}_\beta^2\,b^2\sigma_g^2\,I_0(n)}{4}$$

- **κ ≪ 1:** a ceiling (calcium, κ ≈ 0.09).
- **κ ≫ 1:** unbounded growth with a fixed tax of 1/(1 + CV_β²) (spikes, κ ≈ 4).
- **Thinning.** Binomially thinning the spikes lowers κ and moves φ from 0.04 through 0.25 and 0.73 to 0.84 (p = 1 → 0.3 → 0.1 → 0.05). The κ law, with **no free parameters**, predicts 0.13 → 0.32 → 0.59 → 0.74, and 0.93 for calcium (measured 1.04).

**F6. Spiking cortex exceeds the calcium asymptote with ≤ 120 units.** In Rumyantsev's own 0–1.11 s window, the cross-validated lower bound is d′² = 65 (median; range 44–96), against their asymptote of ≈ 33 (`figures/figS2_estimator.png`).

**Interpretation.**

- The "harmless" large noise mode is the animal's brain-wide state gain. It is harmless *because neurons couple to it heterogeneously* (CV_β ≈ 1–2).
- Whether that gain is a ceiling or a tax is not fixed by the circuit. It is set by κ: heterogeneity × gain variance × information.
- Calcium imaging, with its lower per-neuron information, sits in the ceiling regime. Spikes sit in the tax regime.
- So part of the reported "fundamental bound" is the gain term in its low-κ regime. Our data do not rule out other genuine limits; see §4.

## 3. Methodology

**Data.**

- **Course dataset: Allen Brain Observatory, Visual Coding – Neuropixels.** 8 functional-connectivity sessions, all wild-type males, P108–P142.
  - Stimulus block `drifting_gratings_75_repeats`: 4 directions × 2 contrasts × 75 repeats, 0.04 cpd, 2 Hz, 2 s. This is essentially Rumyantsev's stimulus.
  - Units pass Allen QC and fire at ≥ 0.5 Hz: 188–391 cortical and 303–569 non-visual units per mouse.
- **Course lab-9 session 715093703:** static-grating side pilot.
- **Comparison dataset: Rumyantsev's own data** (Zenodo 12522419). Used only as the calcium comparison regime; every core analysis uses the course dataset.

**Estimators** (full statements in `docs/derivations.md` §E):

| quantity | estimator | code |
|---|---|---|
| linear information d′² | bias-corrected (Kanitscheider et al. 2015); cross-validated Ledoit–Wolf lower bound as a check | `infolimit.dprime2`, `validate_cv.py` |
| trial gain ĝ_t | summed reference spikes ÷ summed leave-one-out condition means; reference disjoint from decoded units (outside / non-visual / complement) | `infolimit.gain_estimate` |
| gain variance σ_g² | split-half covariance Cov(ĝ₁, ĝ₂), model-free, also valid for calcium; estimation noise Var δ | `infolimit.gain_variance_split` |
| coupling b, CV_β | per-neuron regression on ĝ; attenuation-corrected mean; split-trial covariance for the true heterogeneity | `infolimit.coupling_cv_split`, `complement_coupling.py` |

**Tests.**

1. **T5 (extrapolation).**
   - Fit Δ_g(n) = 1/d′²_real − 1/d′²_gain-normalized = ε₀ + c/n.
   - Uniform coupling predicts ε₀* = ((2b − 1)σ_g² − Var δ)/4.
   - Report **φ = ε₀/ε₀\***: ≈ 1 means a ceiling, ≈ 0 a tax.
2. **T3 (direct).**
   - R = d′²(n)σ_g²/4 must stay ≤ 1 under uniform coupling.
   - Measured with the complement reference (b = 1), with a trial jackknife.
3. **κ law (zero parameters).**
   - From the measured σ_g², Var δ, b, CV_β and d′²_norm(n), predict d′²_real(n), the tax and φ.
   - d′²_real is never used in the prediction.

**Controls.**

- Real-noise surrogates with known injected gain (positive control).
- Three gain references; all trials vs stationary trials (wheel < 0.5 cm/s); contrasts 0.8 and 0.1; separations of 45°, 90° and 135°.
- Two windows: 0–2 s (main) and Rumyantsev's 0–1.11 s.
- Binomial spike thinning, which lowers SNR and preserves the multiplicative gain exactly.
- Noise-eigenmode decomposition d′² = Σ_α (Δ·e_α)²/λ_α (Rumyantsev Fig. 4), with a trial-permutation null.

## 4. Limitations and open problems

- **Population size.** n ≤ 120 per mouse (75 trials per direction; the unbiased estimator needs ν > n + 1). The uniform-gain surrogate shows that the estimator does not cross the ceiling spuriously at this n/ν (R ≤ 0.89 in 8/8 mice).
- **Window dependence.** The direct ceiling violation is significant at 0–2 s but **not** in Rumyantsev's 0–1.11 s window (p = 0.074; 6/8 mice with R > 1).
- **The κ law is first-order.** It assumes coupling independent of information weights and uses the unweighted CV_β.
  - It agrees at the level of class medians. Per condition the agreement is moderate: r = 0.54 for φ, 0.75 for the tax.
  - **It fails in the stationary state** (measured φ ≈ 0.02 vs predicted 0.34, outside reference). One hypothesis is a cortex-internal gain in quiet wakefulness that the brain-wide reference misses.
  - **It misses session 778240327.** That mouse's cortex is weakly coupled to the brain-wide gain (b = 0.23); with the complement reference the law predicts φ ≈ 0, measured 0.49.
- **Per-mouse φ CIs** come from a neuron-subset bootstrap and are conditional on the recorded trials. Across-mouse tests are the primary inference.
- **Calcium comparison.** The stimulus is full-field rather than 50°, recordings span all layers rather than L2/3, and the mice differ. It is a comparison, not a replication. Mouse L355 does not fit.
- **LP and LGd** have too few units in most mice. LP results were inconsistent, so they are excluded from the claims.
- **Gain normalization is a divisive readout.** It shows information is recoverable, not that downstream areas use it.
- **References.** Except Rumyantsev 2020, citations have not yet been checked against the originals.

## 5. Repository layout

```
NDS-final-project/
├── README.md                   this file
├── AGENTS.md                   standing rule: figures are PNG only
├── requirements.txt            dependencies (minimum versions)  [repo root, ../../]
├── requirements-lock.txt       exact versions that produced the results  [repo root, ../../]
├── scripts/
│   └── download_data.py        downloads + verifies all raw data into data/raw/
├── docs/
│   └── derivations.md          full mathematical derivations (T1–T6, estimators, tests)
├── reports/
│   ├── final_research_report.md  FINAL report (frozen H1–H3): evidence table, statistics, established vs not
│   ├── proposal_v2.md          8-mouse write-up (findings F1–F6, κ law, calcium comparison)
│   └── proposal_v1.md          2-mouse pilot (historical)
├── references/                 course guidance; professor's recommended-paper notes (docx)  [now ../references/]
├── src/                        all analysis code (see table below)
├── results/                    every number in the reports (CSV/TXT, ~170 MB)
├── figures/                    paper figures (PNG); final/ = final-report figures F1–F4; archive_v0_2mice/ = pilot figures
├── data/                       raw/ interim/ processed/ (git-ignored; filled by the download script)
└── notebooks/                  (empty)
```

**`src/`: the current pipeline.**

| script | role |
|---|---|
| `infolimit.py` | NWB loader (h5py, no AllenSDK), QC, area lists, d′² estimator, gain/coupling estimators |
| `run_scaling.py` | d′² vs n per area: real, trial-shuffled, gain-normalized; gain statistics (one condition per call) |
| `run_session.sh` | **per-mouse driver**: all 15 scaling conditions plus every per-mouse analysis below |
| `validate_cv.py` | unbiased vs cross-validated d′²; Rumyantsev's three windows |
| `noise_modes.py` | noise-eigenmode decomposition and gain-mode identification |
| `complement_coupling.py` | coupling heterogeneity relative to the group's own gain |
| `surrogate_control.py` | real-noise surrogates with injected uniform/heterogeneous gain |
| `ceiling_test.py` | direct ceiling test R with trial jackknife (real data and uniform surrogate) |
| `summarize.py` | per-mouse φ, tax, R; across-mouse statistics |
| `summarize_controls.py` | surrogate sweep, ceiling-test and noise-mode summaries |
| `kappa_test.py` | zero-parameter κ-law test across all datasets |
| `rumyantsev_reanalysis.py` | the same tests on Rumyantsev's calcium data |
| `make_figures.py` | all paper figures (fig1–fig5, figS1–figS2) |
| `h_validation.py` | final validation per mouse: H1 split-half test; H3 estimator comparison (bias-corrected vs cross-validated); label-permutation leakage check |
| `h2_theory_validation.py` | H2: exact checks of T1–T3 on random instances, assumption violations, estimator calibration with known truth (no data needed) |
| `final_stats.py` | across-mouse statistics for H1–H3 (all 8 and the 6 validation mice), saturation vs ceiling, pre-specified v1 tests |
| `make_final_figures.py` | final-report figures `figures/final/F1–F4` |
| `kappa_closed_form_check.py` | κ law vs exact linear algebra (no data needed) |
| `gain_theory_check.py`, `phi_theory.py` | numerical checks of T1–T4; analytic φ curves (clipped β ≥ 0; superseded by the κ law) |

**`src/`: legacy, kept for the record.**

| script | note |
|---|---|
| `pilot_static.py` | lab-9 static-grating pilot (finding F8 in proposal_v2) |
| `nwb_io.py`, `feasibility.py`, `fisher_check.py` | Dec-3 feasibility study; uses the biased plug-in estimator, **superseded** |
| `make_pilot_figures.py` | 2-mouse pilot figures; reads outputs now in `results/archive_v0/`, **superseded** by `make_figures.py` |

## 6. Reproducing everything

**Requirements.**

- Python ≥ 3.11 (results were produced with CPython 3.14.7 on macOS).
- ~25 GB free disk space for the raw data.
- No AllenSDK needed.

```bash
git clone https://github.com/NellieLau/NDS-Final-Project.git
cd NDS-Final-Project
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt          # or requirements-lock.txt for the exact versions
```

**Step 1: get the data.** Downloads resume after interruptions, and each file is verified by size (and by MD5 for the calcium data).

```bash
.venv/bin/python scripts/download_data.py --all            # 8 Allen sessions + lab-9 + Rumyantsev (~25 GB)
# or in pieces:
.venv/bin/python scripts/download_data.py --allen --sessions 766640955   # one mouse (~2.9 GB) to try things out
.venv/bin/python scripts/download_data.py --rumyantsev                   # calcium data (~0.28 GB)
.venv/bin/python scripts/download_data.py --all --check                  # verify what is on disk
```

**Step 2: per-mouse pipeline** (a few minutes per mouse on a laptop):

```bash
for f in data/raw/allen_fc/session_*.nwb; do zsh src/run_session.sh "$f"; done
```

- `run_session.sh` uses zsh syntax and expects the virtualenv at `.venv/`.
- It writes `results/scaling/`, `results/surrogate/`, `results/ceiling/`, `results/<id>_noise_modes.*` and `results/<id>_validate_cv.csv`.

**Step 3: calcium comparison.**

```bash
.venv/bin/python src/rumyantsev_reanalysis.py
```

**Step 4: across-mouse statistics and figures.** Run these in this order:

```bash
.venv/bin/python src/summarize.py            # -> results/summary_per_mouse.csv, summary_group.csv
.venv/bin/python src/summarize_controls.py   # -> results/surrogate/summary_*.csv, results/ceiling/summary_ceiling.csv, noise_modes_per_mouse.csv
.venv/bin/python src/kappa_test.py           # -> results/kappa_test.csv
.venv/bin/python src/make_figures.py         # -> figures/*.png   (fig 2 reads session 766640955)
```

**Step 5: final validation** (frozen hypotheses; `reports/final_research_report.md`):

```bash
for f in data/raw/allen_fc/session_*.nwb; do .venv/bin/python src/h_validation.py "$f"; done   # -> results/validation/
.venv/bin/python src/h2_theory_validation.py   # -> results/validation/h2_*   (no data needed, ~3 min)
.venv/bin/python src/final_stats.py            # -> results/final/*.csv, final_stats.txt
.venv/bin/python src/make_final_figures.py     # -> figures/final/F1–F4
```

**Theory checks (no data needed):**

```bash
.venv/bin/python src/kappa_closed_form_check.py
.venv/bin/python src/gain_theory_check.py
```

**Notes.**

- Random seeds are fixed throughout, so reruns reproduce the committed CSVs up to floating-point noise.
- The lab-9 pilot reads `data/raw/lab9/ecephys_session_715093703.nwb`; set `LAB9_NWB=/path/to/file.nwb` to override.
- Session 778240327 has fewer than 25 stationary trials per direction, so its stationary conditions are skipped by design.

## 7. Guide to the results files

| file | content |
|---|---|
| `results/scaling/<id>_c<contrast>_<state>_<ref>[_thin<p>]_scaling.csv` | one row per (area group, n, random subset, direction pair): unbiased d′² for `real`, `gnorm` (gain-normalized), and `shuf` (trial-shuffled, outside reference only) |
| `results/scaling/..._gain.csv` | per area group: σ_g² (split-half), Var δ, Poisson σ_g², mean coupling, CV_β, split-half r, gain–running correlation |
| `results/scaling/<id>_complement_coupling.csv` | b and CV_β relative to the group's own gain |
| `results/summary_per_mouse.csv` | per mouse × condition: ε₀ (with CI), ε₀*, φ (with CI), tax, R, d′² at n_max, b, σ_g² |
| `results/summary_group.csv` | across mice: median φ with CI, mice below the ceiling, Wilcoxon p, median R, tax range |
| `results/surrogate/` | surrogate d′² curves, per-mouse summary (`summary_surrogate.csv`), sweep summary (`summary_surrogate_group.csv`) |
| `results/ceiling/` | per-mouse direct-test R with jackknife SE/CI for 3 configurations (`t2_n100` is primary); `summary_ceiling.csv` |
| `results/kappa_test.csv` | per condition: κ(n_max), measured vs predicted φ, tax and d′²_real; curve error |
| `results/<id>_noise_modes.csv`, `noise_modes_per_mouse.csv` | λ₁ share, \|cos(e₁, gain)\|, null, mean direction, signal share |
| `results/<id>_validate_cv.csv` | unbiased vs cross-validated d′² in three windows |
| `results/rumyantsev_reanalysis*.csv` | the calcium analysis (per n and per-mouse summary) |
| `results/phi_theory*.csv` | analytic φ curves (older model, clipped β) |
| `results/715093703_static_pilot*.csv` | lab-9 static-grating pilot |
| `results/archive_v0/` | 2-mouse pilot outputs (historical; used by `proposal_v1.md`) |
| `results/validation/<id>_h1_splithalf.csv` | H1 split-half: \|cos(e₁ᴬ, c_gainᴮ)\|, null, mean direction, reliabilities, held-out variance, ρ(loading, rate); per split × subset × window × group |
| `results/validation/<id>_h3_estimators.csv`, `<id>_leakage.csv` | bias-corrected and cross-validated d′² with σ_g² (real and uniform surrogate); label-permutation d′² |
| `results/validation/h2_*` | exact-theory instances and estimator calibration with known truth |
| `results/final/` | across-mouse tables used by the final report (`final_stats.txt` is the complete printout) |

Conventions:

- `ref` is the gain reference (`outside`, `nonvisual`, `complement`, with an optional `_thin<p>`).
- `state` is `all` or `still`. `sep` is the direction separation in degrees.
- `group` is an Allen area acronym or `CTX` (all 7 visual-cortical areas).

## 8. Next steps for the team

The research scope is frozen (2026-12-13). No new hypotheses, frameworks or directions.

1. **Write the paper** from `reports/final_research_report.md`. QDAFI style, ≤ 5 pages including figures. Suggested figures (report §13):
   - theory: F2a + `fig1_theory`;
   - H1: F1;
   - ceiling test: `fig3_ceiling_test` + F3a;
   - heterogeneity and saturation: F3b–c + F4b.
2. **Prepare the 10-minute talk.** Arc: Q → H1 → H2 → H3 → what is and is not established (report §11).
3. **Before submission:** verify all references against the originals.
4. **Not planned** (scope freeze): extending the κ law, thinning or calcium analyses, which stay supplementary; the stationary-state discrepancy; new datasets.

**Working conventions.**

- Figures are PNG only.
- State conclusions as formulas, as the professor prefers.
- Keep `data/` out of git.
- Rerun `summarize.py` → `summarize_controls.py` → `kappa_test.py` → `make_figures.py` after any pipeline change.

## 9. Course context and rules

- **Paper:** QDAFI-style, **≤ 5 pages including figures**, PDF uploaded to Brightspace.
- **Presentation:** QDAFI-style, **10 minutes**, in the last class session.
- **Team:** pairs or solo.
- **Data:** one of the datasets introduced in class, or your own data. The core here is the class dataset (Allen Visual Coding – Neuropixels, lab 9). Additional datasets are not prohibited, so Rumyantsev's data serve as a comparison.
- **Methods:** one or more methods from class (dimension reduction, regression, decoding).
- **Graded on:** clarity of the question, of what was done, and of the answer.
- Full guidance: [`references/course-project-guidance.md`](../references/course-project-guidance.md) and [`references/course_datasets_and_methods.md`](../references/course_datasets_and_methods.md).

| QDAFI section | what it answers |
|---|---|
| **Q — Question** | What exactly is asked, and why it is interesting. |
| **D — Data** | Dataset, source, what a trial/unit is, preprocessing, n. |
| **A — Analysis** | The tests, models and decoders, and why they answer the question. |
| **F — Findings** | The results and the figures that carry them, without interpretation. |
| **I — Interpretation** | Meaning, caveats, and the next experiment. |

## 10. Data provenance and licences

Raw data are **not** stored in this repository; `scripts/download_data.py` fetches them.

| dataset | source | used for |
|---|---|---|
| Allen Visual Coding – Neuropixels, functional-connectivity sessions 766640955, 767871931, 768515987, 771160300, 771990200, 774875821, 778240327, 778998620 | public AWS bucket `allen-brain-observatory/visual-coding-neuropixels/ecephys-cache/` (Allen Institute terms of use) | all core analyses |
| Allen Visual Coding – Neuropixels, session 715093703 (course lab 9) | same bucket | static-grating pilot |
| Rumyantsev et al. 2020 data, `AllOlegData_30Deg.mat` | Zenodo record 12522419, CC BY 4.0 | calcium comparison regime |

All files were downloaded on 2026-12-13 and verified by size (and MD5 for Zenodo); the script checks the same values.

## 11. Log

- **2026-12-03.** Project scaffolded; course guidance saved. Feasibility study on the lab-9 session (plug-in estimator, later superseded).
- **2026-12-13.** New direction after reading Rumyantsev 2020 in full: gain-ceiling theory (T1–T5), unbiased and cross-validated estimators; pilot on 2 FC mice, the lab-9 session and Rumyantsev's Zenodo data (`reports/proposal_v1.md`).
- **2026-12-13.** All 8 mice processed. Added:
  - the b-adjusted ceiling prediction;
  - the direct ceiling test with trial jackknife;
  - real-noise surrogate controls;
  - the closed-form κ law with a zero-parameter test;
  - rebuilt figures.

  The Rumyantsev re-analysis moved into the main paper as the comparison regime (`reports/proposal_v2.md` §9).
- **2026-12-13.** Repository published: download script, pinned dependencies, derivations document, this README. The lab-9 NWB path is now configurable (`LAB9_NWB`); no analysis changed.
- **2026-12-13.** Scope frozen to H1–H3. Final validation round, all new code and outputs, nothing earlier modified:
  - H1 split-half test;
  - H2 exact checks and estimator calibration with known truth;
  - bias-corrected vs cross-validated comparison;
  - label-leakage permutation test;
  - saturation vs ceiling analysis;
  - across-mouse statistics for all 8 mice and the 6 validation mice separately;
  - pre-specified v1 tests on the validation mice.

  Written up in `reports/final_research_report.md`, with figures in `figures/final/`.
- **2026-12-13.** Redirected to H1 and its link to Rumyantsev's orthogonality observation. Pre-registered, staged, all new code and outputs, nothing earlier modified.
  - **Stage 1:** in cortex, e₁ is about 81° from the signal, yet 2.5× *more* aligned than a random direction. VISp stopped at Stage 1 by rule.
  - **Stage 2:** "e₁ is the multiplicative mode" is not supported, although units are multiplicative.
  - **Stage 3:** cancellation is incidental, and coupling is unrelated to stimulus preference. One post-hoc leakage correction was made to 3a.
  - Written up in `reports/orthogonality_research_report.md`.

## 12. References

Rumyantsev 2020 was checked against the full text; verify the others before submission.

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
