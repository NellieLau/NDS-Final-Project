# CLAUDE.md — NDS final project (Allen Neuropixels, information-limiting noise)

> Handoff document for Claude Code. K writes in a mix of Chinese and English; replies in Chinese + English technical terms are fine.
> Read this file first, then `notes/decisions.md` (decisions already made) and `src/smoke_test/` (code that already runs).

## 1. Course requirements (hard constraints)

- Course: Neural Data Science grad seminar (NYU DS-GA 3000). Partner: **Nellie** (pair project).
- Deliverable 1: **QDAFI-format paper, ≤5 pages (including figures)**, PDF submitted on Brightspace.
  - Q = Question; D = Do (what was done, **not** a description of the data); A = Analysis, written as relations between variables ("if X is …, then Y …"); F = Findings; I = Interpretation.
- Deliverable 2: **10-minute talk** (last class, QDAFI format).
- **Order (updated 2026-12-13)**: the Rumyantsev paper talk is **done**. Now: design and run the experiments first → give the 10 min talk → write the paper last.
- Grading: a clear question, a clear account of what was done, a clear answer (QDAFI; talk first, then paper).
- Must use **one dataset from class + methods taught in class** (decoding, regression, PCA / dimensionality reduction, shuffle controls, etc.). External data can at most be used for validation, and only after asking the professor.
- Course lab repo: https://github.com/stephenspivack/neuralDataScience

## 2. Data

- **Allen Brain Observatory — Visual Coding Neuropixels** (Labs 9–10 in class), session **715093703**, stimulus = **drifting gratings** (8 directions × 5 temporal frequencies, ~598 trials, 2 s each).
- ⚠️ The Lab 9–10 data are **not** in the course BigQuery (project `neural-ds-fe73`). BigQuery only has `mt_neuron` (Labs 1–3), `motor_neuron` (Labs 4–5) and `mouse_autism` (Labs 6–8). The Allen data must be fetched from Allen's public S3.
- Public S3 (no credentials, verified by the smoke test):
  - `https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache/session_715093703/session_715093703.nwb` (**2.86 GB**)
  - `.../visual-coding-neuropixels/ecephys-cache/units.csv` (51 MB), `channels.csv` (6.6 MB), `sessions.csv`
  - Equivalent: `aws s3 cp --no-sign-request s3://allen-brain-observatory/visual-coding-neuropixels/ecephys-cache/... .`
- Smoke-test unit counts (default QC: `isi_violations<0.5, amplitude_cutoff<0.1, presence_ratio>0.9` → 970 good units):

  | area | LGd | VISp | VISl | VISrl | VISpm | VISam | LP | (no VISal) |
  |---|---|---|---|---|---|---|---|---|
  | units | 84 | 62 | 50 | 85 | 53 | 34 | 146 | — |
  | valid trials | 598 | 543 | 598 | 598 | 598 | 513 | 543 | |

  There are also non-visual areas such as CA1 175, PO 77, DG 33, APN 29 (not used). The Lab 9/10 notebook turns the QC filter off by default (2073 units); we use the version with QC on — this must be stated clearly in the paper.
- `invalid_times` is **per-probe** (probeA and probeC have invalid segments) → the usable trials differ per area (513–598).
- Each trial uses the spike count in the 0.05–2.0 s window, converted to **Hz**; running speed is the mean over the same window.

## 3. Research question (confirmed by K)

**The direction of the noise (information-limiting correlations) sets the scaling law of population information with N.**

- Model: `1/I(N) = a/N + ε`, i.e. `I(N) = N / (a + εN)`, saturation `I∞ = 1/ε` (Moreno-Bote 2014; the fitting form of Kafashan 2021; Rumyantsev 2020's `(d′)² = s·n/(1+εn)` is the same form).
- Compare **real vs trial-shuffled** (a within-condition shuffle destroys noise correlations → in theory ε≈0 and I grows linearly).
- Treat the **running-speed gain (a Goris 2014-style shared gain)** as a *cancellable* shared noise: regress out running, then look at ε and the real/shuffle ratio.
- Compare ε and a along the **visual hierarchy** (LGd → VISp → VISl/VISrl → VISpm/VISam, plus LP).
- Story (preliminary version supported by the smoke test): "two kinds of shared noise": running gain = large but cancellable (it even makes real > shuffle); residual = small but information-limiting (ε>0).
- Gap: existing work on Allen NP (Siegle 2021, Akella 2025, Iyer 2022) has not fitted I vs N; the info-limit literature (Kafashan, Rumyantsev, Stringer) is mainly V1 2-photon and excludes / does not model running.

## 4. References

| Use | Paper |
|---|---|
| **Talk paper** (K = Person 2) | Rumyantsev et al. 2020 *Nature* 580:100, "Fundamental bounds on the fidelity of sensory cortical coding" (free manuscript: https://par.nsf.gov/servlets/purl/10291287). 10 mice, 8,029 neurons, ε≈0.0019, running trials excluded |
| Formula source | Kafashan et al. 2021 *Nat Commun* (PMC7817840): mouse V1, 8 dirs, `1/I = a/N + 1/I∞` |
| Theory | Moreno-Bote et al. 2014 *Nat Neurosci*, "Information-limiting correlations" |
| Counterpoint | Stringer et al. 2021 *Cell*, "High-precision coding in visual cortex" (argues no saturation in practice) |
| Gain noise | Goris, Movshon & Simoncelli 2014 *Nat Neurosci*, "Partitioning neuronal variability" (σ_G²) |
| Shared variability | Lin, Okun, Carandini & Harris 2015 *Neuron* (also predicts that some shared noise is harmful at particular angles — to be checked) |
| Same dataset | Akella et al. 2025 *Nat Commun* (Allen NP, variability / brain states) |
| Method | Kanitscheider et al. 2015 (bias-corrected linear Fisher information) |

Citation details (pages, DOIs) have not all been checked yet; verify each one before writing the paper.

## 5. Smoke-test results (run in the cloud; code in `src/smoke_test/`, results in `results/smoke_test/`)

- Bias-corrected linear Fisher (averaged over adjacent direction pairs, TF as nuisance) at **N=30**: real/shuffle = **1.09–1.31** (LGd 1.31, VISp 1.24, VISrl 1.23, VISl 1.19, LP 1.13, VISpm 1.10, VISam 1.09). That is, real > shuffle: the correlations appear to "help".
- **After regressing out running** the ratio ≈ 1.0 (0.97–1.13) → the advantage of real comes mainly from the running gain.
- I(N) fits (N up to min(n_units,100)): after regressing out running, **ε>0 in 5/6 areas** (RL is the exception, its CI includes 0), shuffle ε≈0; at large N shuffle overtakes real. LP has the largest ε (~0.019).
- CV LDA decoding (8 directions): real 0.50–0.73 > shuffle 0.46–0.66. Fano 4.7–7.5 (2 s window; high, check whether this is because the TFs are pooled).
- **Unresolved discrepancy**: the friend's (Xinyu's) V1 real/shuffle = **1.67**, ours = **1.24**; Xinyu's range is 1.20–1.67. Possible causes: naive vs bias-corrected, unit selection (responsive only?), window, whether TFs are separated, the definition of direction pairs, whether the QC filter is on, whether the 30 neurons are a fixed subset. Need Xinyu's code / settings to align.
- 1/ε extrapolates far beyond 34–146 neurons, so **I∞ can only be reported as an extrapolation**.

## 6. Pipeline (current version)

0. **Data**: download NWB + units/channels csv → `load_allen.py` → per-area `X (trials × units, Hz)`, `ori`, `tf`, `run`, `valid` → `allen_dg.npz`.
1. **QC / sanity**: unit counts per area, per-area valid trials, tuning curves, running distribution (fraction stationary).
2. **Decoding baseline**: CV LDA (shrinkage) real vs within-condition shuffle (label shuffle as chance).
3. **Fisher information**: bias-corrected linear Fisher, adjacent-direction pairs; real vs shuffle at fixed N.
4. **I(N) curves**: random neuron subsets, N grid, real / shuffle / running-removed; fit `N/(a+εN)` vs linear (ΔAIC), bootstrap CI on ε.
5. **Noise geometry**: angle between noise PC1 and the signal direction, noise variance along Δμ (real vs diag), PC1 vs the gain direction; Goris σ_G² per area.
6. **Hierarchy comparison**: ε, a, ratio, σ_G² vs area (the hierarchy score can be taken from Siegle 2021).
7. **Write-up**: QDAFI paper + figures + talk.

## 7. Questions for you (Claude Code) to think through and improve

1. **Fisher bias with few trials**: each direction pair has ~120–150 trials (including 5 TFs), so `N/T` is not small at N up to 100. Is the Kanitscheider correction enough? Should we use only one TF (fewer but cleaner trials)? Use simulation (surrogates with known ε) to verify that the estimator is unbiased at our N/T.
2. **Extrapolating 1/ε**: with only 34–146 neurons, the CI on ε is wide. Options: report only ε and its CI, not I∞; or use a decoder-based / cross-validated estimator as a check; or switch to a measure that needs no extrapolation, such as "the point where the real and shuffle curves separate".
3. **Multiple sessions**: use only 715093703, or add other Allen sessions (more areas, more neurons, across-session stats possible)? **Waiting for the professor's reply** (email sent). Write the code to be session-agnostic.
4. **Running-regression method**: currently a single linear regression of the residuals on speed. Alternatives: a multiplicative gain model (the affine model of Goris / Lin 2015), splitting into running/stationary (Rumyantsev simply excludes running), pupil as another state variable. Does ε change across methods?
5. **Decoder vs Fisher info**: Fisher is local (adjacent 45°) and linear; decoding accuracy is global. Which should be the paper's main measure? At least do a consistency check. Check whether 45° is too coarse for Fisher (a local approximation).
6. **Statistics**: subsets are not independent (the same neurons are drawn repeatedly) → the SD is not an SE. Use a bootstrap over trials (resampling within condition) for the CI on ε; compare areas with permutation / bootstrap differences. Fit with weighted least squares, or fit on 1/I?
7. **Friend's 1.67 vs 1.24**: design an alignment experiment that changes one setting at a time to see which one moves the V1 ratio the most.
8. **Lin 2015's prediction**: shared noise is harmful at certain angles; check whether the ratio changes with the direction difference (45° vs 90°).
9. **Figure plan (≤5 pages, about 4 figs)**:
   - Fig 1: data + method schematic (areas, gratings, real vs shuffle schematic).
   - Fig 2: I(N) curves real / shuffle / running-removed (one panel per area, or VISp as the representative + the rest as insets).
   - Fig 3: the running gain explains real>shuffle (ratio before/after, σ_G²).
   - Fig 4: ε (± CI) across the hierarchy.

## 8. First step (✅ done 2026-12-13, see `results/stage0_repro/`)

Actual location: project root = `/scratch/qt2113/NeuralDataScience/` (not nds_final), env = `.venv/` (Python 3.13 venv, use `.venv/bin/python -I`), data in `data/allen/`. The 970 units and the table all match; `analysis_allen.py` reproduces the 471 numbers of the smoke JSON with 0 differences.

On the NYU **torch** HPC:

1. Create the project directory in `/scratch/$USER/nds_final/` (the home quota is small, so put data and env on scratch; scratch has a purge policy, so back up the code with git).
2. Create a Python env (conda / venv, as NYU HPC recommends): `numpy scipy pandas h5py scikit-learn matplotlib`.
   - **AllenSDK is optional**: it pins old dependency versions and conflicts easily; the smoke test did not use it, reading the NWB with h5py + the csv files is enough. If you install it, use a separate env.
3. Download the data to `/scratch/$USER/nds_final/data/allen/` (2.86 GB; run large downloads in a compute job or on a data-transfer node, don't get stuck on the login node):
   ```bash
   BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
   mkdir -p data/allen && cd data/allen
   wget -c $BASE/units.csv $BASE/channels.csv $BASE/sessions.csv
   wget -c $BASE/session_715093703/session_715093703.nwb
   ```
4. Verify: `python -I src/smoke_test/load_allen.py data/allen/session_715093703.nwb data/allen/units.csv data/allen/channels.csv data/allen/allen_dg.npz`, and confirm the output gives **970 good units** and the per-area counts / valid trials in the table above. If they don't match, stop and investigate first.
5. Then run `analysis_allen.py` and confirm it reproduces the numbers in `results/smoke_test/res_allen.json` (random seed 0).
   - Note: `curves_running.py` hard-codes `allen_dg.npz` and reads `analysis_allen.py` from the cwd; change these to arguments.

## 9. Suggested project layout

```
nds_final/
├── CLAUDE.md              # this file
├── docs/                  # course requirements, QDAFI guide, paper notes, friend's doc
├── notes/decisions.md     # decisions made + dates (append-only)
├── src/
│   ├── smoke_test/        # original smoke-test code (unchanged, kept as reference)
│   └── ...                # main pipeline (refactored modules)
├── results/smoke_test/    # smoke-test JSON (to check the reproduction against)
├── data/ -> /scratch/...  # not in git
└── figures/
```

Working habits: log every analysis decision (window, QC, estimator, fitting method) as one line in `notes/decisions.md`; use `sbatch` for large computations; save results as JSON, separately from the scripts that make the figures.

## 10. Current code and results (after the 2026-12-19 clean-up)

The full state before the clean-up is in git commit `503bf16` (smoke test, stage-0 reproduction, old templates, the A/B/C comparison page and logs are all there). The `src/smoke_test/` mentioned in §5/§8 above has been removed.

| Step | Code | Output |
|---|---|---|
| Data | `src/nds/download_allen.sbatch`, `src/saturation/load_allen.py`, `run_session.sbatch` | `results/saturation/dg_<sid>.npz` |
| Saturation baseline (prerequisite) | `src/saturation/saturation.py`, `summarize.py`, `sim_power.py`, `d2_sim.py` + `d2_summary.py` | `results/saturation/`, `results/d2/` |
| Experiments A/B/C | `src/exp_factors/` (incl. `common.py`), `src/exp_merged/`, `src/exp_original/` | `results/exp_*` |
| ĝ reliability, E1 calibration | `src/calib/` | `results/calib/` |
| Mechanism / geometry | `src/mech/` (fan, fan_null, three_methods, plane, geom_eps) | `results/mech/` |
| Page data | `src/nds/site/make_results_data.py` → `make_fig_data.py` → `add_three_data.py` | `src/nds/site/main_data.json` |
| Figures | `src/nds/site/make_site_figs.py` (prerequisite, SQ1, schematics, supplementary), `make_ana_figs.py` (A, SQ2, SQ3; also reads Nellie's repo `allen_bo11_k/results/prof`) | `docs/site/figs/*.png/svg/pdf`, `ana_numbers.json` |
| Pages | `src/nds/site/build_plan_page.py` + `plan_v3_template.html` (Chinese; kept locally, not in the repo) / `plan_v3_en_template.html` (English) | `docs/site/nds_plan.html`, `nds_plan_en.html` |
| Paper SQ3 c (Typst) | `notes/typst_sq3c_prompt.md` | — |
