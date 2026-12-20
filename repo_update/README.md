# Shared gain and information saturation in mouse V1

**Neural Data Science (NYU DS-GA 3001), Fall 2026 — final project.** Team: Xinyu (Nellie) and Qianyin Tan (K).

| Deliverable | Where |
|---|---|
| **Paper (QDAFI)** | PDF submitted on Brightspace. Typst source and its five figures: [`paper/`](paper/README.md); appendix proofs: [`extended/lean_proofs/appendix_proofs.md`](extended/lean_proofs/appendix_proofs.md) |
| Paper figures (code) | [`allen_bo11_k/paper_figures/`](allen_bo11_k/paper_figures/README.md) redraws every figure from the committed results |
| Talk (10 min) | Given in class |
| Submitted analysis (code, results, full report) | [`allen_bo11_k/`](allen_bo11_k/README.md); report: [`allen_bo11_k/results/prof/REPORT.md`](allen_bo11_k/results/prof/REPORT.md) |
| Extended material (not part of the submission) | [`extended/`](extended/README.md) |

## Question

The linear Fisher information about grating direction in V1 grows sublinearly with population size, i.e. it *saturates*. How much of this saturation comes from a brain-wide shared gain that multiplies V1 responses, and what is the right way to remove that gain before measuring information?

## Dataset

**Recordings.** Allen Brain Observatory, Visual Coding – Neuropixels, `brain_observatory_1.1` sessions. These come from the public Allen S3 bucket; we do not redistribute raw data.
- 32 sessions downloaded; the **30 mice with V1 units** form the cohort.
- Median 77 V1 units per mouse.

**Stimulus.** Drifting gratings, 8 directions × 5 temporal frequencies = 40 conditions, about 15 trials per condition (≈ 600 trials per mouse).

**Gain estimate ĝ.** Computed per trial from units **outside V1** (non-visual areas; visual areas outside V1 if there are too few), as summed activity divided by its condition mean. Because ĝ is never computed from the V1 neurons being analysed, it cannot be circular with them.

## Methods (submitted pipeline)

**Saturation.**
- Bias-corrected linear Fisher information I(n), averaged over 400 random neuron orderings, using the pooled within-condition covariance and adjacent-direction (45°) signal differences.
- Fitting 1/I against 1/n gives the saturation parameter **q = intercept / slope** (reported ×10⁻³; larger means more saturation).

**How the gain modulates V1.** We compared additive, multiplicative and mixed models by cross-validated prediction. Per-neuron multiplicative coupling beats additive coupling (29/30 mice). The coupling k_i differs strongly between neurons.

**Corrections compared on identical inputs.**
- regression on ĝ (the standard additive correction);
- uniform division by ĝ;
- neuron-specific division;
- **stimulus-dependent subtraction**, r − k_i·μ_i(s)·(ĝ − ḡ_s), with k_i and μ_i(s) cross-fitted on other folds (10-fold).

**Validation.**
- A matched simulation runs every correction on synthetic populations with a known gain-free truth. Each mouse's own tuning, noise and coupling are used, with ĝ noise matched to its measured reliability.
- A fair 2×2 (method × number of folds) separates the effect of the method from the amount of training data.

**Statistics.** Mice are the replicates. We use paired Wilcoxon signed-rank tests, with bootstrap 95% CIs of the median.

## Main result (submitted headline)

**Stimulus-dependent subtraction (10-fold):**
- Median q falls from **2.52 to 1.18 ×10⁻³**.
- The median per-mouse change is **Δq = −1.52 ×10⁻³** [−1.96, −1.06], lower in **26/30 mice** (p = 3×10⁻⁷).
- Information rises by 34% at n = 10 and 43% at n = N (30/30 mice).
- In the matched simulations, subtraction recovers the gain-free I(N) within about 3–4%, against 9–13% for neuron-specific division. At least 92% of that improvement comes from the method, not from more training data.

**Subtraction needs stimulus labels.**
- It estimates the information of the gain-free *counterfactual* population, conditioned on the stimulus.
- What a downstream reader can achieve **without labels** is the **neuron-specific division**: Δq = **−1.23** [−1.70, −0.77], 25/30 mice (median q 1.58).

**Interpretation.**
- Saturation falls substantially once the gain is removed neuron by neuron, but it does not vanish: q > 0 in 20/30 mice after correction.
- ĝ is an outside-V1 proxy (cross-area reliability ≈ 0.81), so the measured reduction is probably a lower bound on the gain's contribution.
- Regression on ĝ raises q, and uniform division is biased, so neither should be used.

**Other numbers.** q values in K's earlier reports (plans A and B, e.g. ÷ĝ 1.83 → 0.86) come from earlier pipelines with a different baseline. All submitted numbers come from the final pipeline (`src/exp_factors/` + `src/prof/`).

## Reproduce

**Environment.** Python ≥ 3.11 with the packages in [`requirements.txt`](requirements.txt); exact versions are in `requirements-lock.txt`.

```bash
python -m venv .venv && .venv/bin/pip install -r requirements.txt
```

**Without raw data (checks the reported numbers).**
- Every per-mouse result (JSON) and summary is committed under `allen_bo11_k/results/prof/`.
- The summarizers rebuild the tables and figures from these files. For example, `cd allen_bo11_k && ../.venv/bin/python -I src/prof/summarize_sub.py real` regenerates `results/prof/sub_real_summary.txt`.

**From raw data.** Run from `allen_bo11_k/`. Each NWB file is about 2–3 GB; `dl_one.sh` uses macOS `stat`.

```bash
cd allen_bo11_k
mkdir -p data/allen logs_local
BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
curl -o data/allen/units.csv $BASE/units.csv && curl -o data/allen/channels.csv $BASE/channels.csv
for s in $(cat results/exp_factors/v1_sessions.txt); do PY=../.venv/bin/python ./dl_one.sh $s; done   # NWB -> results/saturation/dg_<sid>.npz
for s in $(cat results/exp_factors/v1_sessions.txt); do ../.venv/bin/python -I src/prof/sub_real.py $s; done
../.venv/bin/python -I src/prof/summarize_sub.py real
```

On macOS, set `VECLIB_MAXIMUM_THREADS=1` when running mice in parallel. The per-analysis scripts (simulation, modulation models, fair 2×2, …) are listed in the "Reproduce" table of [`REPORT.md`](allen_bo11_k/results/prof/REPORT.md).

## Repository map

```
README.md                  this file
paper/                     Typst source of the submitted paper + its figures
requirements*.txt          Python environment (shared by all analyses)
allen_bo11_k/              SUBMITTED analysis (BO1.1, 30 V1 mice); run scripts from this folder
  src/prof/, results/prof/   gain-correction study (simulation, modulation models, corrections, fair 2x2, label audit) <- start here
  src/exp_factors/           final pipeline (conditions, gain estimate, LFI); imported by src/prof
  paper_figures/             code that draws the paper's five figures (Figs 2-4)
  src/saturation/, src/calib/, results/{saturation,calib,exp_factors}/   loader, saturation metric, gain-reliability calibration
  src/mech/, results/mech/   mechanism check: why regression raises q and multiplicative corrections lower it
  src/exp_merged/, src/exp_original/, src/smoke_test/, src/nds/, docs/site/   K's earlier plans A/B, smoke test, web pages
  src/state/, results/state/ EXPLORATORY state-dependent coding extension (2026-12-19)
  notes/decisions.md         dated log of analysis decisions
extended/                  NOT part of the submission (see extended/README.md)
  lean_proofs/               Lean 4 proofs: gain-normalization criterion, skewness criterion (subtract vs divide)
  fc_dataset/                earlier work: Functional Connectivity sessions (H1-H3), Rumyantsev reanalysis, orthogonality
  references/                course guidance and reading notes
```

## Extended material

[`extended/`](extended/README.md) keeps valuable work that is **not** part of the submitted analysis:

- **Lean 4 + Mathlib proofs** (compiled, no `sorry`):
  - a single scalar gain normalization is optimal iff coupling is uniform on signal-carrying neurons;
  - at noise exponent 3/2, subtraction beats division when the gain is not right-skewed.
  - There is a human-readable proof of the general case.
- **The earlier Functional Connectivity analysis.** Different sessions of the same Allen release plus an external two-photon dataset; hypotheses H1–H3 and a pre-registered orthogonality study. It is kept as exploratory history, not as part of the one-dataset submission.

Inside `allen_bo11_k/`, the exploratory **state-dependent coding extension** (`results/state/RESULTS.md`) asks whether shared state changes V1 coding beyond the fitted gain.
- It finds only a small extra effect.
- That effect changes the information estimate by 0.6%.
- It does not change the interpretation of the correction.

Raw data (`*.nwb`, extracted `*.npz`), Lean build caches (`.lake/`) and local logs are not committed.
