# Extended material (not part of the submitted analysis)

The submitted analysis is the BO1.1 V1 gain-correction study in [`../allen_bo11_k/`](../allen_bo11_k/README.md); see the top-level [`README.md`](../README.md). This folder keeps earlier and supporting work, so a grader can tell it apart from the submission. Nothing here is needed to reproduce the paper's results.

| Folder | What it is | Relation to the submission |
|---|---|---|
| [`lean_proofs/`](lean_proofs/README.md) | Lean 4 + Mathlib proofs plus a human-readable proof. **GainNormalization:** one scalar gain normalization is optimal for every gain estimate iff coupling is uniform on signal-carrying neurons. **SkewCriterion:** at noise exponent α = 3/2, oracle subtraction leaves no more noise than oracle division when the gain is not right-skewed. | Formal backing for two design choices: a neuron-specific correction, and subtraction vs division. Compiles with no `sorry`; the stated modeling assumptions apply. |
| [`fc_dataset/`](fc_dataset/README.md) | **Earlier, exploratory work on different recordings.** Allen Visual Coding Neuropixels *functional-connectivity* sessions (8 mice + 6 validation mice), hypotheses H1–H3 ("ceiling or tax"), the κ law, a reanalysis of Rumyantsev et al. (2020) two-photon data (a separate dataset, Zenodo 12522419), and a pre-registered orthogonality analysis (2026-12-13). | Scope and methods came before the BO1.1 study. H1 (the dominant noise mode is the brain-wide gain) was later confirmed on BO1.1 V1. The BO1.1 corrections were **not** applied to these mice, and these results are not used as replication. |
| [`references/`](references/) | Course project guidance, the course dataset/method notes, and the professor's recommended-paper QDAFI notes (Chinese, .docx). | Background only. |

## `fc_dataset/` in brief

**Main report:** `fc_dataset/reports/final_research_report.md`.

**Established in those mice** (stated strength and caveats are in the report):
- **H1.** The dominant noise mode is a brain-wide, locomotion-linked multiplicative gain: |cos| 0.95 vs null 0.49, 8/8 + 6/6 mice.
- **H2.** A uniform multiplicative gain imposes an exact ceiling on every linear readout.
- **H3.** Heterogeneous coupling weakens that ceiling in surrogates. Real populations exceed the uniform-gain ceiling (7/8 mice).
- **Not established:** that the measured heterogeneity is the cause in each mouse.

**Orthogonality direction** (`reports/orthogonality_preregistration.md`, `reports/orthogonality_research_report.md`):
- Pre-registered answer: **no, not as stated**. The dominant noise mode's near-orthogonality to the orientation signal (median 81°) is no more special than random high-dimensional geometry. "e₁ is the multiplicative gain mode" was not supported at the pre-registered level.
- Code: `src/orth*.py`, `src/orthogonality*.py`, `src/make_orthogonality_figures.py`. Outputs: `results/orthogonality/`, `figures/orthogonality/`.

**Reproduce:**
- Scripts resolve paths relative to `fc_dataset/` (`ROOT = Path(__file__).parents[1]`).
- Raw data go to `fc_dataset/data/raw/` via `python scripts/download_data.py --all` (about 25 GB; git-ignored).
- Package versions are in the repo-root `requirements*.txt`.

## Exploratory work that stays inside `allen_bo11_k/`

These scripts read the submitted pipeline's inputs by relative path, so they live next to it and are labelled in [`../allen_bo11_k/README.md`](../allen_bo11_k/README.md):

- **State-dependent coding extension**, `src/state/` and `results/state/` (2026-12-19, exploratory). The fitted heterogeneous gain explains almost all state-related structure. A small, reproducible stimulus × state encoding effect remains (+0.5% held-out variance, 29/30 mice). Removing it changes the information estimate by 0.6%. There is no evidence of a different computation. See `results/state/RESULTS.md`.
- **K's earlier plans:**
  - Plan A (`src/exp_merged/`) and Plan B (`src/exp_original/`);
  - the smoke test and stage 0 reproduction;
  - the mechanism ("fan") analysis, `src/mech/` and `results/mech/` (report in Chinese);
  - the web-page sources, `src/nds/site/` and `docs/site/`.
- Plan C (`src/exp_factors/`) and the calibration (`src/calib/`) are **inputs** to the submitted analysis.
