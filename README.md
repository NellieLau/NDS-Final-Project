# Ceiling or tax? Brain-wide gain and information saturation in mouse visual cortex

**Neural Data Science (NYU DS-GA 3000, Fall 2026), final project.** Two Allen Neuropixels datasets, one question: how much of the shared variability in mouse visual cortex limits linear information about grating direction, and how much of that comes from a brain-wide multiplicative gain?

| Part | Dataset | What it contains | Start here |
|---|---|---|---|
| Original analysis (H1–H3) | Functional Connectivity, 8 mice + 6 validation mice, 7 visual-cortical areas pooled | Gain mode identity (H1), uniform-gain ceiling theorem (H2), heterogeneous coupling (H3), surrogate positive controls | [`README_v0.md`](README_v0.md), [`reports/final_research_report.md`](reports/final_research_report.md) |
| BO1.1 scale-up (K) | Brain Observatory 1.1, 32 mice (30 with V1), 8 areas analysed separately | Saturation metric q = 1/n½ per area; plan A (V1: largest noise mode → remove the gain → what remains), plans B and C, calibration of the gain-removal methods | [`allen_bo11_k/README.md`](allen_bo11_k/README.md) |

**Main results so far (BO1.1, V1, 30 mice).**

- The largest noise mode is the brain-wide gain: |cos(e₁, β)| = 0.94 (null 0.46), p = 6.5 × 10⁻⁸; consistent with H1 on the FC mice (0.97).
- Dividing responses by the gain estimate ĝ weakens saturation: median q 1.83 → 0.86 × 10⁻³ (23/30 mice, p = 0.002). Calibration on synthetic data shows that division cannot create this drop, so the gain accounts for at least about half of V1 saturation.
- The remaining saturation comes from low-variance, signal-aligned noise that accumulates with N in 7 of 8 areas, so it does not explain why only V1 saturates.

The two parts keep their own folders, code and results. `README_v0.md` is the original README of this repository, kept unchanged.
