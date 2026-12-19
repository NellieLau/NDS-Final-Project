# Lean 4 proofs: when is one gain normalization enough, and when should we subtract instead of divide?

These are machine-checked statements behind two choices made in the submitted analysis:

- why the gain correction must be neuron-specific;
- why stimulus-dependent subtraction can beat division.

They are extended material and not needed to read the paper.

| File | What it proves | Status |
|---|---|---|
| `LeanProofs/GainNormalization.lean` | `fixedDirection_iff_uniform` (see below) | Compiles; no `sorry` |
| `LeanProofs/SkewCriterion.lean` | `moment_bound`, `sub_le_div_of_not_right_skewed` (see below) | Compiles; no `sorry` |
| `skewness_criterion_proof.md` | Human-readable proof of the general-γ skewness criterion, its lower bound and the crossover monotonicity | Proof on paper plus numerical checks; only γ = 3/2 is in Lean |
| `appendix_proofs.md` | Written proofs for the paper's Appendix A: single subtraction/division crossover (A2), random-ordering intercept bias (A3), finite ceiling with an imperfect gain estimate (A6) | Proofs on paper; A3 also checked numerically |
| `sim/noisy_criterion.py` | Simulation: skewness criterion with noisy gain estimates (A5) | Script + saved output |

**`fixedDirection_iff_uniform`.**
- The family of readout weights is w(g) = A(Δ + ρ²g·(β∘Δ)), with A an injective linear map and ρ² ≠ 0.
- Its direction is the same for every gain estimate g iff the coupling β is constant on the signal-carrying neurons (Δᵢ ≠ 0).
- So one scalar normalization is optimal only under uniform coupling.

**`moment_bound` and `sub_le_div_of_not_right_skewed`.**
- Take any finite gain distribution with d > 0 and E[d] = 1.
- Then E[d^{3/2}] − E[d^{−1/2}] ≤ κ₃/4, where κ₃ = E[(d−1)³].
- Corollary: if κ₃ ≤ 0, then E[d^{3/2}] ≤ E[d^{−1/2}]. At noise exponent γ = 3/2, oracle subtraction then leaves no more noise than oracle division.

## Assumptions

**`GainNormalization`.**
- The theorem is algebra about the stated weight family.
- It does not derive that family from a response model. The file header motivates it from r = μ_s∘(1 + βη) + ε with a gain-conditioned noise covariance whose inverse is A, independent of g.
- So the biological reading holds only insofar as that model holds.
- Our data support heterogeneous multiplicative coupling: `allen_bo11_k/results/prof/REPORT.md` §3.

**`SkewCriterion`.**
- This is an oracle setting: true gain d, tuning μ(s) and noise exponent γ are known, and private noise is uncorrelated across neurons.
- Only γ = 3/2 and finitely supported gain distributions are formalized.
- The general γ ≤ 2 statement and the crossover argument are proved on paper only, in `skewness_criterion_proof.md`.
- In real V1 the estimated noise–gain exponent is γ ≈ 1.22 (median; IQR 1.00–1.39) (`allen_bo11_k/results/prof/REPORT.md`).

## Build

The toolchain is Lean 4 `v4.38.0-rc1`, with Mathlib pinned to the same tag in `lake-manifest.json`. Install elan, then from this folder run:

```bash
lake exe cache get    # downloads the prebuilt Mathlib (several GB, kept in .lake/, which git ignores)
lake build
```

**Result on 2026-12-19, rebuilt from a clean `.lake/build`.**
- `Build completed successfully (18485 jobs)`.
- The only warnings are style lints: the Mathlib "module system" suggestion, and a short-copyright header lint in `GainNormalization.lean`.
- `#print axioms` on the three main theorems lists only `propext`, `Classical.choice` and `Quot.sound`. There is no `sorryAx`.
