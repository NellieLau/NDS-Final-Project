# Skewness criterion for choosing subtraction vs division

*Notation: γ is the noise–gain exponent, as in the paper.*

Companion to `SkewCriterion.lean`. This document gives a complete, human-checkable proof of the
general result. Only the γ = 3/2 case is machine-checked (see "Verification status").

## Setting

Per-neuron model (oracle setting):

- response `r = μ(s)·d + ε`, gain `d > 0` with `E[d] = 1`
- private noise `Var(ε | s, d) = v(s)·d^γ`, uncorrelated across neurons
- true `d`, `μ(s)`, `γ` known

With true parameters, subtraction `r − μ(s)(d − 1)` leaves noise variance `v·E[d^γ]`, and division
`r/d` leaves `v·E[d^(γ−2)]`. Both keep the signal difference exactly. So the method with the smaller
moment recovers more of the gain-free linear Fisher information, and for `1 ≤ γ ≤ 2` it is also
the one closer to that baseline (both moments are ≥ 1 there, by Jensen).

Notation: `x = d − 1`, `σ² = E[x²]`, `κ₃ = E[x³]`.

## Theorem (upper bound)

For every `γ ≤ 2` and every gain `d > 0` with `E[d] = 1` and finite third moment:

```
E[d^γ] − E[d^(γ−2)]  ≤  (2γ − 3)·σ² + (γ − 2)²·κ₃ .
```

For `γ < 2`, equality holds only if `d ≡ 1`.

### Proof

**Step 1 (reduce to one variable).** It suffices to prove, for every `d > 0`,

```
ψ(d) := 2x + (2γ−3)x² + (γ−2)²x³ − d^γ + d^(γ−2)  ≥  0 .
```

Taking expectations then gives the theorem, because `E[x] = 0`. (The cubic part is the third-order
Taylor polynomial of `d^γ − d^(γ−2)` at `d = 1`.)

**Step 2 (exact identity).** Let `β = 2 − γ ≥ 0`. Write `B = x(x+2) = d² − 1`, so that
`d^γ − d^(γ−2) = B·d^(−β)`. The cubic part equals `B − βx²(2 − βx)`, hence

```
ψ = B·(1 − d^(−β)) − βx²(2 − βx).
```

Substitute `w = 1/d`, so `x = (1−w)/w`, `B = (1−w)(1+w)/w²` and `d^(−β) = w^β`. Multiplying by `w³`:

```
w³ψ = w(1−w²)(1−w^β) − β(1−w)²((2+β)w − β)  =  (1 − w)·N(w),
```

with

```
N(w) = β² + (1 − 2β − 2β²)·w + (1+β)²·w² − w^(1+β) − w^(2+β).
```

(Expand `N(w) = w(1+w)(1−w^β) − β(1−w)((2+β)w − β)` to check.)

**Step 3 (sign of N).** N is a generalized polynomial (real exponents). Descartes' rule of signs
holds for such sums (Laguerre 1883; see Jameson, Math. Gazette 90 (2006) 223–234): the number of
positive roots, counted with multiplicity, is at most the number of sign changes of the coefficients
ordered by exponent.

- For `0 < β < 1` the exponents in order are `0, 1, 1+β, 2, 2+β` with signs
  `+, (1−2β−2β²), −, +, −`. Whatever the sign of the middle coefficient, there are exactly
  3 sign changes.
- For `β > 1` the order is `0, 1, 2, 1+β, 2+β` with signs `+, −, +, −, −`: 3 sign changes.
- For `β = 1` the terms combine to `N(w) = (1 − w)³`.

So N has at most 3 positive roots. But `w = 1` is already a triple root:
`N(1) = N′(1) = N″(1) = 0`, and `N‴(1) = −β(1+β)(2β+1) ≠ 0`. Hence N has no other positive root.
Since `N(0⁺) = β² > 0` and `N(w) → −∞` as `w → ∞`, N > 0 on (0, 1) and N < 0 on (1, ∞).

**Step 4 (conclude).** `(1 − w)` and `N(w)` have the same sign for every `w > 0`, so `ψ ≥ 0`,
with equality only at `d = 1`. For `β = 0` (`γ = 2`), `N ≡ 0` and the bound is an equality. ∎

### Special cases with fully explicit factorizations

- `γ = 3/2` (β = 1/2): with `d = t²`, the gap is `(t−1)⁴(t+1)(t²+3t+4)/(4t)`.
  **This case is machine-checked in `SkewCriterion.lean`.**
- `γ = 1` (β = 1): the gap is `x⁴/(1+x)`.

## Theorem (lower bound, by duality)

Define `d̃ = 1/d` under the size-biased law (outcomes reweighted by `d`). Then `E[d̃] = 1` and
`E[d̃^p] = E[d^(1−p)]`, so exponent `γ` maps to `3 − γ`. Applying the upper bound to `d̃` at
`3 − γ` (valid when `3 − γ ≤ 2`, i.e. `γ ≥ 1`) gives

```
E[d^γ] − E[d^(γ−2)]  ≥  (2γ − 3)·σ̃² − (γ − 1)²·κ̃₃,
σ̃² = E[(d−1)²/d],   κ̃₃ = −E[(d−1)³/d²].
```

## Consequences for the project

- **Subtraction is provably better** (oracle) if `(2γ−3)σ² + (γ−2)²κ₃ < 0`.
  At γ = 1.22 this reads `κ₃ < 0.92·σ²`.
- **Division is provably better** (oracle) if `(2γ−3)σ̃² − (γ−1)²κ̃₃ > 0`.
- At γ = 3/2: if the gain is not right-skewed (`κ₃ ≤ 0`), subtraction is at least as good.
  Combined with the single crossover (log-convexity of moments; proof in `appendix_proofs.md` §A2), this gives crossover γ* ≥ 3/2,
  so subtraction wins at γ ≈ 1.22.

## Scope and caveats

- Oracle setting: true gains and parameters, uncorrelated private noise. Statements are about the
  information curve I(N), not the fitted saturation parameter q.
- **Noisy gain estimates (simulation, not proof).** With estimated gains, subtraction certificates
  stayed correct at every reliability tested (0.6–1.0). Division certificates degraded as reliability
  fell (100% → 82% → 62% correct at reliability 1.0, 0.9, 0.81), because estimation noise penalizes
  division more than subtraction. Treat the criterion as one-sided in practice.
- Novelty: the method (polynomial majorants of a function, checked by Descartes' rule) is standard
  in Jensen-gap and moment-bound work. We did not find this specific inequality or its use for
  choosing a gain correction, but we make no novelty claim for the inequality itself.

## Verification status

| Component | Status |
|---|---|
| γ = 3/2 pointwise inequality and finite-distribution bound | **Machine-checked** (`SkewCriterion.lean`, Lean 4 + Mathlib) |
| General γ ≤ 2 (Steps 1–4 above) | Human-checkable proof; numerically verified (identity to 10⁻⁶⁶ at 80-digit precision; sign of N in 4,000 random cases; bound in 100,000+ random gain laws) |
| Duality lower bound | Human-checkable proof; numerically verified (100,000 random gain laws) |
| Crossover monotonicity (γ* unique in [1, 2]) | Human-checkable proof in `appendix_proofs.md` §A2 (log-convexity of moments) |

**Why the general case is not formalized.** Steps 1, 2 and 4 are routine but tedious with real
powers in Lean. Step 3 relies on Descartes' rule of signs for real exponents, which we do not believe
is in Mathlib; a self-contained replacement (Laguerre's argument: divide by a power of w,
differentiate, apply Rolle's theorem, repeat) is feasible but would take days of iteration.
Extending from finite distributions to general ones also requires Mathlib's integration theory.
We judged this too expensive for the project; the γ = 3/2 case covers the claim used in the paper.
