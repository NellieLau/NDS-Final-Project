import Mathlib

set_option linter.style.header false

/-!
# Skewness criterion for subtraction vs division at α = 3/2

Neuroscience context (NDS final project, shared gain in mouse V1).

Model: per-neuron gain `d > 0` with `E[d] = 1`, private noise variance `∝ d^α`.
With true parameters, subtraction leaves noise variance `∝ E[d^α]` and division leaves
`∝ E[d^(α-2)]`; the smaller moment recovers more of the gain-free information.

This file proves, for a gain distribution with finitely many values, the inequality

    E[d^(3/2)] - E[d^(-1/2)] ≤ κ₃ / 4,     κ₃ = E[(d - 1)^3],

and its corollary: if the gain is not right-skewed (`κ₃ ≤ 0`), then
`E[d^(3/2)] ≤ E[d^(-1/2)]`, i.e. at `α = 3/2` subtraction is at least as good as division.

To avoid real powers we write `d = t^2` with `t > 0`, so `d^(3/2) = t^3` and
`d^(-1/2) = 1/t`. A distribution is a finite set of values `t i` with weights `p i ≥ 0`
summing to 1; the mean-one condition `E[d] = 1` is `∑ p i * t i ^ 2 = 1`.

What is NOT in this file (see `skewness_criterion_proof.md`):
* the general-α inequality (proved on paper; its key step uses Descartes' rule of signs
  for real exponents, which would be expensive to formalize);
* the step "E[d^(3/2)] ≤ E[d^(-1/2)] ⇒ crossover α* ≥ 3/2", which uses log-convexity of
  moments (Hölder);
* general (non-finite) distributions.
-/

namespace SkewCriterion

/-- Pointwise inequality behind the criterion, with `t = √d`:
`t³ - 1/t ≤ 2(t² - 1) + (t² - 1)³/4` for all `t > 0`.
The gap equals `(t-1)^4 (t+1) (t²+3t+4) / (4t) ≥ 0`. -/
lemma pointwise (t : ℝ) (ht : 0 < t) :
    t ^ 3 - 1 / t ≤ 2 * (t ^ 2 - 1) + (t ^ 2 - 1) ^ 3 / 4 := by
  have ht0 : t ≠ 0 := ht.ne'
  have hfac : 0 ≤ (t - 1) ^ 4 * ((t + 1) * (t ^ 2 + 3 * t + 4)) := by
    have h1 : 0 ≤ (t - 1) ^ 4 := by
      have e : (t - 1) ^ 4 = ((t - 1) ^ 2) ^ 2 := by ring
      rw [e]; exact sq_nonneg _
    have h2 : 0 ≤ t + 1 := by linarith
    have h3 : 0 ≤ t ^ 2 + 3 * t + 4 := by nlinarith [sq_nonneg t]
    exact mul_nonneg h1 (mul_nonneg h2 h3)
  have key : 2 * (t ^ 2 - 1) + (t ^ 2 - 1) ^ 3 / 4 - (t ^ 3 - 1 / t)
      = (t - 1) ^ 4 * ((t + 1) * (t ^ 2 + 3 * t + 4)) / (4 * t) := by
    field_simp
    ring
  have hgap : 0 ≤ 2 * (t ^ 2 - 1) + (t ^ 2 - 1) ^ 3 / 4 - (t ^ 3 - 1 / t) := by
    rw [key]
    exact div_nonneg hfac (by linarith)
  linarith

/-- Expectation version for a finite gain distribution:
`E[d^(3/2)] - E[d^(-1/2)] ≤ κ₃ / 4`. -/
theorem moment_bound {ι : Type*} (s : Finset ι) (p t : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∀ i ∈ s, 0 < t i)
    (hsum : ∑ i ∈ s, p i = 1) (hmean : ∑ i ∈ s, p i * t i ^ 2 = 1) :
    ∑ i ∈ s, p i * (t i ^ 3 - 1 / t i) ≤ (∑ i ∈ s, p i * (t i ^ 2 - 1) ^ 3) / 4 := by
  calc ∑ i ∈ s, p i * (t i ^ 3 - 1 / t i)
      ≤ ∑ i ∈ s, p i * (2 * (t i ^ 2 - 1) + (t i ^ 2 - 1) ^ 3 / 4) := by
        apply Finset.sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_left (pointwise (t i) (ht i hi)) (hp i hi)
    _ = ∑ i ∈ s, (2 * (p i * t i ^ 2) - 2 * p i + p i * (t i ^ 2 - 1) ^ 3 / 4) := by
        apply Finset.sum_congr rfl
        intro i _
        ring
    _ = 2 * ∑ i ∈ s, p i * t i ^ 2 - 2 * ∑ i ∈ s, p i
          + (∑ i ∈ s, p i * (t i ^ 2 - 1) ^ 3) / 4 := by
        rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.mul_sum, Finset.mul_sum,
          Finset.sum_div]
    _ = (∑ i ∈ s, p i * (t i ^ 2 - 1) ^ 3) / 4 := by
        rw [hmean, hsum]
        ring

/-- **Corollary (the case used for the project).** If the gain is not right-skewed
(`κ₃ ≤ 0`), then `E[d^(3/2)] ≤ E[d^(-1/2)]`: at `α = 3/2`, oracle subtraction leaves no
more noise than oracle division. -/
theorem sub_le_div_of_not_right_skewed {ι : Type*} (s : Finset ι) (p t : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∀ i ∈ s, 0 < t i)
    (hsum : ∑ i ∈ s, p i = 1) (hmean : ∑ i ∈ s, p i * t i ^ 2 = 1)
    (hskew : ∑ i ∈ s, p i * (t i ^ 2 - 1) ^ 3 ≤ 0) :
    ∑ i ∈ s, p i * t i ^ 3 ≤ ∑ i ∈ s, p i * (1 / t i) := by
  have h := moment_bound s p t hp ht hsum hmean
  have hsplit : ∑ i ∈ s, p i * (t i ^ 3 - 1 / t i)
      = ∑ i ∈ s, p i * t i ^ 3 - ∑ i ∈ s, p i * (1 / t i) := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  linarith

end SkewCriterion
