import Mathlib

/-!
# When is one scalar gain normalization enough?

Neuroscience context (NDS final project, shared gain in mouse V1).

A population responds to stimulus `s` as `r = μ_s ∘ (1 + β η) + ε`, where `η` is a shared
gain fluctuation and `β i` is neuron `i`'s coupling to it. A downstream reader has a gain
estimate `g`. Given `g`, the optimal linear readout weights are

    w(g) = A (Δ + (ρ² g) • (β ∘ Δ)),

where `Δ = μ_A - μ_B` is the signal, `A` is the inverse of the gain-conditioned noise
covariance (it does not depend on `g`), and `ρ²` is the reliability of the gain estimate.

**Theorem.** The readout direction `w(g)` is the same for every `g` (so a single fixed
decoder followed by one scalar normalization is optimal) **iff** the gain coupling `β` is
constant on the signal-carrying neurons (`Δ i ≠ 0`).

So with heterogeneous coupling, no single global normalization is optimal: the correction
must be neuron-specific.

Notation in Lean:
* vectors are functions `ι → ℝ`;
* `β * Δ` is the elementwise (Hadamard) product;
* `r` stands for `ρ²` and only needs `r ≠ 0`;
* `A` is any injective linear map (e.g. multiplication by an invertible matrix).
-/

open Function

namespace GainNormalization

variable {ι : Type*}

/-- Gain coupling is uniform on the neurons that carry signal. -/
def UniformOnSupport (β Δ : ι → ℝ) : Prop :=
  ∃ c : ℝ, ∀ i, Δ i ≠ 0 → β i = c

/-- The coupled signal `β ∘ Δ` is a scalar multiple of the signal `Δ`. -/
def CouplingParallel (β Δ : ι → ℝ) : Prop :=
  ∃ c : ℝ, β * Δ = c • Δ

/-- Optimal readout weights when the gain estimate equals `g`. -/
def weights (A : (ι → ℝ) →ₗ[ℝ] (ι → ℝ)) (Δ β : ι → ℝ) (r g : ℝ) : ι → ℝ :=
  A (Δ + (r * g) • (β * Δ))

/-- The readout direction does not change with the gain estimate. -/
def FixedDirection (A : (ι → ℝ) →ₗ[ℝ] (ι → ℝ)) (Δ β : ι → ℝ) (r : ℝ) : Prop :=
  ∀ g : ℝ, ∃ c : ℝ, weights A Δ β r g = c • weights A Δ β r 0

/-- `β ∘ Δ ∥ Δ` exactly when `β` is constant wherever `Δ ≠ 0`. -/
lemma parallel_iff_uniform (β Δ : ι → ℝ) :
    CouplingParallel β Δ ↔ UniformOnSupport β Δ := by
  constructor
  · rintro ⟨c, hc⟩
    refine ⟨c, fun i hi => ?_⟩
    have h := congrFun hc i
    simp only [Pi.mul_apply, Pi.smul_apply, smul_eq_mul] at h
    exact mul_right_cancel₀ hi h
  · rintro ⟨c, hc⟩
    refine ⟨c, funext fun i => ?_⟩
    simp only [Pi.mul_apply, Pi.smul_apply, smul_eq_mul]
    by_cases hi : Δ i = 0
    · simp [hi]
    · rw [hc i hi]

/-- Uniform coupling ⇒ the readout direction is fixed: `w(g) = (1 + r g c) • w(0)`. -/
lemma fixedDirection_of_parallel (A : (ι → ℝ) →ₗ[ℝ] (ι → ℝ)) (Δ β : ι → ℝ) (r : ℝ)
    (h : CouplingParallel β Δ) : FixedDirection A Δ β r := by
  obtain ⟨c, hc⟩ := h
  intro g
  refine ⟨1 + r * g * c, ?_⟩
  simp only [weights, hc, mul_zero, zero_smul, add_zero, map_add, map_smul]
  funext i
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  ring

/-- Fixed readout direction ⇒ uniform coupling. Uses only `g = 1`, `r ≠ 0`, and that `A`
is injective. -/
lemma parallel_of_fixedDirection (A : (ι → ℝ) →ₗ[ℝ] (ι → ℝ)) (hA : Injective A)
    (Δ β : ι → ℝ) {r : ℝ} (hr : r ≠ 0) (h : FixedDirection A Δ β r) :
    CouplingParallel β Δ := by
  obtain ⟨c, hc⟩ := h 1
  simp only [weights, mul_zero, zero_smul, add_zero, mul_one] at hc
  -- hc : A (Δ + r • (β * Δ)) = c • A Δ
  have hv : Δ + r • (β * Δ) = c • Δ := hA (by rw [hc, map_smul])
  refine ⟨(c - 1) / r, funext fun i => ?_⟩
  have hi := congrFun hv i
  simp only [Pi.add_apply, Pi.smul_apply, Pi.mul_apply, smul_eq_mul] at hi ⊢
  rw [div_mul_eq_mul_div, eq_div_iff hr]
  linear_combination hi

/-- **Main theorem.** A single scalar normalization is optimal for every gain estimate
iff gain coupling is uniform on the signal-carrying neurons. -/
theorem fixedDirection_iff_uniform (A : (ι → ℝ) →ₗ[ℝ] (ι → ℝ)) (hA : Injective A)
    (Δ β : ι → ℝ) {r : ℝ} (hr : r ≠ 0) :
    FixedDirection A Δ β r ↔ UniformOnSupport β Δ := by
  rw [← parallel_iff_uniform]
  exact ⟨parallel_of_fixedDirection A hA Δ β hr, fixedDirection_of_parallel A Δ β r⟩

end GainNormalization
