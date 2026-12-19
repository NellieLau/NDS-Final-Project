# Written proofs cited in the paper's Appendix A

The paper's Appendix A points to these proofs. Each section gives the claim as the paper uses it, the assumptions it needs and a complete proof. Notation follows the paper. γ is the noise–gain exponent (written α in `skewness_criterion_proof.md` and the Lean README). q = ε is the saturation strength.

| Appendix | Claim | Where |
|---|---|---|
| A1 | Per-area saturation table (21/30 mice with q > 0 in V1) | `allen_bo11_k/results/saturation/table_B2.md` |
| A2 | Subtraction versus division: one crossover, at γ* ∈ [1, 2] | this file, §A2 |
| A3 | The random-ordering intercept underestimates ε under heterogeneity | this file, §A3 |
| A4 | One global gain normalization is optimal only under uniform coupling | `LeanProofs/GainNormalization.lean` (Lean 4, machine-checked) |
| A5 | Skewness criterion E[d^γ] − E[d^(γ−2)] ≤ (2γ−3)σ² + (γ−2)²κ₃ | `skewness_criterion_proof.md`. The γ = 3/2 case is in `LeanProofs/SkewCriterion.lean`; the noisy-gain simulation is `sim/noisy_criterion.py` |
| A6 | An imperfect gain estimate leaves a finite information ceiling | this file, §A6 |

---

## A2. Subtraction versus division: a single crossover γ* ∈ [1, 2]

**Setting (oracle).** Neuron i, condition s, trial t:

  r = μ(s)·d + ε,  d = 1 + k z > 0,  E[d] = 1,  Var(ε | d) = v(s)·d^γ.

Here d, μ(s), k and γ are known. Subtraction gives r − μ(s)(d − 1) = μ(s) + ε, with noise variance v·E[d^γ]. Division gives r / d = μ(s) + ε/d, with noise variance v·E[d^(γ−2)]. Both keep the signal μ(s). The gain-free reference is d ≡ 1, with variance v.

**Claim.** Let d be non-degenerate (not almost surely 1), with E[d^t] finite for t ∈ [−1, 2]. Define

  h(γ) = log E[d^γ] − log E[d^(γ−2)].

Then h is strictly increasing on [1, 2], h(1) < 0 < h(2), and h has exactly one zero γ* ∈ (1, 2). Below γ*, subtraction leaves less noise than division; above γ*, division leaves less. At γ = 0 subtraction is exact (variance v). At γ = 2 division is exact.

**Proof.**

1. *M is convex.* Let M(t) = log E[d^t]. For t₀, t₁ and λ ∈ (0, 1), Hölder's inequality with exponents 1/λ and 1/(1−λ) gives E[d^(λt₀+(1−λ)t₁)] ≤ E[d^t₀]^λ·E[d^t₁]^(1−λ). So M is convex.
2. *M is strictly convex.* M″(t) is the variance of log d under the tilted law ∝ d^t·P. This is positive because log d is not almost surely constant.
3. *h is strictly increasing.* h(γ) = M(γ) − M(γ−2), so h′(γ) = M′(γ) − M′(γ−2) > 0, since M′ is strictly increasing.
4. *h(1) < 0.* M(1) = log E[d] = 0. By Jensen, E[1/d] > 1/E[d] = 1, strictly because d is non-degenerate. So M(−1) > 0, and h(1) = M(1) − M(−1) < 0.
5. *h(2) > 0.* E[d²] > (E[d])² = 1, so M(2) > 0. Also M(0) = 0. So h(2) = M(2) − M(0) > 0.
6. *Exactly one zero.* h is continuous and strictly increasing, so it crosses zero exactly once, at some γ* ∈ (1, 2). Subtraction is better exactly where h < 0, that is, for γ < γ*. ∎

**Check.** If d is lognormal, M(t) = t(t−1)s²/2. Then h(γ) = (2γ − 3)s², so γ* = 3/2 for every spread s.

**Use in the paper.** V1's measured exponent is γ ≈ 1.22. That is below 3/2, which is the crossover whenever the gain is not right-skewed (A5). So subtraction is preferred.

---

## A3. The random-ordering intercept underestimates ε under heterogeneity

**Setting (exact information, no finite-trial error).**
- Neurons have private noise that is independent across neurons. Neuron i alone carries information J_i > 0. Neurons may differ in J_i.
- An information-limiting (differential-correlation) term ε f′f′ᵀ is added to the covariance.
- For a subset S, the linear Fisher information is then

  I_S = J_S / (1 + ε J_S),  J_S = Σ_{i∈S} J_i,  so  1/I_S = ε + 1/J_S.

- Subsets are the first N neurons of a uniformly random ordering (sampling without replacement).
- The saturation fit is an ordinary least-squares line y = a + b·x through points (x_n, y_n), with x_n = 1/N_n > 0, over any set of population sizes N_n (in our pipeline N = 10 … N_max).
- The intercept a is the estimate of ε.

**Claim.** Let y_n = E[1/I_S] over random orderings at size N_n. Then the fitted intercept satisfies a ≤ ε. Equality holds when all J_i are equal. So heterogeneity among neurons cannot create apparent saturation: it can only hide some.

**Proof.**

1. *Rewrite y.* Write m_N = J_S / N for the sample mean of the J_i in S. Then
   y_n − ε = E[1/J_S] = x_n·c(N_n),  with c(N) = E[1/m_N].
2. *c(N) is non-increasing in N.* Under sampling without replacement, the sample means form a reverse martingale: m_N = E[m_{N−1} | m_N, m_{N+1}, …]. Jensen's inequality for the convex function 1/m gives E[1/m_{N−1}] ≥ E[1/m_N]. So c is non-decreasing in x = 1/N. It is constant when all J_i are equal.
3. *The intercept as a weighted sum.* Write u_n = y_n − ε = x_n·c_n. The OLS intercept of y equals ε plus the OLS intercept of u, which is Σ_n w_n u_n, where

   w_n = 1/n_pts − x̄(x_n − x̄)/S_xx

   and n_pts is the number of points. These weights satisfy Σ_n w_n = 1 and Σ_n w_n x_n = 0.
4. *Sign pattern of the weights.* Because x̄ > 0, w_n decreases in x_n. So the products p_n = w_n x_n are non-negative for x_n below some x* and non-positive above it.
5. *The sum is non-positive.* Let c* = c(x*). Using Σ p_n = 0,

   Σ_n p_n c_n = Σ_n p_n (c_n − c*).

   Every term is ≤ 0: where p_n ≥ 0, x_n ≤ x* and so c_n ≤ c*; where p_n ≤ 0, c_n ≥ c*. So a − ε ≤ 0. ∎

**Scope.**
- The proof covers the average of 1/I over orderings.
- Our pipeline averages I over 400 orderings and then inverts.
- For that estimator we checked the same direction numerically. We used lognormal, exponential, Pareto and two-point J_i, with ε = 10⁻³ to 1 and 20,000–40,000 orderings per run.
- At ε = 10⁻³ a single run sometimes gave a small positive bias. Those settings were re-run with 6 seeds, and the mean bias was negative in every one (−0.9% to −16% of ε).
- So the positive values were Monte Carlo error. This is a numerical check, not a proof.
- Finite-trial bias of the information estimate (handled by the Kanitscheider correction) is outside this statement.

---

## A6. An imperfect gain estimate leaves a finite information ceiling

**Setting.**
- Uniform multiplicative gain: r = g·μ_s + η, with g = 1 + σz, E[z] = 0 and Var z = 1. The noise η has covariance Σ_η and is independent of g.
- The gain estimate ĝ is standardized to ẑ (E ẑ = 0, Var ẑ = 1), with corr(z, ẑ) = ρ, 0 ≤ ρ < 1.
- Assume z = ρẑ + √(1−ρ²)·w, where w is independent of ẑ and η, with E w = 0 and Var w = 1. This holds for jointly Gaussian (z, ẑ).
- A decoder that knows ĝ may use a different linear readout for every value of ẑ. Discriminability is the pooled-covariance d′² of stimuli A and B, as in the paper's linear Fisher information.

**Claim.** For every population size N and every Σ_η,

  E_ẑ[ d′²(ẑ) ] < 4(1 + ρ²σ²) / (σ²(1 − ρ²)).

So information stays bounded, and saturates, unless the estimate is perfect (ρ = 1). Removing an imperfect gain estimate therefore leaves part of the gain-induced saturation in place.

**Proof.**

1. *Fix ẑ.* Let a = 1 + σρẑ and σ′² = σ²(1 − ρ²). Then r = a·μ_s + σ′w·μ_s + η.
2. *Signal and pooled covariance.* The signal is aΔ, with Δ = μ_A − μ_B. The pooled covariance is

   Σ_pool = Σ_η + σ′²·½(μ_Aμ_Aᵀ + μ_Bμ_Bᵀ) = Σ′ + (σ′²/4)ΔΔᵀ,

   where m = (μ_A + μ_B)/2 and Σ′ = Σ_η + σ′² mmᵀ is positive definite. This uses ½(μ_Aμ_Aᵀ + μ_Bμ_Bᵀ) = mmᵀ + ¼ΔΔᵀ.
3. *Bound at fixed ẑ.* Let x = ΔᵀΣ′⁻¹Δ > 0. By the Sherman–Morrison formula,

   d′²(ẑ) = a²·Δᵀ Σ_pool⁻¹ Δ = a²·x / (1 + σ′²x/4) < 4a²/σ′².

4. *Average over ẑ.* E[a²] = 1 + σ²ρ², which gives the stated bound. At ρ = 0 it reduces to the paper's ceiling d′² < 4/σ². ∎

**Use in the paper.**
- Our ĝ comes from non-visual units, so ρ < 1. Some gain-induced saturation must therefore survive the correction.
- This is why the measured 53% reduction in q is read as a likely lower bound on the gain's contribution.
- That reading is an interpretation. The theorem itself only says that a ceiling remains.
