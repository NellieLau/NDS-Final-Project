# Mathematical derivations

This document gives the full derivations behind the formulas used in `reports/proposal_v2.md` and in `src/`. Where a result is checked numerically, the checking script is named.

## 0. Setup and notation

| symbol | meaning |
|---|---|
| r ∈ ℝⁿ | spike counts of n neurons on one trial |
| A, B | the two stimuli being discriminated |
| μ_A, μ_B | mean responses; **Δ = μ_A − μ_B**, **m = ½(μ_A + μ_B)** |
| Σ_A, Σ_B | noise covariances; **Σ = ½(Σ_A + Σ_B)** (Rumyantsev's definition) |
| d′² | linear Fisher information for the pair: d′² = ΔᵀΣ⁻¹Δ |
| T_A, T_B, ν | trials per stimulus; ν = T_A + T_B − 2 |

**Gain model.** On each trial a shared scalar η (mean 0, Var η = σ_g²) multiplies each neuron's mean with its own coupling β_i:

$$r_i = \mu_i(s)\,(1+\beta_i\eta) + \varepsilon_i ,\qquad \mathrm{Cov}(\varepsilon\,|\,s)=\Sigma_0(s).$$

- Write b for the mean coupling and CV_β = sd(β)/b for its coefficient of variation.
- Σ₀ = ½(Σ₀,A + Σ₀,B) is the gain-free covariance. It includes every other source of noise, including any other information-limiting correlations.
- I₀ = ΔᵀΣ₀⁻¹Δ is the information the population would carry without the gain.
- *Uniform coupling* means β_i = b for every neuron.

Conditional on s, η is independent of ε, so

$$\mathrm{Cov}(r\,|\,s)=\Sigma_0(s)+\sigma_g^2\,(\beta\circ\mu_s)(\beta\circ\mu_s)^\top .$$

## T1. Gain creates an exact differential-correlation term

Substitute μ_A = m + Δ/2 and μ_B = m − Δ/2:

$$\tfrac12\big(\mu_A\mu_A^\top+\mu_B\mu_B^\top\big)=\tfrac12\big[(m+\tfrac\Delta2)(m+\tfrac\Delta2)^\top+(m-\tfrac\Delta2)(m-\tfrac\Delta2)^\top\big]=mm^\top+\tfrac14\Delta\Delta^\top .$$

The cross terms cancel. So with uniform coupling the pooled covariance is

$$\Sigma=\Sigma_0+b^2\sigma_g^2\Big(mm^\top+\tfrac14\Delta\Delta^\top\Big).$$

The last term is exactly a differential (information-limiting) correlation along Δ (Moreno-Bote et al. 2014), with strength b²σ_g²/4.

## T2. Closed form under uniform coupling

Let Σ′ = Σ₀ + b²σ_g² mmᵀ and J = ΔᵀΣ′⁻¹Δ. Then Σ = Σ′ + uuᵀ with u = (bσ_g/2)Δ. The Sherman–Morrison formula gives

$$d'^2=\Delta^\top(\Sigma'+uu^\top)^{-1}\Delta=J-\frac{(b^2\sigma_g^2/4)\,J^2}{1+(b^2\sigma_g^2/4)\,J}=\frac{J}{1+b^2\sigma_g^2J/4},$$

$$\boxed{\frac1{d'^2}=\frac1J+\frac{b^2\sigma_g^2}{4}}$$

- This is Rumyantsev's saturating form 1/d′² = a/n + ε, with the gain contributing exactly ε_gain = b²σ_g²/4.
- As n → ∞, J → ∞ (or to its own limit), and d′² can never exceed 4/(b²σ_g²).

## T3. The ceiling holds for every linear readout and every n

Take any weight vector w, and let a = wᵀμ_A and c = wᵀμ_B. Since Σ₀ ⪰ 0, the gain term alone gives

$$w^\top\Sigma w\;\ge\;b^2\sigma_g^2\cdot\tfrac12\big(a^2+c^2\big).$$

Because (a − c)² ≤ 2(a² + c²),

$$d'^2(w)=\frac{(w^\top\Delta)^2}{w^\top\Sigma w}=\frac{(a-c)^2}{w^\top\Sigma w}\le\frac{2(a^2+c^2)}{b^2\sigma_g^2\,(a^2+c^2)/2}=\frac{4}{b^2\sigma_g^2}.$$

**Direct test.** The bound holds at every population size, so no extrapolation in n is needed. Define

$$R(n)=d'^2(n)\,\frac{b^2\sigma_g^2}{4}.$$

- Uniform coupling implies R(n) ≤ 1, so **R > 1 rejects uniform coupling.**
- R ≤ 1 is uninformative: the population may simply not yet be large enough to reach the ceiling.
- With the complement reference, b = 1 by construction (§E2).
- Code: `src/ceiling_test.py`. Numerical check of T2–T3: `src/gain_theory_check.py`.

## T4/T6. Heterogeneous coupling: the κ law

With heterogeneous β, apply T1 to the vectors β∘μ_s:

$$\Sigma=\Sigma_0+\sigma_g^2\Big[(\beta\circ m)(\beta\circ m)^\top+\tfrac14(\beta\circ\Delta)(\beta\circ\Delta)^\top\Big].$$

**Approximation 1: drop the (β∘m) term.**

- Its effect on d′² is through Δᵀ Σ₀⁻¹(β∘m) = Σᵢ βᵢΔᵢmᵢ/vᵢ (for diagonal Σ₀ = diag v). This is small when tuning differences of both signs occur at all mean rates.
- Empirically the mean-response mode carries < 0.5% of d′² (finding F1).

**Sherman–Morrison on the remaining rank-one term.** Let u = (σ_g/2)(β∘Δ), and define

$$\mathcal A=\Delta^\top\Sigma_0^{-1}(\beta\circ\Delta),\qquad \mathcal C=(\beta\circ\Delta)^\top\Sigma_0^{-1}(\beta\circ\Delta).$$

Then

$$d'^2=I_0-\frac{(\sigma_g^2/4)\,\mathcal A^2}{1+(\sigma_g^2/4)\,\mathcal C}.$$

**Approximation 2: β independent of the information weights.** For diagonal Σ₀, write the per-neuron information weights as wᵢ = Δᵢ²/vᵢ, so that I₀ = Σwᵢ. If β is independent of these weights, then

$$\mathcal A=\textstyle\sum_i\beta_i w_i\approx b\,I_0,\qquad \mathcal C=\sum_i\beta_i^2w_i\approx b^2(1+\mathrm{CV}_\beta^2)\,I_0 .$$

**Result.** Let x = b²σ_g² I₀/4. Then

$$d'^2=I_0-\frac{I_0\,x}{1+(1+\mathrm{CV}^2)x}=I_0\,\frac{1+\mathrm{CV}^2x}{1+(1+\mathrm{CV}^2)x},$$

$$\boxed{\;\frac1{d'^2_{\rm real}}=\frac1{I_0}+\frac{b^2\sigma_g^2/4}{1+\kappa},\qquad \kappa=\mathrm{CV}_\beta^2\,\frac{b^2\sigma_g^2\,I_0}{4}\;}$$

**Limits.**

- **κ → 0** (uniform coupling, or little information): the T2 ceiling, with gain term b²σ_g²/4.
- **κ → ∞**: d′² → I₀ · CV²/(1 + CV²).
  - Information grows without bound and pays a fixed proportional **tax of 1/(1 + CV_β²)**.
  - This is T4's bound I₀(1 − ρ²) with ρ² = 𝒜²/(I₀𝒞) = 1/(1 + CV²), the squared cosine between Δ and β∘Δ in the Σ₀⁻¹ metric.
- κ grows with I₀(n). So the *same* population behaves like a ceiling at small n or low per-neuron SNR, and like a tax at large n or high SNR.

**Accuracy.** Compared with exact linear algebra on tuned populations (von Mises tuning, Poisson-like Σ₀ at two SNR levels, n up to 2,000, CV ∈ {0, 0.5, 1, 1.5}), the closed form has a median relative error of 0.9%, and 88% of cases are within 3%. The worst case is 17% at intermediate κ, which comes from the dropped β∘m term. Script: `src/kappa_closed_form_check.py`.

## T5. What gain normalization leaves behind, and the φ test

The gain is estimated from a reference population as ĝ = 1 + η + δ, where δ is estimation noise independent of the decoded neurons. To first order,

$$\frac{r_i}{\hat g}\approx\mu_i\big(1+(\beta_i-1)\eta-\delta\big)+\varepsilon_i .$$

The normalized data therefore contain two gain-like terms:

1. **Residual η term.** Its coupling is β − 1, with mean b − 1 and sd CV·b. Applying T6 with b′ = b − 1 and b′²(1 + CV′²) = (b − 1)² + CV²b² gives the same κ, and a gain term ((b − 1)²σ_g²/4)/(1 + κ).
2. **δ term.** Its coupling is uniform (−1), so by T2 it adds a ceiling term Var δ/4.

Hence

$$\frac1{d'^2_{\rm norm}}\approx\frac1{I_0}+\frac{(b-1)^2\sigma_g^2/4}{1+\kappa}+\frac{\mathrm{Var}\,\delta}{4},$$

$$\boxed{\Delta_g(n)\equiv\frac1{d'^2_{\rm real}}-\frac1{d'^2_{\rm norm}}=\frac{(2b-1)\,\sigma_g^2/4}{1+\kappa(n)}-\frac{\mathrm{Var}\,\delta}{4}}$$

using b² − (b − 1)² = 2b − 1.

**The φ test.**

- Fit Δ_g(n) = ε₀ + c/n over n ≥ 20.
- Uniform coupling (κ = 0 for all n) predicts ε₀* = ((2b − 1)σ_g² − Var δ)/4.
- The realized fraction of the ceiling is **φ = ε₀/ε₀\***: φ ≈ 1 means a ceiling, φ ≈ 0 a tax.
- φ is reported only where b ≥ 0.75. Near b = 0.5, ε₀* → 0 and the ratio is unstable.
- Code: `src/summarize.py`.

**φ as a function of κ.** If I₀(n) grows linearly, Δ_g(n) ∝ 1/(1 + κ_max n/n_max). Fitting ε₀ + c/n over a fixed n-grid then gives φ as a decreasing function of κ(n_max) alone. These are the theory curves in Fig. 5a (`phi_of_kappa` in `src/make_figures.py`).

**Zero-parameter prediction.**

- The measured gain-normalized curve d′²_norm(n) is inverted for I₀(n) by fixed-point iteration, because κ depends on I₀.
- The measured σ̂_g², Var δ, b and CV_β then predict d′²_real(n), the tax and φ.
- d′²_real is never used. Code: `src/kappa_test.py`.

## E. Estimators

**E1. Unbiased linear information** (Kanitscheider et al. 2015; Gaussian / Wishart assumption)

$$\widehat{d'^2}=\frac{\nu-n-1}{\nu}\,\hat\Delta^\top\hat\Sigma^{-1}\hat\Delta-n\Big(\frac1{T_A}+\frac1{T_B}\Big).$$

- This requires ν > n + 1. With 75 trials per direction, ν = 148, so n ≤ 120 is used.
- Neurons silent in both classes are dropped. This is exact, since their Δᵢ = 0.
- Cross-check: a cross-validated Ledoit–Wolf decoder gives a lower bound (`src/validate_cv.py`).

**E2. Gain estimate**

$$\hat g_t=\frac{\sum_{j\in\mathcal R}x_{tj}}{\sum_{j\in\mathcal R}\mu_{s(t),j}}.$$

- Condition means are computed leave-one-out over trials.
- The reference 𝓡 is disjoint from the decoded neurons. Three choices:
  - outside the decoded group;
  - non-visual units only;
  - the decoded group's own complement. Here ĝ is in units of the group's own mean coupling, so b = 1.

**E3. Model-free gain variance (split-half)**

- Split 𝓡 into random halves. Then ĝ₁ = g + δ₁ and ĝ₂ = g + δ₂, with independent δ₁ and δ₂, so

$$\sigma_g^2=\mathrm{Cov}(\hat g_1,\hat g_2\,|\,s),\qquad \mathrm{Var}\,\delta_k=\mathrm{Var}(\hat g_k)-\sigma_g^2 .$$

- The full-reference estimate ĝ = w₁ĝ₁ + w₂ĝ₂ has Var δ = w₁²Var δ₁ + w₂²Var δ₂, where w_k is each half's share of expected spikes.
- No Poisson assumption is involved, so the same estimator applies to deconvolved calcium.
- Results are averaged over 10 random splits and over conditions (`gain_variance_split` in `src/infolimit.py`).

**E4. Coupling and its heterogeneity**

- Per neuron, regress rᵢ − μᵢ on (ĝ − 1)μᵢ through the origin, giving β̂ᵢ.
- Because Var ĝ = σ_g² + Var δ, the coefficient is attenuated. The mean is corrected as

$$b=\overline{\hat\beta}\,\frac{\sigma_g^2+\mathrm{Var}\,\delta}{\sigma_g^2}.$$

- The true variance of β across neurons is estimated from a split over trials (odd and even), whose estimation errors are independent:

$$\mathrm{Var}_{\rm true}(\beta)\approx\mathrm{Cov}(\hat\beta^{\rm odd},\hat\beta^{\rm even})\ \text{across neurons},\qquad \mathrm{CV}_\beta=\frac{\sqrt{\mathrm{Var}_{\rm true}(\beta)}}{b}.$$

- For the complement reference, β is measured against the group's own gain using random halves of the group (`src/complement_coupling.py`).
- Validation on real-noise surrogates (injected CV 0 / 0.25 / 0.5 / 1 / 1.5) recovers 0.14 / 0.30 / 0.54 / 1.05 / 1.60.

**E5. Uncertainty**

- **Per-mouse CIs for ε₀, φ and the tax:** bootstrap over random neuron subsets (B = 300). These are conditional on the recorded trials.
- **Across mice (primary inference):** one-sided Wilcoxon signed-rank tests, and a bootstrap over mice for the median φ.
- **R:** delete-a-group jackknife over trials (K = 10 folds, stratified by direction). Both d′² and σ̂_g² are recomputed in each fold:

$$\widehat{\mathrm{SE}}^2=\frac{K-1}{K}\sum_{k}\big(R_{(k)}-\bar R\big)^2 .$$

  By the Efron–Stein inequality, the jackknife variance estimate is conservative in expectation.

## N. Noise-mode decomposition (Rumyantsev Fig. 4)

With Σ = Σ_α λ_α e_α e_αᵀ,

$$d'^2=\sum_\alpha\frac{(\Delta\cdot e_\alpha)^2}{\lambda_\alpha}.$$

- The gain loading vector is c = Cov(r, ĝ | s)/Var(ĝ | s), with ĝ estimated from non-visual units only.
- The test statistic is |cos(e₁, c)|. Its null comes from permuting ĝ across trials within each condition.
- Code: `src/noise_modes.py`.
