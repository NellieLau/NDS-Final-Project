# Shared gain and V1 information saturation: from the professor's simulation to a validated gain correction

**Data:** Allen Brain Observatory 1.1, the 30 mice with V1 recordings.
**Pipeline:** K's Plan C:
- 40 direction × temporal-frequency (TF) conditions;
- pooled within-condition covariance;
- bias-corrected linear Fisher information (LFI) I(n) over 400 fixed neuron orderings;
- f′ from 8 adjacent-direction pairs (45° steps);
- saturation q = 1/n½ (the intercept/slope of 1/I against 1/n). All q values are ×10⁻³.

**Gain estimate:** ĝ, from units outside V1 (K's estimator).

**Statistics:** mice are the independent unit throughout. Tests are paired Wilcoxon signed-rank; 95% CIs bootstrap the median over mice.

**Code and outputs:** code is in `../../src/prof/`; per-mouse outputs and summaries are in this folder.

## 0. Reproduction
Plan C reproduced exactly in all 30 mice (max |Δq| = 10⁻¹⁶). Median q: original 2.52, divided by ĝ 1.41, regressed on ĝ 3.62.

## 1. The professor's simulation: do division and regression recover the gain-free information?
**Model:** K's E1 generative model. Each mouse's fitted tuning, noise and heterogeneous multiplicative coupling k_i are used. Both populations share the same private noise; they differ only in whether the gain fluctuates. The gain used for correction is either the true gain or a noisy one, with noise matched to the measured within-area reliability (r = 0.976). 30 mice × 20 repetitions. Script: `sim_curves.py`; summary: `sim_summary.txt`, `fig_sim_curves.png`.

| | q | q − truth | I(n) bias (n ≥ 10) |
|---|---|---|---|
| Gain-free truth | 1.30 | — | — |
| Uncorrected | 4.29 | +2.95 | −30% |
| Division, true g | 0.87 | −0.48 | −13% |
| Division, noisy g | 1.26 | −0.15 (n.s.) | −16% |
| Regression, true g | 6.13 | +4.23 | −29% |
| Regression, noisy g | 6.02 | +4.09 | −29% |
| Division applied to gain-free data | 5.40 | **+4.30** | −34% |

- **Regression:** it raises q because a fixed coefficient cannot remove the stimulus-dependent, signal-aligned part of a multiplicative gain.
- **Division:** it gets q roughly right but underestimates I(n), because it also divides the private noise. Applied to data with no gain, it creates large spurious saturation.
- **Cross-area reliability (r = 0.81):** division +1.09, regression +3.65.

## 2. Alignment analysis (Nellie): does noise–signal alignment predict the saturation change?
X = cos²(e₁, Δμ) and Y (q after correction − q before) were estimated on independent stimulus-stratified trial halves, one point per mouse (`align_sat.py`; `align_summary.txt`).
- **Alignment:** median X = 0.023 (N·X = 1.38, i.e. near chance).
- **Split-half reliability:** X 0.43, Y_div 0.64, Y_reg 0.81.
- **Division:** ρ(X, Y_div) = −0.20 [−0.39, 0.04], p = 0.12.
- **Regression:** ρ(X, Y_reg) = +0.30 [−0.00, 0.55], p = 0.025 (Holm-adjusted 0.050). This is not robust: with X at matched N₀ = 35 it is +0.07 (p = 0.67), and with N·X it is +0.19 (p = 0.17).
- **Verdict:** no robust support.

## 3. How does the gain modulate V1? Additive vs multiplicative
Five models were compared with 10-fold cross-validation stratified by condition and repeated 3 times, identical folds for every model, all parameters from training trials (`gain_models.py`; `gainmodel_summary.txt`, `fig_gainmodel.png`). The score is the out-of-sample R² of trial-to-trial variance.

| Model | Description | R² |
|---|---|---|
| Additive | per-neuron β_i (= Plan C's regression) | 0.193 |
| Uniform division | k_i = 1 | 0.144 |
| Common k | one k per mouse | 0.151 |
| Multiplicative | per-neuron k_i | 0.235 |
| Mixed | β_i + k_i·μ_i(s) | 0.239 |

- **Multiplicative beats additive:** +0.032 [0.023, 0.039], 29/30 mice.
- **The additive term adds little:** mixed − multiplicative is +2%.
- **Coupling is heterogeneous:** per-neuron k_i − common k is +46%, 30/30 mice. k_i split-half reliability is 0.83, the noise-corrected spread (CV) is 1.17, and 16% of k_i are negative.
- **Gain sensitivity is proportional to rate:** slope 0.86 Hz per unit gain per Hz; within-neuron Spearman 0.25, positive in 30/30 mice.
- **Model recovery in matched simulations:** 25–30/30.
- **Verdict:** heterogeneous multiplicative coupling. Fixed-coefficient regression is misspecified, and uniform division's k = 1 does not hold neuron by neuron (the population mean k is 0.88).

## 4. Neuron-specific division
r / max(1 + k_i(ĝ − ḡ), 0.5), with k_i cross-fitted on Plan C's 2-fold split (`mkcorr.py`, `sim_mk.py`, `mk_real.py`; `mk_summary.txt`, `fig_mk.png`).

**Stability rule:** the 0.5 floor was fixed from the real denominators before any saturation was computed. It touches 3.8% of entries, mostly in neurons with k_i < 0 or k_i > 2. Alternative rules gave Δq −1.20 (floor 0.1) and −1.43 (leave affected neurons uncorrected).

**Simulation (noisy ĝ):**
- q error +0.03 (Gaussian) and +0.30 (Poisson-like).
- I(N) error −13% (Gaussian) and −9% (Poisson-like).
- No-gain artifact Δq −0.01.

**Real V1:** q 2.52 → 1.58, Δq −1.23 [−1.70, −0.77], 25/30 mice, p = 5×10⁻⁵.

## 5. Stimulus-dependent subtraction
r − k_i·μ_i(s)·(ĝ − ḡ_s) (`subcorr.py`, `sim_sub.py`, `sim_sub2.py`, `sub_real.py`; `sub_sim_summary.txt`, `sub_real_summary.txt`, `fig_sub.png`).

**Construction:**
- ĝ is centred within each condition over all trials, so f′ is preserved.
- k_i and μ_i(s) are fitted on training folds only.
- There are no denominators.

**Theory:**
- With the true k, μ and g, subtraction returns exactly the gain-free data under additive noise, and the exact pooled covariance under Poisson-like noise.
- Only fully multiplicative noise (Y = G·(μ + η)) favours division.

**Real noise is close to Poisson-like.** Noise variance scales with gain at a calibrated exponent of 1.22 [IQR 1.00, 1.39], where 0 = additive, 1 = Poisson-like and 2 = fully multiplicative. The estimator was calibrated in matched simulations with known exponents.

**Results:**
- Oracle subtraction: I(N) error 0.0% (Gaussian), +0.4% (Poisson-like).
- Fitted subtraction (10-fold): I(N) error −3.3% (Gaussian), −3.5% (Poisson-like), −6.0% (fully multiplicative), −18.6% (cross-area ĝ).
- No-gain control: Δq ≈ 0, I(N) −0.03%.
- Real V1: Δq −1.52 [−1.96, −1.06], 26/30 mice, p = 3×10⁻⁷. Information rises +34% at n = 10 and +43% at n = N, in 30/30 mice.
- Shuffled-ĝ control: Δq +0.02, I(N) −0.8%.
- f′ change: 0.6%.

## 6. Fair 2×2: subtraction itself, or more training data?
All four cells use one implementation (`correct_v2`, no shrinkage), the same simulation realisations, partitions, ĝ and metrics (`sim_fair.py`, `fair_real.py`, `summarize_fair.py`; `fair_summary.txt`, `fig_fair.png`). The 2-fold division cell reproduces Section 4 exactly.

I(N) error in simulation (noisy ĝ unless noted; 30 mice × 20 repetitions):

| Scenario | Division, 2-fold | Division, 10-fold | Subtraction, 2-fold | Subtraction, 10-fold |
|---|---|---|---|---|
| Gaussian | −12.9% | −13.0% | −4.0% | −3.3% |
| Poisson-like | −8.9% | −8.9% | −3.8% | −3.5% |
| Fully multiplicative | −5.6% | −5.3% | −6.5% | −6.0% |
| Cross-area ĝ | −25.2% | −25.2% | −19.1% | −18.6% |
| Gaussian, true g | −10.1% | −10.1% | −0.7% | −0.0% |
| No gain (Gaussian / Poisson-like) | −0.3% / −0.8% | −0.2% / −0.6% | −0.3% / −0.6% | −0.2% / −0.5% |

- **The improvement is the method, not the training data.** Subtraction itself accounts for **92–100%** of the improvement (Shapley share) under Gaussian, Poisson-like, cross-area and true-gain scenarios. Going from 2 to 10 folds changes the error by at most 0.7 percentage points.
- **Fully multiplicative noise is the exception:** division is better there by 0.3–0.8 points.
- **q accuracy** is similar between methods, except with cross-area ĝ, where subtraction is worse by 0.28.
- **Correction to an earlier internal statement.** The 2-fold subtraction's weaker result (−8.9%) came from centring ĝ within condition × trial half, which leaves part of the gain uncorrected. It was not due to having less training data; centred within condition, it reaches −4.0%.

**Real V1:**
- Subtraction vs division: Δq −0.24 at 2-fold and −0.20 at 10-fold (20–21/30 mice, p ≈ 0.02–0.03). The I(N) ratio is 1.043 (higher in 26/30 mice), against 1.049 predicted by the Poisson-like simulation.
- 10-fold vs 2-fold: Δq +0.03 to +0.04 (n.s.), I(N) ratio 1.00. 10-fold mainly reduces the variability of q across partitions (SD 0.03 vs 0.10–0.13).

| Cell | Median q | Δq vs original [95% CI] | Mice lower |
|---|---|---|---|
| Division, 2-fold | 1.58 | −1.23 [−1.70, −0.77] | 25/30 |
| Division, 10-fold | 1.54 | −1.08 [−1.56, −0.74] | 25/30 |
| Subtraction, 2-fold | 0.96 | −1.73 [−2.05, −1.03] | 26/30 |
| Subtraction, 10-fold | 1.18 | −1.52 [−1.96, −1.06] | 26/30 |

## 7. Stimulus labels: conditioned information estimation vs label-free decoding
**Where labels enter:**
- **All methods:** the LFI estimate itself, through condition means and the within-condition covariance.
- **All corrections:** the normaliser of ĝ.
- **Regression and subtraction:** centring ĝ within condition.
- **Subtraction only:** the trial's own μ_i(s).

**No test-trial leakage:**
- No V1 response enters its own correction (cross-fitting).
- f′ is preserved.
- With ĝ shuffled within condition, no method gains information (I(N) −0.8% to −1.7%).

**ĝ's own label dependence is negligible.** A label-free normalisation (global means) correlates with Plan C's ĝ at 0.999 within condition (minimum 0.995). Only 7.9% of the label-free ĝ variance is stimulus-locked, and per-condition normalisation removes it.

**Two different quantities:**
- **Stimulus-conditioned estimation (subtraction).** This estimates the information of the gain-free counterfactual population, which is what the simulations validate (I(N) within about 3–4% of truth).
- **Label-free decoding (division).** A linear readout of gain-normalised responses needs no stimulus label beyond ĝ, so it is implementable by a label-free decoder. Its Δq of −1.23 is achievable downstream. It underestimates the gain-free information by about 9–13% because it divides the private noise.

**Subtraction is not label-free at Plan C's 45° steps.** A label-free linear decoder that receives ĝ as an extra input must use one coefficient for both stimuli of a pair. It therefore keeps a residual ±k_i·Δμ_i/2·(ĝ − ḡ), which lies along the signal. Adding this term's covariance inside the same estimator gives:
- I(N) 27% below the stimulus-conditioned value (15% below at n = 10);
- q = 4.37 (vs 2.52 original), i.e. more saturation, although I(N) is 2.6% above the original.

This analytic audit assumes a linear decoder with ordinary-least-squares coefficients. The cost scales with the squared stimulus step and vanishes for fine discrimination.

## 8. Conclusions
1. **Best recovery of gain-free information:** stimulus-dependent subtraction. In simulation its I(N) error is about 3–4% under Gaussian and Poisson-like noise, against 9–13% for neuron-specific division and about 30% for regression. The gain is due to the method (≥92%), not the extra training data.
2. **Saturation decreases after neuron-specific gain correction in real V1:**
   - by −1.5 (≈ −47%, 26/30 mice) for the gain-free counterfactual (subtraction);
   - by −1.2 (25/30) for a label-free readout of gain-normalised responses (division).
3. **Shared gain contributes to saturation.** With ĝ at within-area reliability, subtraction recovers 89–100% of the gain-induced change in q in simulation, but only 50% at cross-area reliability. The real reduction is therefore probably a lower bound on the gain's contribution. Saturation persists after correction (q > 0 in 20/30 mice).
4. **Regression should not be used**, and **uniform division should be replaced** by a neuron-specific correction.

## 9. Limitations
- **ĝ is a proxy from outside V1** (cross-area reliability about 0.81). All methods under-correct with it (−16% to −25% I(N) error in simulation). Any non-gain fluctuation shared between the reference areas and V1 is also treated as gain.
- **The simulations assume the fitted multiplicative model** (supported by Section 3) and three noise families. Real noise lies between Poisson-like and fully multiplicative (exponent about 1.2); only the fully multiplicative case favours division.
- **q is a fitted shape parameter with a wide spread across mice**, and its IQR includes negative values. Complete I(n) curves are in the per-mouse JSON files.
- **Scope is Plan C only:** pooled covariance and 45° comparisons. The label-free audit is an analytic, linear-decoder approximation.
- **Single dataset:** the 8-mouse Functional Connectivity analysis (H1–H3) was not reanalysed with these corrections and is kept as separate evidence.

## Reproduce
Run from `allen_bo11_k/` with numpy, scipy, pandas and matplotlib. Inputs:
- `results/saturation/dg_<sid>.npz`, from K's loader via `dl_one.sh`. These files are not committed (`*.npz` is in `.gitignore`).
- `results/calib/ghat_reliability.json`.

On macOS, set `VECLIB_MAXIMUM_THREADS=1` when running mice in parallel. Each script below takes a session id `<sid>`; `summarize_*.py` aggregates the per-mouse results.

| Analysis | Per-mouse script(s) | Summarizer |
|---|---|---|
| Reproduction | `repro_c.py` | — |
| Professor's simulation | `sim_curves.py <sid> 20` | `summarize_sim.py` |
| Alignment | `align_sat.py <sid> 10 5` | `summarize_align.py` |
| Modulation models | `gain_models.py` | `summarize_gain_models.py` |
| Neuron-specific division | `sim_mk.py`, `mk_real.py` | `summarize_mk.py` |
| Subtraction | `alpha_real.py` (all mice), `sim_sub.py`, `sim_sub2.py`, `sub_real.py` | `summarize_sub.py sim\|real` |
| Fair 2×2 | `sim_fair.py`, `fair_real.py` | `summarize_fair.py` |

Session ids are listed in `results/exp_factors/v1_sessions.txt`.
