# NDS Course Datasets & Methods — Tutorial Summary

Compiled 2026-12-07 from the lab notebooks in `~/Desktop/2026_Fall/NDS/` (labs 2–8),
`~/Desktop/lab9_neuropixels_data.ipynb`, and your own lab outputs.
Lab notebooks are by Stephen Spivack (CDS), Fall 2025 versions.

The course used **4 datasets**:

| # | Dataset | Labs | Signal | Brain area | Species | Size |
|---|---|---|---|---|---|---|
| 1 | MT direction tuning | 2, 3 | Single-unit spike times | MT | Monkey | 1 neuron, 180 trials |
| 2 | Motor cortex center-out reach | 4, 5 | Spike counts per window | PMd + M1 | Monkey | 143 neurons, 158 trials |
| 3 | Auditory cortex LFP (Fragile X model) | 6, 7, 8 | LFP voltage traces | Auditory cortex | Mouse (WT vs Fmr1 KO) | 77,418 trials, 32 sessions |
| 4 | Allen Brain Observatory Neuropixels | 9 | Spike times, many regions | Visual cortex, thalamus, hippocampus, midbrain | Mouse | 1 session, hundreds of units |

**BigQuery access:** the original notebooks query `neural-ds-fe73.*`. Your own copies use
`neural-data-science-a352.ephys.*`, which you can access with your NYU account.

---

## Dataset 1 — MT single neuron (Labs 2–3)

### What it is
- **Table:** `neural-ds-fe73.lab1_ephys.mt`, mirrored as `neural-data-science-a352.ephys.mt_neuron`.
  Local copies: `lab03/mt_trials.json` and `NDS-final-project/data/raw/mt_neuron.csv`.
- **One unit:** `A588, U18, #15, OT`, recorded in macaque area MT.
- **Stimulus:** motion in **12 directions**, from 0° to 330° in 30° steps.
- **Trials:** **15 trials per direction, 180 trials in total.**
- **Columns:** `trial_id`, `condition_id`, `condition_angle`, `spike_times` (a JSON list of times in ms), `unit_label`.
- **Windows used in the labs:**
  - Stimulus (active) window: **4000–4500 ms**
  - Baseline window: **0–3000 ms**

### Methods applied
| Method | Lab | Key idea / formula |
|---|---|---|
| Raster plot | 2 | One row per trial, one tick per spike |
| PSTH | 2, 3 | Count spikes per trial with `np.histogram` in 50 ms bins, then average across trials |
| Tuning curve (Cartesian and polar) ± SEM | 2 | Mean rate per direction; SEM = SD/√n |
| Nonlinear least squares | 3 | `scipy.optimize.curve_fit`: θ̂ = argmin Σ(yᵢ − f(xᵢ;θ))² |
| Gaussian tuning fit | 3 | f(x) = a·exp(−(x−b)²/2c²) + d |
| **Von Mises (circular Gaussian) fit** | 3 | r(θ) = A·exp(κ·cos(θ−μ)) + B |
| Baseline subtraction | 3 | r_sub(θ) = r_active(θ) − r_baseline(θ) |

### Your result
- **Fitted preferred direction: ≈ 288°.**
- κ ≈ 1.93 and the peak fitted rate is ≈ 14 Hz.
- Source: `lab03/von_mises_outputs/fit_summary.json`.

**Pitfall:** the starter notebook's initial guess gives a degenerate fit (A < 0, A ≈ −B ≈ 4×10⁴).
- Fix: constrain A, κ ≥ 0.
- Also start μ at the direction with the highest observed rate.

### Fit for a final project?
Weak. It is a single neuron, so no population question is possible. You can ask about:
- trial-to-trial variability, such as Fano factor vs time or direction;
- the timing of the response.

---

## Dataset 2 — Motor cortex reaching, PMd + M1 (Labs 4–5)

### What it is
- **Table:** `neural-ds-fe73.lab4_population_coding.motor_cortex`, mirrored as `...a352.ephys.motor_neuron`.
- **Task:** a monkey makes **center-out reaches to 8 directions**.
- **Neurons:** 143 in total, **65 PMd + 78 M1 ("MI")**, all recorded on the **same 158 trials**.
  - Trials per direction 1–8: 14, 12, 22, 20, 25, 24, 24, 17.
  - Because the trials are shared, this works as a simultaneous population, trial by trial.
- **Columns:** `cell_id`, `brain_area`, `trial_id`, `direction` (1–8), `window`, `spike_count`.
- **Time windows:**
  - `instruction`: target shown; the planning or preparatory period.
  - `go`: go cue; the movement period.
- **Unknown:** the window length is not given, so counts cannot be converted to Hz.

### Methods applied
| Method | Lab | Key idea / formula |
|---|---|---|
| Tuning curves ± SEM for all 143 neurons | 4 | Group by (cell, direction) and take mean, SD and SEM |
| **Cosine tuning fit** | 5 | f(θ) = b + k·cos(θ − θ_pref), fitted with `curve_fit` |
| **Population vector decoding** (Georgopoulos et al. 1986) | 4, 5 | **P** = Σᵢ (dᵢ − bᵢ)·**C**ᵢ; decoded angle = atan2(Py, Px), binned back to the 8 directions |
| Encoding vs decoding framework | 4 | Encoding: rate = f(behaviour). Decoding: behaviour = g(population) |
| Train/test split *(your addition)* | 5 | Fit cosines on 124 trials and decode 34 held-out trials (seed 42) |
| Animation of the population vector | 5 | One frame per trial, made with `FuncAnimation` |

### Your result
On the 34 held-out trials (`lab05/results/decoding_metrics.json`):
- **Accuracy: 23/34 = 67.6%**
- **Median angular error: 13°**
- Mean angular error: 20°

### Fit for a final project?
Good. You can:
- compare PMd and M1;
- compare `instruction` and `go` windows;
- ask about variability vs the decoder.

The Kaufman 2014 output-null idea maps directly onto this data: fit a readout W on `go` and test whether `instruction` activity lies in null(W).

---

## Dataset 3 — Mouse auditory cortex LFP, WT vs Fmr1 KO (Labs 6–8)

### What it is
- **Table:** `neural-ds-fe73.lab6_mouse_lfp.auditory_cortex`, mirrored as `...a352.ephys.mouse_autism`.
- **Mice:** wild type vs **Fmr1 knockout** (the Fragile X / autism model).
- **Stimulus:** pure tones, **22 frequencies × 5 amplitudes**. 96 of these combinations were actually presented to each genotype.
- **Size:** **77,418 trials, 32 sessions.**
  - WT: 25 sessions, 62,571 trials.
  - FMR1: 7 sessions, 14,847 trials.
- **Traces:** 5,001 samples per trial at **1,000 Hz**, covering 0–5 s. **Tone onset is at 2 s**; 0–2 s is the baseline.
- **Columns:** `session`, `condition` (genotype), `frequency`, `amplitude`, `trial`, `trace` (comma-separated voltages).
- **Unknown:** voltage units are not given.

### Methods applied
| Method | Lab | Key idea / formula |
|---|---|---|
| Baseline subtraction | 6–8 | Subtract each trial's mean over samples 0:2000 |
| Mean ± SEM evoked LFP, per session or genotype | 6, 7 | Grid of panels: rows = frequency, columns = amplitude |
| **Gaussian smoothing** | 6 | Ṽ = V ∗ G_σ, using `gaussian_filter1d` (σ in samples, e.g. 50) |
| **Cubic B-spline regression** | 6 | Ṽ(t) = Σ cᵢ Bᵢ⁽³⁾(t), using `LSQUnivariateSpline`; one knot at the trial's trough, in the 2–5 s window |
| **Convolution / boxcar smoothing** | 7 | K_w = (1/w)·𝟙[−w/2, w/2], using `scipy.signal.convolve(mode='same')` |
| **Low-pass / high-pass split** | 7 | V_low = V ∗ K_w (w = 51); V_high = V − V_low |
| Threshold "spike" detection | 7 | High-pass samples above 2.5·SD(high-pass) |
| **FFT** | 8 | V̂(f_k) = Σ V(t_n) e^(−2πi f_k t_n), using `scipy.fft.fft` and `fftfreq` |
| **Spectrogram (STFT)** | 8 | S(t,f) = \|Σ V(τ) w(τ−t) e^(−2πifτ)\|²; Hann window, nperseg = 256, noverlap = 255, nfft = 512 |

### Your results
- `lab07/results/session_summary.csv` gives each session's best stimulus and its trough latency, which is about 260–430 ms after tone onset.
- Lab 8 produced FFT and spectrogram grids for each genotype (`lab08/figures/*.png`).

### Fit for a final project?
Good for a **between-group** question, for example whether Fmr1 KO evoked responses are larger, slower, or carry more low-frequency power.

**Caveat:** sessions, not trials, are the independent units. That gives n = 25 vs 7, so do statistics at the session level.

---

## Dataset 4 — Allen Brain Observatory Neuropixels Visual Coding (Lab 9)

### What it is
- **Source:** the Allen Institute, accessed through the AllenSDK `EcephysProjectCache` (no BigQuery).
  - Your local NWB file: `~/Desktop/lab9_data/ecephys_session_715093703.nwb` (2.9 GB).
  - The project's loader avoids allensdk and uses h5py: `NDS-final-project/src/nwb_io.py`.
- **Recording:** awake, head-fixed mice **passively viewing** stimuli, with several Neuropixels probes at once and hundreds of units across regions.
- **Stimuli:**
  - drifting gratings (8 orientations × 5 temporal frequencies, ~15 repeats)
  - static gratings
  - natural scenes
  - natural movies
  - spontaneous activity
  - Running speed is also recorded.
- **Unit quality filter (Allen default):** `isi_violations < 0.5`, `amplitude_cutoff < 0.1`, `presence_ratio > 0.9`.
- **Areas in your session:**
  - visual cortex: VISp, VISl, VISrl, VISpm, VISam
  - thalamus: LGd, LP, PO, PoT
  - midbrain: APN
  - hippocampus: CA1, CA3, DG

### Methods applied
| Method | Lab | Key idea / formula |
|---|---|---|
| Population spike matrix | 9 | X ∈ ℝ^(N×T), with 50 ms bins over the whole session |
| Z-scoring | 9 | Z_it = (X_it − μᵢ)/σᵢ |
| **PCA** | 9 | `sklearn.decomposition.PCA` on Zᵀ; scree plot and cumulative explained variance |
| Unit–unit correlation matrix *(your extension)* | 9 | Pearson correlation on 50 ms counts, sorted by region (`compute_unit_correlation.py`) |
| **NMF** *(your extension)* | 9 | X ≈ WH with W, H ≥ 0, 10 components; regional enrichment and correlation with running speed (`run_nmf.py`) |

### Your results so far
- **NMF:** component C1 (thalamic: PoT, PO, LP) correlates with running speed, r = 0.42. C5 correlates more strongly, r = 0.62.
  - These are your own extension scripts, not the base lab notebook.
- **Final-project feasibility work** (`src/feasibility.py`, `src/fisher_check.py`):
  - Fano factor of 5–7 per area.
  - Fisher-information ratio, real ÷ trial-shuffled, of 1.2–1.7 across 7 areas.

### Fit for a final project?
The **best** dataset for population or noise-correlation questions. It has many areas, many neurons, repeated stimuli, and running speed for a behaviour/gain control.

---

## Method × dataset matrix

| Method | MT (1) | Motor (2) | LFP (3) | Allen (4) |
|---|:-:|:-:|:-:|:-:|
| Raster / PSTH | ✔ | | | (possible) |
| Tuning curve ± SEM | ✔ | ✔ | | (possible) |
| Nonlinear curve fitting (Gaussian / von Mises / cosine) | ✔ | ✔ | | (possible) |
| Population-vector decoding | | ✔ | | |
| Smoothing / convolution / filtering | | | ✔ | |
| Spline regression | | | ✔ | |
| FFT / spectrogram | | | ✔ | |
| PCA (dimension reduction) | | | | ✔ |
| NMF *(your extension)* | | | | ✔ |

The course guidance says the **regression and dimension-reduction methods taught in the last weeks** also count as course methods.

## Quick reference: what each dataset can answer

- **MT (1):** how one neuron encodes direction. Covers tuning shape, baseline effects, and single-neuron variability.
- **Motor (2):** how a population encodes an upcoming or ongoing movement.
  - PMd vs M1
  - planning vs execution
  - decoding accuracy vs N
- **LFP (3):** how a genetic manipulation changes sensory-evoked field potentials. Covers amplitude, latency, frequency content, and tone tuning.
- **Allen (4):** how variability and covariability are structured across a brain-wide population.
  - noise correlations
  - dimensionality
  - effects of running or brain state
  - comparisons across the visual hierarchy
