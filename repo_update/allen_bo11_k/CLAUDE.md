# CLAUDE.md — NDS final project (Allen Neuropixels, information-limiting noise)

> 给 Claude Code 的交接文档。K 用中英混写，回复用中文 + English technical terms 即可。
> 先读完这份，再读 `notes/decisions.md`（已经定下的事）、`notes/experiment_plan.md`（实验设计，当前版本）和 `src/smoke_test/`（已跑通的代码）。

## 1. 课程要求（硬约束）

- 课程：Neural Data Science grad seminar (NYU DS-GA 3001)。Partner：**Nellie**（pair project）。
- 交付 1：**QDAFI 格式 paper，≤5 页（含 figures）**，PDF 交 Brightspace。
  - Q = Question；D = Do（做了什么，**不是**描述数据）；A = Analysis，写成变量间关系（"if X is …, then Y …"）；F = Findings；I = Interpretation。
- 交付 2：**10 分钟 talk**（最后一节课，QDAFI 格式）。
- **顺序（2026-12-13 更新）**：Rumyantsev paper talk **已结束**。现在：先设计并跑实验 → 做 10 min talk → 最后写 paper。
- 评分：question 清楚、做了什么清楚、答案清楚（QDAFI，先 talk 再 paper）。
- 必须用 **一个课上的 dataset + 课上教过的方法**（decoding、regression、PCA / dimensionality reduction、shuffle controls 等）。外部数据最多做 validation，且需先问老师。
- 课程 lab repo：https://github.com/stephenspivack/neuralDataScience

## 2. 数据

- **Allen Brain Observatory — Visual Coding Neuropixels**（课上 Lab 9–10），session **715093703**，stimulus = **drifting gratings**（8 directions × 5 temporal frequencies，~598 trials，2 s each）。
- ⚠️ Lab 9–10 数据 **不在** 课程 BigQuery（project `neural-ds-fe73`）里。BigQuery 只有 `mt_neuron`（Lab 1–3）、`motor_neuron`（Lab 4–5）、`mouse_autism`（Lab 6–8）。Allen 数据要从 Allen 的公开 S3 拿。
- 公开 S3（no credentials，smoke test 验证过）：
  - `https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache/session_715093703/session_715093703.nwb`（**2.86 GB**）
  - `.../visual-coding-neuropixels/ecephys-cache/units.csv`（51 MB）、`channels.csv`（6.6 MB）、`sessions.csv`
  - 等价写法：`aws s3 cp --no-sign-request s3://allen-brain-observatory/visual-coding-neuropixels/ecephys-cache/... .`
- Smoke test 的 unit counts（default QC：`isi_violations<0.5, amplitude_cutoff<0.1, presence_ratio>0.9` → 970 good units）：

  | area | LGd | VISp | VISl | VISrl | VISpm | VISam | LP | (no VISal) |
  |---|---|---|---|---|---|---|---|---|
  | units | 84 | 62 | 50 | 85 | 53 | 34 | 146 | — |
  | valid trials | 598 | 543 | 598 | 598 | 598 | 513 | 543 | |

  另有 CA1 175、PO 77、DG 33、APN 29 等非视觉区（不用）。Lab 9/10 notebook 默认关了 QC filter（2073 units），我们用的是开了 QC 的版本——论文里要写清楚。
- `invalid_times` 是 **per-probe** 的（probeA、probeC 有无效段）→ 每个 area 的可用 trials 不同（513–598）。
- 每 trial 用 0.05–2.0 s window 的 spike count，转成 **Hz**；running speed 取同一 window 的平均。

## 3. Research question（K 已确认）

**Noise 的方向（information-limiting correlations）决定 population information 随 N 的 scaling law。**

- 模型：`1/I(N) = a/N + ε`，即 `I(N) = N / (a + εN)`，saturation `I∞ = 1/ε`（Moreno-Bote 2014；Kafashan 2021 的拟合形式；Rumyantsev 2020 的 `(d′)² = s·n/(1+εn)` 是同一形式）。
- 比较 **real vs trial-shuffled**（within-condition shuffle 破坏 noise correlations → 理论上 ε≈0、I 线性增长）。
- **Running-speed gain（Goris 2014 风格的 shared gain）** 当作一种 *可抵消* 的 shared noise：regress 掉 running 后看 ε 和 real/shuffle 比。
- 沿 **visual hierarchy**（LGd → VISp → VISl/VISrl → VISpm/VISam，加 LP）比较 ε 和 a。
- Story（smoke test 支持的初步版本）："两种 shared noise"：running gain = 大但可抵消（甚至让 real > shuffle）；residual = 小但 information-limiting（ε>0）。
- Gap：Allen NP 上已有工作（Siegle 2021、Akella 2025、Iyer 2022）没拟合过 I vs N；info-limit 文献（Kafashan、Rumyantsev、Stringer）主要是 V1 2-photon 且排除/没建模 running。

## 4. References

| 用途 | Paper |
|---|---|
| **Talk paper**（K = Person 2） | Rumyantsev et al. 2020 *Nature* 580:100, "Fundamental bounds on the fidelity of sensory cortical coding"（free manuscript: https://par.nsf.gov/servlets/purl/10291287）。10 mice, 8,029 neurons, ε≈0.0019, 排除 running trials |
| 公式来源 | Kafashan et al. 2021 *Nat Commun*（PMC7817840）：mouse V1, 8 dirs, `1/I = a/N + 1/I∞` |
| 理论 | Moreno-Bote et al. 2014 *Nat Neurosci*, "Information-limiting correlations" |
| Counterpoint | Stringer et al. 2021 *Cell*, "High-precision coding in visual cortex"（认为 no saturation in practice） |
| Gain noise | Goris, Movshon & Simoncelli 2014 *Nat Neurosci*, "Partitioning neuronal variability"（σ_G²） |
| Shared variability | Lin, Okun, Carandini & Harris 2015 *Neuron*（并且预测某些 shared noise 在特定角度有害——要检查） |
| 同一数据集 | Akella et al. 2025 *Nat Commun*（Allen NP, variability / brain states） |
| 方法 | Kanitscheider et al. 2015（bias-corrected linear Fisher information） |

Citation 细节（页码、DOI）尚未全部核对，写 paper 前要逐条 verify。

## 5. Smoke test 结果（cloud 上跑的，代码在 `src/smoke_test/`，结果在 `results/smoke_test/`）

- Bias-corrected linear Fisher（相邻 direction pair 平均，TF 当 nuisance）在 **N=30**：real/shuffle = **1.09–1.31**（LGd 1.31, VISp 1.24, VISrl 1.23, VISl 1.19, LP 1.13, VISpm 1.10, VISam 1.09）。即 real > shuffle，correlations 看起来"帮忙"。
- **Regress 掉 running 后** ratio ≈ 1.0（0.97–1.13）→ real 的优势主要来自 running gain。
- I(N) 拟合（N 到 min(n_units,100)）：regress running 后 **ε>0 in 5/6 areas**（RL 例外，CI 含 0），shuffle ε≈0；大 N 时 shuffle 反超 real。LP ε 最大（~0.019）。
- CV LDA decoding（8 directions）real 0.50–0.73 > shuffle 0.46–0.66。Fano 4.7–7.5（2 s window，偏大，要检查是否因为 TF 混在一起）。
- **未解决的 discrepancy**：friend（Xinyu）的 V1 real/shuffle = **1.67**，我们 = **1.24**；她的范围 1.20–1.67。可能原因：naive vs bias-corrected、unit 选择（responsive only?）、window、是否分 TF、direction pair 定义、QC filter 开没开、30 个 neuron 是否固定 subset。需要拿到她的代码/设定对齐。
- 1/ε 外推远超 34–146 个 neurons，**I∞ 只能当 extrapolation 报告**。

## 6. Pipeline（当前版本）

0. **Data**：下载 NWB + units/channels csv → `load_allen.py` → per-area `X (trials × units, Hz)`, `ori`, `tf`, `run`, `valid` → `allen_dg.npz`。
1. **QC / sanity**：unit counts per area、per-area valid trials、tuning curves、running 分布（fraction stationary）。
2. **Decoding baseline**：CV LDA (shrinkage) real vs within-condition shuffle（label-shuffle 作 chance）。
3. **Fisher information**：bias-corrected linear Fisher, adjacent-direction pairs；real vs shuffle at fixed N。
4. **I(N) curves**：random neuron subsets，N grid，real / shuffle / running-removed；拟合 `N/(a+εN)` vs linear（ΔAIC），bootstrap CI on ε。
5. **Noise geometry**：noise PC1 vs signal direction 夹角、noise variance along Δμ（real vs diag）、PC1 vs gain 方向；Goris σ_G² per area。
6. **Hierarchy comparison**：ε、a、ratio、σ_G² vs area（hierarchy score 可用 Siegle 2021 的）。
7. **Write-up**：QDAFI paper + figures + talk。

## 7. 需要你（Claude Code）想清楚并改进的问题

1. **Fisher bias with few trials**：每个 direction pair ~120–150 trials（含 5 TFs），N 到 100 时 `N/T` 不小。Kanitscheider correction 够吗？要不要只用一个 TF（trials 更少但更干净）？用 simulation（已知 ε 的 surrogate）验证 estimator 在我们的 N/T 下无偏。
2. **Extrapolating 1/ε**：只有 34–146 neurons，ε 的 CI 宽。考虑：只报告 ε 及 CI 而不报 I∞；或用 decoder-based / cross-validated estimator 做对照；或换成"real 与 shuffle 曲线的分离点"这类不依赖外推的指标。
3. **Multiple sessions**：只用 715093703 还是加其他 Allen sessions（更多 areas、更多 neurons、可做 across-session stats）？**待老师回复**（已发邮件）。代码要写成 session-agnostic。
4. **Running regression 方法**：现在是对 residual 做单一 linear regression on speed。替代：multiplicative gain model（Goris / Lin 2015 的 affine model）、按 running/stationary 分组（Rumyantsev 是直接排除 running）、pupil 也可作为 state 变量。不同方法 ε 会不会变？
5. **Decoder vs Fisher info**：Fisher 是 local（相邻 45°）且线性的；decoding accuracy 是 global 的。论文主指标选哪个？至少要做一致性检查。注意 45° 对 Fisher（局部近似）是否太粗。
6. **Statistics**：subset 之间不独立（重复抽同样 neurons）→ SD 不是 SE。用 bootstrap over trials（within condition 重采样）给 ε CI；areas 之间比较要 permutation / bootstrap 差值。拟合用 weighted least squares 还是 fit on 1/I？
7. **Friend's 1.67 vs 1.24**：设计一个对齐实验，逐一改变设定看哪个让 V1 ratio 变化最大。
8. **Lin 2015 的预测**：某些角度下 shared noise 有害，检查不同 direction 差（45° vs 90°）下 ratio 是否变化。
9. **Figure plan（≤5 页，大约 4 figs）**：
   - Fig 1：数据 + 方法示意（areas、gratings、real vs shuffle 示意）。
   - Fig 2：I(N) 曲线 real / shuffle / running-removed（每 area 一个 panel 或 VISp 代表 + 其余 inset）。
   - Fig 3：running gain 解释 real>shuffle（ratio before/after，σ_G²）。
   - Fig 4：ε（± CI）across hierarchy。

## 8. 第一步（✅ 2026-12-13 已完成，见 `results/stage0_repro/`）

实际位置：项目根目录 = `/scratch/qt2113/NeuralDataScience/`（不是 nds_final），env = `.venv/`（Python 3.13 venv，用 `.venv/bin/python -I`），数据在 `data/allen/`。970 units 和表格全对；`analysis_allen.py` 复现 smoke JSON 471 个数字，0 差异。

在 NYU **torch** HPC 上：

1. 在 `/scratch/$USER/nds_final/` 建项目目录（home quota 小，数据和 env 都放 scratch；注意 scratch 有 purge policy，代码要 git 备份）。
2. 建 Python env（conda / venv，按 NYU HPC 推荐方式）：`numpy scipy pandas h5py scikit-learn matplotlib`。
   - **AllenSDK 可选**：它 pin 老版本依赖，容易冲突；smoke test 没用它，直接 h5py 读 NWB + csv 就够。若要装，单独建一个 env。
3. 下载数据到 `/scratch/$USER/nds_final/data/allen/`（2.86 GB，大文件在 compute job 或 data-transfer node 上跑，别在 login node 上卡住）：
   ```bash
   BASE=https://allen-brain-observatory.s3.amazonaws.com/visual-coding-neuropixels/ecephys-cache
   mkdir -p data/allen && cd data/allen
   wget -c $BASE/units.csv $BASE/channels.csv $BASE/sessions.csv
   wget -c $BASE/session_715093703/session_715093703.nwb
   ```
4. 验证：`python -I src/smoke_test/load_allen.py data/allen/session_715093703.nwb data/allen/units.csv data/allen/channels.csv data/allen/allen_dg.npz`，确认输出 **970 good units** 和上面表格的 per-area counts / valid trials。对不上就先停下来查。
5. 然后再跑 `analysis_allen.py`，确认能复现 `results/smoke_test/res_allen.json` 的数字（random seed 0）。
   - 注意 `curves_running.py` 里 hard-code 了 `allen_dg.npz` 和从 cwd 读 `analysis_allen.py`，要改成参数。

## 9. 建议的项目目录

```
nds_final/
├── CLAUDE.md              # 本文件
├── docs/                  # 课程要求、QDAFI 说明、paper notes、friend's doc
├── notes/decisions.md     # 已定决策 + 日期（append-only）
├── src/
│   ├── smoke_test/        # 原始 smoke-test 代码（不改，作参照）
│   └── ...                # 正式 pipeline（重构后的模块）
├── results/smoke_test/    # smoke-test JSON（用来对照复现）
├── data/ -> /scratch/...  # 不进 git
└── figures/
```

工作习惯：每个分析决定（window、QC、estimator、拟合方法）都在 `notes/decisions.md` 记一行；大计算用 `sbatch`；结果存 JSON + 生成 figure 的脚本分开。

## 10. 当前代码与结果（2026-12-19 清理后）

清理前的完整状态在 git commit `503bf16`（smoke test、stage-0 复现、旧模板、A/B/C 对比页、日志都在那里）。上面 §5/§8 提到的 `src/smoke_test/` 已删除。

| 步骤 | 代码 | 输出 |
|---|---|---|
| 数据 | `src/nds/download_allen.sbatch`, `src/saturation/load_allen.py`, `run_session.sbatch` | `results/saturation/dg_<sid>.npz` |
| 饱和基线（前置） | `src/saturation/saturation.py`, `summarize.py`, `sim_power.py`, `d2_sim.py` + `d2_summary.py` | `results/saturation/`, `results/d2/` |
| 实验 A/B/C | `src/exp_factors/`（含 `common.py`）, `src/exp_merged/`, `src/exp_original/` | `results/exp_*` |
| ĝ 可靠性、E1 校准 | `src/calib/` | `results/calib/` |
| 机制 / 几何 | `src/mech/`（fan, fan_null, three_methods, plane, geom_eps） | `results/mech/` |
| 页面数据 | `src/nds/site/make_results_data.py` → `make_fig_data.py` → `add_three_data.py` | `src/nds/site/main_data.json` |
| 图 | `src/nds/site/make_site_figs.py`（前置、SQ1、示意、补充）, `make_ana_figs.py`（A、SQ2、SQ3；还读 Nellie 仓库 `allen_bo11_k/results/prof`） | `docs/site/figs/*.png/svg/pdf`, `ana_numbers.json` |
| 页面 | `src/nds/site/build_plan_page.py` + `plan_v3_template.html`（中）/ `plan_v3_en_template.html`（英） | `docs/site/nds_plan.html`, `nds_plan_en.html` |
| 论文 SQ3 c（Typst） | `notes/typst_sq3c_prompt.md` | — |
