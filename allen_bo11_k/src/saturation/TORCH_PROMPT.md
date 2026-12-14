# 给 Torch 上 Claude Code 的 prompt + guidance（saturation baseline）

用法：把本文件夹 `saturation-baseline/` 和之前的 `handoff/` 一起拷到 Torch 上的项目 repo（建议 `handoff/` 的内容放 repo 根目录，本文件夹放 `src/saturation/`），然后把下面「PROMPT」整段粘贴给 Claude Code。

---

## PROMPT（整段复制）

```
先读 CLAUDE.md 和 notes/decisions.md（项目背景、课程约束），再读 src/saturation/TORCH_PROMPT.md 的 “Guidance” 部分，然后做下面的任务。回复我用中文 + English technical terms。

任务：在 Torch 上重跑并扩展 “saturation baseline”（sub-question 1：Allen Visual Coding Neuropixels 的各视觉区里，linear Fisher information I(N) 是否随 neuron 数 N 饱和）。代码已在 src/saturation/（saturation.py、load_allen.py、sim_power.py、make_fig.py），是在小云端机器上写的，方法已定，不要改方法，只做工程化和扩展：

1. 先找数据：Torch 上已经有 Allen 数据（找 NWB 的路径，可能是 AllenSDK cache 结构 session_<id>/session_<id>.nwb，以及 units.csv / channels.csv）。不要重新下载已有的文件。告诉我找到了哪些 BO1.1（brain_observatory_1.1）session。
2. 复现：对 session 715093703 和 756029989 跑 load_allen.py → saturation.py，结果要和 Guidance 里的 “云端参考数” 对得上（I_end 允许 ±2% 的随机差）。对不上先停下来告诉我。
3. 扩展到所有合格 session：BO1.1 里每个区 ≥30 个 good units 才算该区可用（用 src/saturation/bo11_counts.csv 或自己从 units.csv 重算）。每个 session 一个 SLURM job（CPU 就够；想用 GPU 就把 Cholesky/solve 改成 torch float64，但结果必须和 numpy 版一致）。
4. 汇总：用 make_fig.py 的逻辑出表 B2（每区：session 数、截距>0 的比例、n½ = slope/intercept、单侧 t 检验 p，合并用 sign test）、real ÷ shuffle、masked 线性外推误差；再出一张 1/I vs 1/N 的图（每区一个 panel，每个 session 一条线）。
5. 不要做：不要换成 bootstrap with replacement；不要把 AIC/WAIC 当主检验；不要把 neuron 跨 session 拼在一起；不要用 time-series 模型。
6. 每一步结束告诉我：做了什么、结果数字、和云端参考是否一致、下一步打算。代码 commit 到 repo（commit message 写清楚）。
```

---

## Guidance（Claude Code 要读的细节）

### 数据和预处理（load_allen.py）
- 刺激：drifting gratings，8 方向 × 5 TF（1, 2, 4, 8, 15 Hz），contrast 固定。每个 trial 取 **0.05–2.0 s** 的 spike count，换成 **Hz**。running speed 取同一窗口的平均，<1 cm/s 记为 stationary。
- Unit QC（Allen 默认）：`isi_violations < 0.5`、`amplitude_cutoff < 0.1`、`presence_ratio > 0.9`。area 来自 channels.csv 的 `ecephys_structure_acronym`。
- `invalid_times` 是 **per-probe** 的：一个 area 只用该 area 所有 unit 都有效的 trial。**有的 session 的 NWB 里没有 `invalid_times`**（751348571、755434585），这时全部 trial 有效（代码已处理）。
- 输出 `dg_<session>.npz`：X（trials × units，Hz）、area、unit_id、ori、tf、t0、run、valid。

### 信息量（saturation.py）
- 相邻 45° 方向 pair，共 8 个 pair；每个 pair 内对 5 个 TF 取平均：f′ = (μ₂ − μ₁)/δθ，δθ = π/4，单位 rad⁻²。
- Σ = **pooled** residual covariance：所有 40 个 方向×TF condition 减去各自 condition mean 后合并，自由度 ν = trial 数 − condition 数。原因：每个方向只有约 70 个 trial < N，pair-specific Σ 不可逆（Kafashan 要求 trial ≥ N）。pair-specific 只作为 N ≤ ν/2 的 check。
- I(n) 用 prefix trick：随机打乱 neuron 顺序（400 种），L = chol(Σ_perm)，z = L⁻¹f′_perm，I(n) = cumsum(z²)。
- 去偏（Kanitscheider 2015）：I_corr = I·(ν−n−1)/ν − n·(1/T₁+1/T₂)/δθ²。
- Shuffle：在每个 方向×TF condition 内独立打乱每个 neuron 的 trial（8 次）。
- 主指标：**1/I 对 1/N 回归（n ≥ 10）**，截距 = ε = 1/I∞，斜率 = 1/c，**n½ = slope/intercept = I∞/c**（达到一半上限的 neuron 数；Kafashan N95 = 19·n½；Rumyantsev 1/ε 也是 n½）。两篇论文的 n½ 都约为 500。
- 次要：lin / lim / pow 三个模型对增量的 Gaussian likelihood（Kafashan 式）+ AIC；masked prediction（只用前半段 N 拟合 lin，看后半段的误差）；80% trial subsampling **without replacement**（60 次）给不确定度；all vs stationary 两种 trial 集合。

### 统计检验（为什么要多 session）
- 检测力模拟（sim_power.py，真实 n½ 已知）：
  - 单个 session 的 AIC 几乎测不出饱和：N ≤ 85 时，即使 n½ = 100 也只有 0–20%。
  - **5 个 session 的截距单侧 t 检验**：N = 85、n½ = 500 时 power 约 95%；N = 146 时 100%；无饱和时假阳性约 10%。
- 所以主检验 = 每区跨 session 的截距 > 0（t 检验）；所有区合并用 sign test（LP、LGd 这种低信息区的截距会很负，拉偏均值）。

### 云端参考数（all trials；I_end = 最大 N 处的 I，rad⁻²）

| session | area | N | I_end real | I_end shuffle | intercept |
|---|---|---|---|---|---|
| 715093703 | LGd | 84 | 58.4 | 42.5 | −0.0016 |
| 715093703 | VISp | 62 | 121.3 | 110.6 | 0.0008 |
| 715093703 | VISl | 50 | 98.7 | 96.6 | 0.0001 |
| 715093703 | VISrl | 85 | 123.1 | 109.2 | −0.0004 |
| 715093703 | VISam | 34 | 71.4 | 68.9 | −0.0002 |
| 756029989 | VISp | 55 | 152.8 | 173.2 | 0.0009 |
| 756029989 | VISal | 54 | 158.6 | 163.8 | 0.0005 |
| 756029989 | VISpm | 95 | 75.9 | 90.8 | 0.0019 |
| 756029989 | LP | 34 | 9.3 | 4.3 | −0.0511 |

（shuffle 有随机性，±3% 正常；real 应该几乎完全一致。）

### 目前的初步模式（2 个 session，需要更多 session 确认）
- V1、AL、PM：截距 > 0，n½ ≈ 400–600（和 Kafashan / Rumyantsev 的 ~500 同量级），而且 real ≤ shuffle，即 noise correlation 在限制信息。
- LGd、LM、RL、LP、AM：截距 ≤ 0，real > shuffle（running gain 让 correlation “帮忙”），看不到饱和。

### 之后的扩展（定了 RQ 再做，先别做）
- running vs stationary：饱和是改变 c（斜率）还是 ε（上限）。Kafashan Supp Fig 4–5 已做过 V1 的高/低速度对比（running → I∞ 更高），我们的新意是多脑区 + ephys + c vs ε。
- noise PC / NMF 和 f′ 的夹角（Kafashan Fig 8 式）。
- 早窗口 0.05–0.25 s vs 晚窗口 0.25–2 s。

### Kafashan 源码对照
- GitHub：https://github.com/DrugowitschLab/SensoryInformationScaling（MATLAB）。`computeMoments.m`（f′、Σ、去偏）、`empInfscaling.m`（递推加 neuron）、`estIincrMoments.m`（增量的均值和方差）、`scalemodel_limlin.m`（lim 模型，N95 = 19·I∞/c）。我们的 Python 等价于这些，只是 Σ 改成 pooled。
