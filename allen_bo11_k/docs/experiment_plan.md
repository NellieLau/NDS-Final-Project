# 实验设计 v1（2026-12-13，主实验开跑前定下来）

> 顺序：**实验 → 10 min talk → ≤5 页 QDAFI paper**。
> 本文件定义 Q、假设、判定标准、实验列表、figure 计划。主实验（E2 起）开跑后，判定标准不再改；要改就记一行到 `notes/decisions.md`，写清楚原因。

## 0. 一句话问题（Q）

**神经元越多，信息就越多吗？**
在小鼠视觉通路的各个脑区里，population 能携带的 grating direction 信息，会不会因为 *shared noise*（神经元一起涨落）
而越来越难涨？跑步（running）带来的 shared noise 是不是罪魁祸首？

- 课程方法对应：decoding（LDA / linear d′²）、regression（去掉 running；拟合 `1/I = a·(1/N) + ε`）、
  curve fitting（Lab 3）、PCA（noise geometry，Lab 9）、shuffle control。
- 数据：课上 Lab 9 用的就是 session 715093703（`sessions.index[0]`）。

## 1. 假设与判定（registered）

| 编号 | 假设（简单说） | 如果对，应该看到 | 判定（每个 area） |
|---|---|---|---|
| H1 | shared noise 会"封顶"信息 | real 曲线随 N 弯下来，shuffle 几乎是直线；real/shuffle 比值 R(N) 随 N 下降 | Δε = ε_real − ε_shuf > 0（95% CI 不含 0）**且** R(N_max) < R(10)（CI） |
| H2 | running 是"无害"的 shared noise，封顶的是别的 noise | 去掉 running 后，小 N 时 real 的优势消失（R(30)→1），但 Δε 仍 > 0 | 去 running 后 R(30) 的 CI 含 1（或 R−1 减半），且 Δε 的 CI 仍 > 0 |
| H3 | 不同脑区不一样（探索性，不预设方向） | ε、R(30) 沿 hierarchy 有趋势 | 报告 Spearman ρ（area hierarchy rank vs Δε）+ area 两两差值的 CI；单 session 只当描述 |

- H2 的另一种结果也有意义：如果去掉 running 后 Δε 也消失 → "running 就是封顶的那种 noise"。两种结果都写进 paper。
- I∞ = 1/ε 只当 extrapolation，**不当结论**（只有 34–146 个 neurons）。

## 2. 固定设置（所有实验共用，除非实验本身就是改这个）

| 项目 | 设定 |
|---|---|
| Session | 715093703（brain_observatory_1.1） |
| Stimulus | drifting gratings，8 directions × 5 TF，每个 condition 15 trials |
| Window | 0.05–2.0 s，spike count → Hz |
| Units | Allen default QC（isi < 0.5, amp_cutoff < 0.1, presence > 0.9）→ 970 units |
| Areas | LGd, VISp, VISl, VISrl, VISpm, VISam, LP（≥ 30 units；本 session 没有 VISal） |
| Trials | per-probe `invalid_times` 去掉 → 每个 area 513–598 trials |
| 信息指标 | bias-corrected linear Fisher（Kanitscheider 2015）= 最优 linear decoder 的 d′²，相邻 direction（45°）pair，TF 当 nuisance，8 个 pair 平均 |
| Shuffle | 每个 condition（direction × TF）内部，每个 neuron 独立打乱 trial 顺序 |
| Random seed | 0（每个实验固定） |

## 3. 实验列表

| ID | 问什么 | 做什么 | 判定 / 产出 | 优先级 | 依赖 |
|---|---|---|---|---|---|
| **E0** | 数据和代码对不对？ | NWB → npz；跑 smoke-test 代码 | 970 units + per-area 表格一致；复现 `res_allen.json` | Must | — |
| **E1** | 估计方法在我们的 N/T 下可靠吗？ | 用"已知答案"的模拟数据测 estimator、拟合、CI | 定出 N_max；ε 的 false-positive rate 和 power | Must（gate） | E0 |
| **E2** | H1：信息会被封顶吗？ | 每个 area 画 I(N)：real vs shuffle | ε_real、ε_shuf、Δε、R(N) + CI | Must | E1 |
| **E3** | H2：running 是哪种 noise？ | 3 种方法去掉 running，重做 E2 | R(30)、Δε 前后对比 | Must | E2 |
| **E4** | 为什么 real 有时比 shuffle 好？ | noise covariance 的 PCA：noise 在 signal 方向上有多少 | 角度、variance ratio（前/后去 running） | Should | E2 |
| **E5** | 换成真正的 decoder 结论一样吗？ | CV LDA（8-way + 相邻 pair），real / shuffle / 去 running | 方向（real − shuffle 的正负）和 E2 一致 | Should | E2 |
| **E6** | H3：沿 hierarchy 有变化吗？ | 汇总 E2/E3 per area | Spearman ρ + 差值 CI | Should | E3 |
| **E7** | 结论对设置敏感吗？ | 改一个设置重跑 E2 | 结论是否不变 | Could | E2 |
| **E8** | 为什么 Xinyu 的 V1 是 1.67，我们是 1.24？ | 一次只改一个设置 | 哪个设置影响最大 | Could | E0 |
| **E9** | 换别的小鼠还成立吗？ | 同一 pipeline 跑 32 个 BO1.1 sessions | across-session 统计（n = 小鼠） | Gated：等老师同意 | E2–E3 |

### E0 — 数据 + 复现（gate）
- `load_allen.py` 应输出 970 good units，per-area units / valid trials 和 CLAUDE.md 的表一致。
- `analysis_allen.py`（seed 0）的数字和 `results/smoke_test/res_allen.json` 对比：Fisher 部分相对误差 < 1e-6；decoding 允许 sklearn 版本差异（< 0.01）。
- 对不上 → 先停，查原因再往下。

### E1 — 模拟检查 estimator（gate）
- **模拟数据**（以 VISp 和 LP 为模板，最少和最多 units 的两个代表）：
  - 每个 condition 的平均反应 = 真实 condition means；noise = 真实 residual covariance（shrinkage 保证可逆）；
  - 每个相邻 direction pair 加一个 information-limiting 成分 `ε·Δμ Δμᵀ` → 真值 `1/d′²(N) = 1/d′²₀(N) + ε`，每个 subset 都能精确算出来；
  - trial 数和真实一样（每个 condition ~15，扣掉 invalid）。
  - ε 取 {0, 0.002, 0.005, 0.01}（覆盖 smoke-test 的范围）。
- **测什么**：
  1. bias-corrected vs naive vs CV-LDA d′² 的相对 bias，随 N 变化；
  2. 拟合 ε 的两种方法：`1/I = a/N + ε` 的 linear regression vs `I = N/(a+εN)` 的 nonlinear fit（N ≥ 10）；
  3. CI 方法的 coverage：stratified grouped jackknife over trials（20 folds）vs trial bootstrap
     （bootstrap 会产生重复 trials，可能破坏 bias correction——要验证）；
  4. ε = 0 时说"ε > 0"的 false-positive rate；各个 ε 下的 power。
- **决定**：N_max = |relative bias| < 10% 的最大 N；选 coverage 最接近 95% 的 CI 方法和 bias 最小的拟合方法。
  如果 power 太低（smoke-test 大小的 ε 检出率 < 50%），主指标改为 R(N) 的下降，不以 ε 做结论。

### E2 — 主实验：I(N) 曲线（H1）
- N grid：5, 10, 15, 20, 30, 40, 50, 60, 80, 100（≤ min(units, N_max)）；每个 N 抽 50 个 random subsets。
- 修掉 smoke test 的问题：
  1. N = 全部 units 时，所有 "random subset" 都是同一组 neurons → SD = 0 → 拟合权重 1/1e-3，最后一个点主导了 ε。
  2. 不同 subsets 共用 neurons，SD 不是 SE → CI 改用 E1 选出的 trial 重采样方法。
- 产出：每个 area 的 ε_real、ε_shuf、Δε、a、R(10)、R(30)、R(N_max)、crossing point N*（R = 1 的地方，如果有），都带 95% CI。

### E3 — running（H2）
| 方法 | 做法 | 去掉的是什么 |
|---|---|---|
| R1 additive regression（现在的） | residual 对 speed 做 linear regression，减掉 | 跟 speed 线性相关的部分 |
| R2 shared gain model（Goris 2014 / Lin 2015 affine） | 每个 trial 估一个共享 gain + offset（用**其他** neurons 估，leave-one-out），减掉 | 所有 shared gain（不管是不是 running 引起的） |
| R3 stationary-only（Rumyantsev 2020 做法） | 只用 speed < 1 cm/s 的 trials | 直接不要 running trials（trials 会变少） |
- 每种方法重做 E2 的 R(30) 和 Δε；另外报告 speed 能解释多少 shared variance。
- R3 能不能做取决于 stationary trials 够不够（E0 会给出比例）；不够就只做 R1、R2。

### E4 — noise geometry（PCA）
- 对 noise covariance 做 PCA：PC1 和 signal 方向（Δμ）的夹角；PC1 和 gain 方向（μ）的夹角；
  signal 方向上的 noise variance：real vs 只保留对角（= shuffle）。
- 去 running 前后各算一次 → 解释"running gain 不在 signal 方向上，所以不伤信息"。

### E5 — decoder 一致性检查
- 5-fold CV LDA（shrinkage），8-way direction 和相邻 pair，N = 10, 30, N_max；real / shuffle / 去 running。
- 只要求 real − shuffle 的正负和 E2 一致；数值不必一样（CV decoder 在 N 大时有 overfitting，会自己"饱和"，所以不用它拟合 ε）。

### E6 — hierarchy
- Hierarchy 顺序用 Siegle et al. 2021 的 hierarchy score（数值写 paper 前要核对原文）。
- 单 session 只有 7 个 area → 只做描述 + 差值 CI；E9 获批才做统计检验。

### E7 — 敏感性（一次改一个）
| 改什么 | 为什么 |
|---|---|
| 只用一个 TF（2 Hz） | TF 当 nuisance 会不会让 noise 变"脏" |
| window 0.05–0.5 s | onset response vs 整个 2 s |
| 90° pair（而不是 45°） | Lin 2015：shared noise 在某些角度更有害 |
| QC 关掉（Lab 9 默认，2073 units） | 和课上设置一致 |
| 去掉 slow drift（trial index regression） | 慢漂移也会造成 correlation |

### E8 — 对齐 Xinyu 的 1.67
- 只看 VISp，N = 30，一次改一个：naive vs bias-corrected、只要 responsive units、window、分不分 TF、pair 定义、QC、固定 subset。
- 最好先拿到她的代码/设置；拿不到就扫这几个因素，报告哪个能把 1.24 推到 1.67。

### E9 — 多 session（等老师同意）
- 32 个 brain_observatory_1.1 sessions 都有同样的 drifting gratings。default QC 下 ≥ 30 units 的 session 数：

| LGd | VISp | VISl | VISrl | VISal | VISpm | VISam | LP |
|---|---|---|---|---|---|---|---|
| 14 | 30 | 19 | 25 | 22 | 12 | 25 | 16 |

- 下载 ≈ 32 × 2.5 GB ≈ 80 GB。每个 session 跑 E2 + E3（R1），across-session 用 Wilcoxon signed-rank（Δε、R(30) − 1），hierarchy 用 mixed model 或 Spearman。

## 4. Figure 计划（paper ≤ 5 页，talk 同一套图）

| Fig | 内容 | 来自 |
|---|---|---|
| 1 | 问题 + 方法：areas、gratings、"noise 沿 signal 方向 vs 不沿"示意、real vs shuffle 示意 | 示意 + E0 |
| 2 | I(N) 曲线 real / shuffle（每 area 一个小 panel）+ R(N) | E2 |
| 3 | running：R(30) 和 Δε 在 R1/R2/R3 前后对比 + signal 方向上的 noise variance | E3, E4 |
| 4 | 沿 hierarchy 的 Δε、R(30)（± CI） | E6（E9 若获批） |
| Methods 小图/表 | E1 的 estimator bias vs N、ε recovery | E1 |

## 5. Talk 大纲（10 min，QDAFI）

| 段 | 时间 | 内容 |
|---|---|---|
| Q | 1 min | 神经元越多，信息就越多吗？ |
| 背景 | 1.5 min | noise 的方向为什么重要（一张示意图） |
| D | 1.5 min | 数据、real vs shuffle、d′² |
| A | 1 min | "如果 noise 会封顶，那么 real 曲线弯、shuffle 直" |
| F | 4 min | Fig 2、3、4 |
| I | 1 min | 结论 + 局限（N 小、单 session、I∞ 只是外推） |

## 6. 自动化
- 每个实验一个脚本（`src/nds/eX_*.py`）+ 一个 sbatch；结果写 `results/eX_*/` 的 JSON；figure 脚本单独。
- 进度和结果表写在 `STATUS.md`（每个实验跑完自动追加）。
