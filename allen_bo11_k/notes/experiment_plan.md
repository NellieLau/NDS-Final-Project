# 实验设计 v1（2026-12-13，等 K / Nellie 确认）

交付顺序：**实验 → 10 min talk（QDAFI）→ ≤5 页 paper（QDAFI）**。Rumyantsev paper talk 已结束。
评分标准（老师原话）：question 清楚、做了什么清楚、答案清楚。→ 少而清楚的实验，每个实验对应一张图。

## 1. Question（Q）

- **中文**：小鼠视觉系统里，神经元之间"一起涨落"的 noise，会不会让"神经元越多、信息越多"这件事越来越慢？这部分有害的 noise 是不是跑步（running）造成的？
- **English**: Do shared trial-to-trial fluctuations slow down how direction information grows with the number of neurons in mouse visual areas, and is the harmful part caused by running?

| 子问题 | 对应图 |
|---|---|
| Q1 真实数据的信息，是否随 N 越来越落后于"神经元互相独立"时的信息？ | Fig 2 |
| Q2 running 带来的共享 noise，是有害还是无害？去掉它以后 Q1 还成立吗？ | Fig 3 |
| Q3 这个效应在 visual hierarchy 各区（LGd → VISp → higher areas, LP）是否不同？ | Fig 4 |

## 2. 核心指标（用简单的话）

| 名称 | 是什么 | 怎么算 |
|---|---|---|
| I_real(N) | N 个神经元区分两个相邻方向（45°）的能力 | 最优 linear decoder 的 d′²，bias-corrected（Kanitscheider 2015） |
| I_ind(N) | 同样 N 个神经元，假设彼此独立时的能力 | 单个神经元 d′² 之和（= within-condition shuffle 的期望）；trial shuffle 作对照 |
| R(N) | I_real / I_ind | R > 1：相关性帮忙；R < 1：相关性有害 |
| **slope** | 1/R 对 N 的直线斜率 | 普通 linear regression |

- 为什么看 1/R：若 1/I = a/N + ε，且 I_ind 随 N 线性增长，则 **1/R(N) = a_real/a_ind + (ε/a_ind)·N**，是一条直线。
  - **slope > 0 ⇔ information-limiting noise 存在（ε > 0）**。
  - intercept < 1 ⇔ N 小的时候相关性帮忙。
  - 不需要把 I∞ = 1/ε 外推到几千个神经元。I∞ 只放 supplement。
- 同时报告 crossing point N*（R = 1 的地方）：real 曲线在多少个神经元以后开始落后。

## 3. Hypotheses（先写下来，再看结果）

| | 预测 | 什么结果算否定 |
|---|---|---|
| H1 information-limiting | 去掉 running 后，slope > 0 | slope 的 CI 包含 0（单 session）；或跨 session 没有显著 > 0 |
| H2 running = 无害的 gain | running 引起的 noise 主要在 gain 轴（平均响应方向）上，和 signal 方向 Δμ 接近垂直；去掉它以后 intercept 从 ~0.8 升到 ~1，slope 不变 | 去掉 running 后 slope 也变成 0（说明有害的部分就是 running） |
| H3 hierarchy（exploratory） | slope 各区不同（不预设方向） | — |

## 4. 实验列表

| 编号 | 目的 | 内容 | 输出 | Gate / 判断标准 | 优先级 |
|---|---|---|---|---|---|
| **E0** | 数据 + 复现 | 下载 → npz → 重跑 smoke test | unit 表、复现对比 | ✅ 970 units，表格全对；✅ 471 个数字和 smoke JSON 一致 | 已完成 |
| **E1** | estimator 可信吗 | Gaussian surrogate：用本 session 的 condition means 和 noise covariance 造假数据，**真值已知**；trial 数和真实一样（每 condition 15 trials） | 各 N 下 I 的 bias %、slope 的 bias、ε=0 时的 false positive rate、ε>0 时的 power | bias < 10% 的最大 N 定为 N_max；FPR ≤ 5% | Must |
| **E2** | Q1 主结果（单 session） | 每个 area：I_real(N)、I_ind(N)、R(N)、1/R slope、ε | 曲线 + slope ± CI | slope CI 用 jackknife（每次去掉一个 repeat，15 个） | Must |
| **E3** | Q2 running | 4 个版本比较：① 原始 ② linear regression 去 speed ③ multiplicative gain model 去 gain（leave-one-neuron-out，Goris 2014 / Lin 2015）④ stationary vs running trials 分开算（trial 数配平） | 每版本的 intercept、slope；noise geometry：noise PC1 和 gain 轴、signal 轴的夹角；signal 方向上的 noise variance（real vs 独立） | H2 的预测是否成立 | Must |
| **E4** | 跨 session 复制（Q3 的统计基础） | 32 个 brain_observatory_1.1 session，同样的 drifting gratings；每个 area 只用 ≥30 units 的 session | 每 session 一个 slope → 跨 session 检验（Wilcoxon，n = mouse）；各 area 比较 | 需确认老师允许多 session | Should |
| **E5** | 换 decoder 检查 | 8-way CV LDA accuracy vs N：real / shuffle / running-removed；Lab 5 的 population vector decoder 作为"看不见相关性"的 decoder | accuracy 曲线 | 方向和 E2 一致 | Should |
| **E6** | Lin 2015 角度预测 | 45° vs 90° vs 180° 方向差 | R(N) 随角度的变化 | — | Could |
| **E7** | 对齐 Xinyu 的 1.67 | 每次只改一个设定（naive/bias-corrected、只用 responsive units、window、按 TF 分开、QC 开关、固定 subset） | 哪个设定让 V1 ratio 变化最大 | 需要她的代码 / 设定 | Could |

E4 的样本量（default QC，≥30 units 的 session 数）：

| area | LGd | VISp | VISl | VISrl | VISal | VISpm | VISam | LP |
|---|---|---|---|---|---|---|---|---|
| sessions ≥30 units | 14 | 30 | 19 | 25 | 22 | 12 | 25 | 16 |
| sessions ≥50 units | 8 | 23 | 8 | 16 | 14 | 9 | 19 | 12 |

## 5. 固定设定（Settings）

| 项目 | 设定 |
|---|---|
| 数据 | Allen Visual Coding Neuropixels，session 715093703（E4 加其他 BO1.1 session） |
| stimulus | drifting gratings，8 directions × 5 TFs × 15 repeats |
| window | 0.05–2.0 s spike count → Hz |
| QC | isi_violations < 0.5，amplitude_cutoff < 0.1，presence_ratio > 0.9（Lab 9 notebook 默认关闭，论文写清楚） |
| invalid_times | per-probe，每个 area 只用对所有 unit 都有效的 trials |
| signal | 相邻方向对（8 对），Δμ 对 5 个 TF 取平均；TF 是 nuisance（noise = 去掉每个 direction×TF 的均值后的 residual） |
| N grid | 5, 10, 15, 20, 30, 40, 50, 60, 80, 100（≤ N_max，由 E1 决定） |
| 每个 N 的 subset 数 | 50（subset 之间的 SD 不是 SE） |
| CI | jackknife over repeats（单 session）；跨 session 统计（E4） |
| seed | 0 |
| running 阈值 | stationary = 平均 speed < 1 cm/s（本 session 47% trials） |

## 6. 和课上方法的对应（rubric 要求）

| 课上方法 | 我们怎么用 |
|---|---|
| Curve fitting（Lab 3，`curve_fit`） | 拟合 I(N) = N/(a+εN)；tuning curve（von Mises） |
| Population decoding（Lab 5） | linear decoder d′²、CV LDA、population vector decoder |
| PCA（Lab 9） | noise PCA：共享 noise 的主轴是不是 gain 轴 |
| Regression | 去掉 running；1/R 对 N 的直线 |
| Shuffle control | within-condition shuffle（独立神经元的 baseline） |

## 7. 图（talk 和 paper 共用）

| 图 | 内容 |
|---|---|
| Fig 1 | 设定：area 位置、gratings、"real vs shuffle" 示意图、一个例子 tuning curve |
| Fig 2 | Q1：VISp 的 I_real(N)、I_ind(N)；所有 area 的 1/R(N) 直线 |
| Fig 3 | Q2：running 去除前后 intercept / slope；noise 几何（gain 轴 vs signal 轴） |
| Fig 4 | Q3：各 area 的 slope ± CI（E4 有的话用跨 session） |

## 8. 已知风险

- N 和 trial 数接近时 Fisher 估计不稳：每个方向对只有约 150 trials，N = 100 时 ν − N − 1 ≈ 40。E1 决定 N_max。
- 单 session 只有 34–146 个 units：ε 的 CI 会很宽。所以主指标用 slope，不用 I∞。
- stationary-only 每个 condition 约 7 trials，只够 N ≲ 30。所以 E3 主要用 regression / gain model，④ 只作补充。

## 9. 需要 K / Nellie 决定

1. E4 用不用 32 个 session（老师还没回邮件）？
2. 截止日期：talk 哪天？paper 哪天交？
3. 和 Nellie 怎么分工？
