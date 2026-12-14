# Agent B · K 最初 proposal（plan v1）全程实验计划

状态：**只写了代码，没有提交任何 job**，等你审核。
- 代码：`src/exp_original/run_session.py`（语法已检查）
- 作业脚本：`src/exp_original/run_array.sbatch`

v1 自己的设计选择全部保留，即使和合并版不同（下面用 **[v1]** 标出）。

## 1. 步骤

| # | 步骤 | 产出 |
|---|---|---|
| 0 | 首次检查：在 1 个 session（756029989）上跑一次，作为一个小 job，约 5 分钟。核对：N_max、1/R 曲线形状、shuffle 与解析 I_ind 是否一致、各版本有没有报错 | `logs/` 和一个 json |
| 1 | 32 个 session 的 array job，每个 session 一个 task，算完所有区和所有版本 | `results/exp_original/sessions/orig_<sid>.json` |
| 2 | 汇总：按区做跨鼠统计和层级比较，出 3–4 张图 | `summary.csv`、`fig*.png` |
| 3 | 写 `REPORT.md`：逐 SQ 结果，填好 v1 的 if-then 表，写 caveats | `REPORT.md` |

## 2. 设计

**数据**
- 32 个 BO1.1 session，数据来自 `results/saturation/dg_<sid>.npz`。
- 窗口 0.05–2.0 s，单位 Hz；Allen 默认 QC；按 probe 处理 invalid_times。
- 使用 N ≥ 30 的区（163 个"区 × 鼠"）：LGd 14、VISp 30、VISl 19、VISrl 25、VISal 22、LP 16、VISpm 12、VISam 25。
- N_max = min(N, 100, ν−10)。超过 100 个 unit 的区随机截到 100。

### SQ1 Scaling

| 项 | 设计 |
|---|---|
| 信号 | 8 对相邻 45° 方向；Δμ = 对 5 个 TF 取平均的响应差；TF 当 nuisance（减去每个 方向×TF 的均值） |
| 协方差 | **[v1] 每个方向对单独估计**：只用这两个方向的 trial（约 150 个），ν = 这些 trial 数 − 10 个条件。合并版是 40 个条件合并估计 |
| I_real(N) | 偏差校正的 d′²（Kanitscheider 2015），**单位是 d′²，不除以 δθ²**：Î = d′²·(ν−N−1)/ν − N(1/T₁+1/T₂)。用 50 种随机神经元顺序（prefix Cholesky），对 8 对和 50 种顺序取平均 |
| I_ind(N) | **[v1] 解析值**：每个 neuron 单独的偏差校正 d′² 之和，等于 within-condition shuffle 的期望值。同时额外跑一次真实 shuffle，作为 LDA 的对照 |
| 主读数 | R(N) = I_real/I_ind。在网格 N ∈ {10, 15, 20, 30, 40, 50, 60, 80, 100} ≤ N_max 上，对 1/R 和 N 做 OLS，得到 **slope** 和 **intercept**；N* = (1−intercept)/slope（只在 slope > 0 且 intercept < 1 时报告） |
| 拟合 | curve_fit：I_real = N/(a+εN)，用 n ≥ 5 的所有点，**不加权**。修正了 smoke test 的 bug：不再用 subset 之间的 SD 当权重或 SE |
| 不确定度 | **[v1] 对 15 个重复做 jackknife**：每次去掉一个 repeat（每个条件各去掉一个 trial），重算 slope。SE = √((n−1)/n·Σ(θᵢ−θ̄)²)，用 20 种固定顺序 |
| 跨鼠统计 | 每个区：slope > 0 的单侧 t 检验加 Wilcoxon；报告 slope > 0 的鼠数、intercept 均值、N* 中位数 |

### SQ2 Geometry

| 项 | 设计 |
|---|---|
| 噪声 PCA | 40 个条件合并的 within-condition 残差协方差的特征分解。课上方法：Lab 9 PCA |
| 角度 | ∠(PC1, Δμ)，对 8 对取平均；**[v1] ∠(PC1, gain 轴)**，gain 轴 = 本区的平均响应方向 mean_c μ_c；PC1 占噪声方差的比例 |
| 沿 Δμ 的噪声 vs N | 每对的协方差、50 个子集：real 用 uᵀΣ_SS u，独立用 uᵀdiag(Σ_SS)u，u = Δμ_S/‖Δμ_S‖，N ≤ 60 |
| 每个 PC 的信息 | I = Σ_α (Δμ·e_α)²/λ_α：PC1 和前 5 个 PC 占的信息比例（plug-in，没有偏差校正，只作描述） |

### SQ3 Source = running（4 个版本，每个版本都重算 SQ1 的 slope/intercept 和 SQ2 的角度）

| 版本 | 设计 |
|---|---|
| ① raw | 不做处理 |
| ② 回归掉速度 | 每个 neuron 的条件内残差对（速度 − 均值）做 OLS，然后减去 β·速度 |
| ③ 去掉 multiplicative gain | **[v1] 在同一个区内 leave-one-neuron-out**：g_t^(−i) = Σ_{j≠i} r_tj / Σ_{j≠i} μ_{c(t),j}，然后 r̃_ti = r_ti/g_t^(−i)。合并版用的是非视觉区作参照 |
| ④ stationary vs running | 阈值 1 cm/s。**每个方向的 trial 数配平**，两种状态都取 m = min 个；只在 m ≥ 15 的 session 做，N_max ≤ m−5 |
| 统计 | 每个区：版本 vs raw 的 slope 和 intercept 做配对 Wilcoxon；④ 是 stationary vs running 配对 |

### 横向：层级比较

- 层级排序：LGd(0) → VISp(1) → VISl/VISrl/VISal(2) → VISpm/VISam(3)。LP 单独报告。
- 统计：用 Kruskal–Wallis 比较各区的 slope；用 Spearman 检验 slope 和层级排序的相关。

### E5（选做，已写进脚本）

8 个方向的 CV LDA（lsqr + shrinkage，5-fold）准确率，N ∈ {10, 20, 40, 80}，每个 N 10 个子集，real vs within-condition shuffle，只做 raw。

## 3. 作业和时间估计

| 项 | 设定 |
|---|---|
| array | 32 个 task（每个 session 一个），cpu_short，2 CPU，**4 GB**，时限 2 h |
| 每个 task | 约 5 个区 × [raw + 15 次 jackknife + 3 个版本 + 2 个状态 + geometry + LDA]。估计 **5–15 分钟**，其中 LDA 和沿 Δμ 的循环最慢 |
| 并发 | 账户内存上限：之前 16 GB/task 时能同时跑约 7 个；4 GB/task 应该能同时跑约 28 个 |
| ETA | 首次检查约 10 分钟 → array 约 20–30 分钟（含排队）→ 汇总、作图、写报告约 30–45 分钟。**合计约 1–1.5 小时** |

## 4. 风险和首次检查

| 风险 | 首次检查 / 对策 |
|---|---|
| 每对协方差的 ν ≈ 140，N 接近 100 时 Fisher 估计不稳（v1 原计划用 E1 定 N_max，这一步没做） | N_max ≤ ν−10；报告里看 R(N) 在大 N 是否发散；可以引用 D2 对 pooled 版本的校准，但它**不能直接套用**到 pair-specific 版本 |
| 小 N 时 I_real 可能 ≤ 0，导致 1/R 发散 | 回归只用 N ≥ 10 且 I > 0 的点 |
| 版本 ③ 的 gain 用同一个区估计，与被分析的噪声不独立（这正是 v1 和合并版的差别） | 在报告里明确写出；和版本 ② 对照 |
| 版本 ④ 配平后很多 session 不够（之前统计：V1 的 30 个 session 里，两种状态每条件 ≥ 5 个 trial 的是 0 个） | 改为按方向配平，不按条件配平；报告覆盖了多少 session |
| 1/R 的 slope 和合并版的截距 q 衡量的是同一个 ε，但读法不同 | 报告里对照列出 |
