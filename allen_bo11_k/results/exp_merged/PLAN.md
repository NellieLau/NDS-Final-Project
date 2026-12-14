# 合并版计划（artifact v8）· 执行方案 · Agent A

状态：**只写了代码，没有提交任何 job。** 等确认后再跑。
代码：`src/exp_merged/merged.py`（已通过 py_compile）、`src/exp_merged/merged_array.sbatch`（未提交）、`summarize_merged.py`（待写，只做汇总和画图）。

## 1. 步骤（按顺序）

| # | 步骤 | 输出 | 关卡 |
|---|---|---|---|
| 1 | **Sanity**：只跑 1 个 session（715093703，单个 job） | `per_session/merged_715093703.json` | V1 `orig_v1mask` 的 q 要和 `results/saturation/sat_715093703.json` 一致（只允许 orderings 带来的差别，\|Δq\| ≲ 0.5e-3）；I_end 差 ≤ 3% |
| 2 | 32 个 session 的 job array（SQ1 + SQ2 + SQ3，V1 和 7 个对照区） | `per_session/merged_<sid>.json` | 32/32 COMPLETED，每个 V1 session 都有 `sq1`、`sq2` |
| 3 | 汇总：跨鼠统计 + 4 张 PNG | `REPORT.md`、`fig_sq1.png`、`fig_sq2.png`、`fig_sq3_par.png`、`fig_sq3_modes.png` | — |

## 2. 每个 SQ 的设计

**数据**：`results/saturation/dg_<sid>.npz`（每个 trial 0.05–2.0 s 的 spike 数换算成 Hz，Allen 默认 QC，非视觉 unit 也在里面）。条件 = 8 方向 × 5 TF = 40；相邻 45° 方向配成 8 对。

**共用的 trial 集合**：某个区**和**它的 gain 参照 unit 都有效的 trial（invalid_times 是按 probe 记录的）。SQ2 的三个版本都用这一个集合，保证是同一只鼠内的配对比较。另外多算一个 `orig_v1mask`（只要求 V1 有效），专门用来和旧结果核对。

**gain 参照**：非视觉区的 unit（不在 {LGd, VISp, VISl, VISrl, VISal, VISpm, VISam, VISmma, LP} 里），并且在共用 trial 上都有效、不全为零。

**gain 估计**：照抄 Nellie 的 `gain_estimate`，用留一法（leave-one-out）的条件均值：
\[ \hat g_t = \frac{\sum_{j\in\mathcal R} r_{t,j}}{\sum_{j\in\mathcal R}\bar\mu^{(-t)}_{c(t),j}} \]

| SQ | 数据 / n | 计算 | 版本 / 对照 / null | 统计 |
|---|---|---|---|---|
| **SQ1 身份** | V1，N ≥ 30 的 session，预计 30 只鼠 | 合并残差协方差 Σ̂ 的最大特征向量 e₁；\(\beta_i = \mathrm{Cov}(r_{t,i}-\mu_{c(t),i},\ \tilde g_t)/\mathrm{Var}(\tilde g_t)\)，其中 \(\tilde g\) 是 ĝ 在每个条件内去均值；\|cos(e₁, β)\|；λ₁/Σλ；corr(ĝ, 跑速)；CV_β | null：在每个条件内打乱 ĝ，200 次 → 每只鼠的 null 均值、95 分位数、置换 p | 跨鼠 Wilcoxon：\|cos\| vs null 均值；报告 p_perm < 0.05 的鼠数；corr(ĝ, 跑速) 的中位数 |
| **SQ2 作用** | 同上 30 只鼠；stationary 版本只用 ≥ 150 个静止 trial 的鼠 | 和 `saturation.py` 完全相同的估计：合并 Σ、前缀 Cholesky 求 I(N)、Kanitscheider 去偏、400 种加入顺序、n ≥ 10 时 1/I 对 1/N 拟合 → q = 截距/斜率、I∞ = 1/截距、c = 1/斜率 | 版本：① orig（共用 trial）② r/ĝ ③ stationary（跑速 < 1 cm/s）；**每个版本都配 shuffle**（每个条件内独立打乱 trial，8 次 × 50 种顺序） | 每个版本：单侧 t 检验 q > 0，并报截距 > 0 的鼠数；版本之间对 q 做配对 Wilcoxon（orig vs norm、orig vs stationary）；I∞、c 报中位数 |
| **SQ3 剩余** | (a) V1 去掉 gain 后，30 只鼠；(b) 对照：其他 7 个区 N ≥ 30 的 session（LGd 14、LM 19、RL 25、AL 22、LP 16、PM 12、AM 25） | (a) 噪声主轴分解：每个主轴携带的信息 \((f'\cdot e_\alpha)^2/\lambda_\alpha\)，以及每个主轴贡献的沿信号噪声 \(\lambda_\alpha (\hat u\cdot e_\alpha)^2\)；分别算 top-1/3/5/10 主轴所占的方差份额、信息份额、沿信号噪声份额（8 对平均，全部 N，plug-in）。(b) \(\sigma^2_\parallel(N)=\hat u^\top\hat\Sigma\hat u\)，\(\hat u = f'/\lVert f'\rVert\)，N = 10, 20, …，每个 N 随机抽 50 个子集，8 对平均 | real vs shuffle；orig 和 norm 两个版本都算（主结果用 norm）；对照区用同样的流程 | 每只鼠：σ²∥ 对 N 的线性斜率，real 减 shuffle → 每个区跨鼠单侧 Wilcoxon（差值 > 0）；比较 V1 和其他区的效应大小（中位数，加区间检验 Mann-Whitney） |

## 3. 脚本与 Slurm

| 项目 | 设置 |
|---|---|
| 单个任务 | `merged.py <sid> out.json`，4 CPU，**4G 内存**（N ≤ 198 时 400×N×N 的数组约 125 MB），time limit 1 h |
| 预计每个任务的运行时间 | 3–8 min：V1 要跑 4 个版本 ×（400 种顺序 + 8×50 shuffle）+ 200 次置换；对照区只算 σ²∥（便宜） |
| Array | `--array=1-32`，cpu_short |
| 排队 | 每个用户有内存上限（之前每个 job 16G 时只能同时跑 7 个，推算上限约 112G）；每个 4G 时约 28 个能同时跑，所以 32 个大约分 1–2 轮 |
| ETA | sanity 一个 job 约 10 min（含排队）→ array 约 20–30 min → 汇总约 5 min，**合计约 45 min** |

## 4. 风险和最先检查的事

| 风险 | 怎么检查 / 处理 |
|---|---|
| 参照 unit 和 V1 不在同一根 probe 上，invalid_times 让共用 trial 变少 | 记录每只鼠的 trial 数；如果共用 trial < 400，就去掉那根坏 probe 上的参照 unit 再试（JSON 里会记下用了哪种参照） |
| 非视觉 unit < 20（有的 session 非视觉 unit 是 0） | 退回用"V1 以外的视觉区"做参照，在报告里把这几只鼠单独列出来 |
| ĝ 接近 0 或有异常值，除法放大噪声 | 检查 ĝ 的分布（min、1% 分位数）；r/ĝ 时下限截到 1e-6，如果有 ĝ < 0.2 的 trial 就单独报告 |
| 留一法均值仍然把刺激标签带进了 ĝ（label leakage） | norm 版本的 shuffle 应该给出 q ≈ 0；Nellie 测过泄漏 ≤ 0.9% |
| stationary 的条件不齐、trial 少 | 门槛 ≥ 150 个 trial；D2 已经确认 trial 减半时估计无偏；报告剩下几只鼠 |
| SQ3 的 σ²∥ 里，f′ 本身的估计噪声会让 û 有偏 | real 和 shuffle 用同一种估计，比较的是两者斜率之差，这个偏差会被抵消；同时报告 orig 版本 |
| **最先检查** | 第 1 步 sanity：q 能复现、shuffle 的 q ≈ 0、ĝ 的均值 ≈ 1、corr(ĝ, 跑速) > 0 |
