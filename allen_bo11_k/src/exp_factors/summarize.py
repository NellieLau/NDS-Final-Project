"""S4 (agent C): pool fac_<sid>_{main,win}.json + cov_<sid>.json into tables, 3 figures and REPORT.md.
Usage (repo root): python -I src/exp_factors/summarize.py
"""
import json, glob, numpy as np, pandas as pd
from scipy import stats
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

OUT = 'results/exp_factors'
LAB = {'gain': 'gain ÷ ĝ', 'gainreg': 'gain (regress)', 'speed': 'speed', 'drift': 'slow drift', 'pupil': 'pupil', 'lgd': 'LGd input'}


def wil(x):
    x = np.asarray([v for v in x if np.isfinite(v)])
    if len(x) < 5 or np.allclose(x, 0):
        return np.nan
    return float(stats.wilcoxon(x).pvalue)


def holm(ps):
    ps = np.asarray(ps, float); o = np.argsort(np.where(np.isfinite(ps), ps, 9)); m = np.isfinite(ps).sum()
    adj = np.full_like(ps, np.nan); run = 0.0
    for r, i in enumerate(o):
        if not np.isfinite(ps[i]):
            continue
        run = max(run, min(1.0, (m - r) * ps[i])); adj[i] = run
    return adj


def effects(blocks, factors):
    """per mouse: total, null, total-null, unique for q and relative sigma_par"""
    rows = []
    for sid, orig, b in blocks:
        for f in factors:
            if f'total_{f}' not in b:
                continue
            tq = b[f'total_{f}']['q'] - orig['q']
            nq = np.mean([x['q'] for x in b[f'null_{f}']]) - orig['q']
            ts = b[f'total_{f}']['sigpar'] / orig['sigpar'] - 1
            ns = np.mean([x['sigpar'] for x in b[f'null_{f}']]) / orig['sigpar'] - 1
            uq = b['all']['q'] - b[f'allbut_{f}']['q']
            us = b['all']['sigpar'] / b[f'allbut_{f}']['sigpar'] - 1
            rows.append(dict(session=sid, factor=f, total=tq, null=nq, diff=tq - nq, unique=uq,
                             sig_total=ts, sig_null=ns, sig_diff=ts - ns, sig_unique=us))
    return pd.DataFrame(rows)


def table(E, label):
    out = []
    for f, g in E.groupby('factor', sort=False):
        out.append(dict(set=label, factor=f, n=len(g), total=g.total.median(), null=g.null.median(),
                        p_vs_null=wil(g['diff']), p_total0=wil(g.total), unique=g.unique.median(), p_unique=wil(g.unique),
                        sig_total=g.sig_total.median(), sig_null=g.sig_null.median(), p_sig=wil(g.sig_diff),
                        total_iqr=(g.total.quantile(.25), g.total.quantile(.75)),
                        null_iqr=(g.null.quantile(.25), g.null.quantile(.75)),
                        unique_iqr=(g.unique.quantile(.25), g.unique.quantile(.75))))
    T = pd.DataFrame(out)
    T['p_vs_null_holm'] = holm(T.p_vs_null); T['p_total0_holm'] = holm(T.p_total0); T['p_unique_holm'] = holm(T.p_unique)
    return T


main = {f.split('_')[-2]: json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/fac_*_main.json'))}
win = {f.split('_')[-2]: json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/fac_*_win.json'))}
cov = pd.DataFrame([json.load(open(f)) for f in sorted(glob.glob(f'{OUT}/win/cov_*.json'))])

# --- main set (all V1 mice): gain, speed, drift + gain-by-regression sensitivity
Em = effects([(s, r['orig'], r['main']) for s, r in main.items()], ['gain', 'speed', 'drift'])
gr = []
for s, r in main.items():
    if 'gainreg' in r:
        t = r['gainreg']['total']['q'] - r['orig']['q']; n = np.mean([x['q'] for x in r['gainreg']['null']]) - r['orig']['q']
        ts = r['gainreg']['total']['sigpar'] / r['orig']['sigpar'] - 1; ns = np.mean([x['sigpar'] for x in r['gainreg']['null']]) / r['orig']['sigpar'] - 1
        gr.append(dict(session=s, factor='gainreg', total=t, null=n, diff=t - n, unique=np.nan, sig_total=ts, sig_null=ns, sig_diff=ts - ns, sig_unique=np.nan))
Egr = pd.DataFrame(gr)
El = effects([(s, r['orig'], r['lgd']) for s, r in main.items() if 'lgd' in r], ['gain', 'speed', 'drift', 'lgd'])
Ep = effects([(s, r['orig'], r['pupil']) for s, r in win.items() if 'pupil' in r], ['gain', 'speed', 'drift', 'pupil'])
Tm = table(pd.concat([Em, Egr]), 'main')
Tl = table(El, 'LGd subset') if len(El) else pd.DataFrame()
Tp = table(Ep, 'pupil subset') if len(Ep) else pd.DataFrame()
pd.concat([Em, Egr, El.assign(set='lgd'), Ep.assign(set='pupil')]).to_csv(f'{OUT}/per_mouse_effects.csv', index=False)

# --- absolute q levels
lev = pd.DataFrame([dict(session=s, orig=r['orig']['q'], shuffle=r['orig_shuffle']['q'], all_removed=r['main']['all']['q'],
                         all_removed_shuffle=r['main']['all_shuffle']['q'], N=r['N'], ref=r['ref_kind']) for s, r in main.items()])

# --- windows
W = pd.DataFrame([dict(session=s, early=r['early']['q'], late=r['late']['q'], early_sh=r['early_shuffle']['q'],
                       late_sh=r['late_shuffle']['q'], early_I=r['early']['I_end'], late_I=r['late']['I_end'],
                       N=r.get('late_N')) for s, r in win.items() if 'early' in r])

# --- factor correlations (median Spearman across mice)
keys = ['gain', 'speed', 't0', 'pupil']
C = np.full((4, 4), np.nan); np.fill_diagonal(C, 1.0); Cq = {}
pairs = {('gain', 'speed'): [r['corr']['gain_speed'] for r in main.values()],
         ('gain', 't0'): [r['corr']['gain_t0'] for r in main.values()],
         ('speed', 't0'): [r['corr']['speed_t0'] for r in main.values()],
         ('gain', 'pupil'): [r['corr']['gain_pupil'] for r in win.values() if 'corr' in r],
         ('speed', 'pupil'): [r['corr']['speed_pupil'] for r in win.values() if 'corr' in r],
         ('pupil', 't0'): [r['corr']['pupil_t0'] for r in win.values() if 'corr' in r]}
for (a, b), v in pairs.items():
    if v:
        i, j = keys.index(a), keys.index(b); C[i, j] = C[j, i] = np.median(v)
        Cq[f'{a}–{b}'] = (np.median(v), np.percentile(v, 25), np.percentile(v, 75), len(v))

# ================= figures
plt.rcParams.update({'font.size': 11})
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), gridspec_kw=dict(width_ratios=[4, 4]))
def bars(ax, T, title):
    x = np.arange(len(T))
    for i, r in enumerate(T.itertuples()):
        ax.add_patch(plt.Rectangle((i - .42, r.null_iqr[0] * 1e3), .84, (r.null_iqr[1] - r.null_iqr[0]) * 1e3, color='0.85', zorder=0))
        ax.plot([i - .42, i + .42], [r.null * 1e3] * 2, color='0.55', lw=1.5, zorder=1)
        ax.bar(i - .17, r.total * 1e3, .32, color='#0d6b66', label='total' if i == 0 else None)
        ax.errorbar(i - .17, r.total * 1e3, yerr=[[r.total * 1e3 - r.total_iqr[0] * 1e3], [r.total_iqr[1] * 1e3 - r.total * 1e3]], color='k', lw=1, capsize=3)
        if np.isfinite(r.unique):
            ax.bar(i + .17, r.unique * 1e3, .32, color='#bf6410', label='unique' if i == 0 else None)
            ax.errorbar(i + .17, r.unique * 1e3, yerr=[[r.unique * 1e3 - r.unique_iqr[0] * 1e3], [r.unique_iqr[1] * 1e3 - r.unique * 1e3]], color='k', lw=1, capsize=3)
    ax.axhline(0, color='k', lw=.8)
    ax.set_xticks(x); ax.set_xticklabels([f"{LAB[f]}\n(n={n})" for f, n in zip(T.factor, T.n)])
    ax.set_ylabel('Δq = q(removed) − q(original)  [×1e-3]'); ax.set_title(title)
bars(axs[0], Tm, 'All V1 mice: total vs unique Δq (grey = null median, band = null IQR)')
axs[0].legend(loc='best')
sub = pd.concat([Tl.assign(lbl='LGd subset'), Tp.assign(lbl='pupil subset')]) if len(Tp) else Tl.assign(lbl='LGd subset')
sub = sub[sub.factor.isin(['lgd', 'pupil'])].reset_index(drop=True)
if len(sub):
    bars(axs[1], sub, 'Subsets (separate from main ranking)')
fig.tight_layout(); fig.savefig(f'{OUT}/fig_factor_dq.png', dpi=140); plt.close(fig)

if len(W):
    fig, ax = plt.subplots(figsize=(6.2, 4.8))
    for r in W.itertuples():
        ax.plot([0, 1], [r.early * 1e3, r.late * 1e3], color='#0d6b66', alpha=.35)
    ax.plot([0, 1], [W.early.median() * 1e3, W.late.median() * 1e3], color='#0d6b66', lw=3, marker='o', label='real (median)')
    ax.plot([0, 1], [W.early_sh.median() * 1e3, W.late_sh.median() * 1e3], color='0.5', lw=2.5, ls='--', marker='o', label='shuffle (median)')
    ax.axhline(0, color='k', lw=.8); ax.set_xticks([0, 1]); ax.set_xticklabels(['early 0.05–0.25 s\n(exploratory)', 'late 0.25–2.0 s'])
    ax.set_ylabel('q = 1/n½  [×1e-3]'); ax.set_title(f'V1 saturation by count window (n={len(W)} mice)'); ax.legend()
    fig.tight_layout(); fig.savefig(f'{OUT}/fig_window_q.png', dpi=140); plt.close(fig)

fig, ax = plt.subplots(figsize=(5.4, 4.6))
im = ax.imshow(C, vmin=-1, vmax=1, cmap='RdBu_r')
ax.set_xticks(range(4)); ax.set_yticks(range(4)); ax.set_xticklabels(['ĝ', 'speed', 'trial time', 'pupil']); ax.set_yticklabels(['ĝ', 'speed', 'trial time', 'pupil'])
for i in range(4):
    for j in range(4):
        if np.isfinite(C[i, j]):
            ax.text(j, i, f'{C[i, j]:+.2f}', ha='center', va='center', color='w' if abs(C[i, j]) > .6 else 'k')
ax.set_title('Factor correlations (median Spearman ρ across mice)'); fig.colorbar(im, ax=ax, shrink=.8)
fig.tight_layout(); fig.savefig(f'{OUT}/fig_factor_corr.png', dpi=140); plt.close(fig)

# ================= REPORT.md
e3 = lambda v: '—' if not np.isfinite(v) else f'{v * 1e3:+.2f}'
pv = lambda v: '—' if not np.isfinite(v) else (f'{v:.3f}' if v >= .001 else '<0.001')
pc = lambda v: '—' if not np.isfinite(v) else f'{v * 100:+.0f}%'
def md_table(T):
    L = ['| 因素 | n 鼠 | total Δq | p (total ≠ 0, Holm) | null Δq | p (total vs null, Holm) | unique Δq | p (unique ≠ 0, Holm) | Δσ²∥ total | Δσ²∥ null | p (σ²∥ vs null) |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in T.itertuples():
        L.append(f'| {LAB[r.factor]} | {r.n} | {e3(r.total)} | {pv(r.p_total0_holm)} | {e3(r.null)} | {pv(r.p_vs_null_holm)} | {e3(r.unique)} | {pv(r.p_unique_holm)} | {pc(r.sig_total)} | {pc(r.sig_null)} | {pv(r.p_sig)} |')
    return '\n'.join(L)

T_rank = Tm[Tm.factor != 'gainreg'].sort_values('unique')
ncov = len(cov)
v1s = set(main)
cov['V1'] = cov.session.astype(str).isin(v1s)
L = ['# Agent C · 多因素拆解：哪个因素解释了 V1 的信息饱和', '',
     '饱和指标和 `src/saturation/saturation.py` 相同：40 个条件合并估 Σ、Kanitscheider 去偏、400 种神经元加入顺序，q = 截距/斜率（1/I 对 1/N，n ≥ 10）。同一只鼠的所有版本共用同一组加入顺序，所以 Δq 是配对比较。Δq < 0 表示去掉该因素后饱和变弱。', '',
     '数值单位：Δq 为 ×1e-3；表中给的是跨鼠中位数；p 值来自跨鼠 Wilcoxon 符号秩检验（双侧），并对同一表内的因素做 Holm 校正。', '',
     '## 1. 瞳孔和眼动覆盖', '',
     f'BO1.1 共 {ncov} 个 session：有 eye tracking 的 {int(cov.has_eye_tracking.sum())} 个，有瞳孔的 {int(cov.has_pupil.sum())} 个，有 gaze 的 {int(cov.has_gaze.sum())} 个。V1 ≥ 30 的 {int(cov.V1.sum())} 个 session 中，有瞳孔的 {int((cov.V1 & cov.has_pupil).sum())} 个。全窗口重算的计数和 dg npz 一致：{int(cov.full_window_matches.sum())}/{ncov}。', '',
     '| session | V1 | eye tracking | 瞳孔 | gaze | 瞳孔缺失比例 |', '|---|---|---|---|---|---|']
for r in cov.sort_values('session').itertuples():
    L.append(f"| {r.session} | {'✓' if r.V1 else ''} | {'✓' if r.has_eye_tracking else '—'} | {'✓' if r.has_pupil else '—'} | {'✓' if r.has_gaze else '—'} | {'' if not r.has_pupil or not np.isfinite(getattr(r, 'pupil_nan_frac', np.nan)) else f'{r.pupil_nan_frac:.0%}'} |")
L += ['', '## 2. 饱和指标本身的水平', '',
      f'V1 {len(lev)} 只鼠（中位数，×1e-3）：原始 q {e3(lev.orig.median())}；去掉 gain、跑速、漂移三者后 q {e3(lev.all_removed.median())}；原始数据 shuffle 后 q {e3(lev.shuffle.median())}；三者都去掉后再 shuffle 的 q {e3(lev.all_removed_shuffle.median())}。gain 参照：非视觉区 {int((lev.ref == "nonvisual").sum())} 只，退回 V1 以外视觉区的 {int((lev.ref == "outside").sum())} 只。', '',
      '注意：只改变加入顺序的随机种子，同一份数据的 q 就会在约 ±1e-3 内变动（试跑中 715093703 的 q 在 0.0018–0.0039 之间）。所以这里只解读配对的 Δq，不解读绝对的 q。', '',
      '## 3. 主排名：全部 V1 鼠（gain、跑速、漂移）', '',
      md_table(Tm), '',
      '- **total**：只去掉该因素。**unique**：先去掉其他因素，再去掉它带来的额外变化。**null**：把该因素在 trial 时间轴上循环平移 5 次的平均。',
      '- **slow drift 的 null 也偏保守**：t0 循环平移后，样条仍然是时间的平滑函数，仍能去掉一部分真实的漂移，所以漂移的 null 接近它的 total。漂移的效应以 "total − null" 为准，量很小。',
      '- **gain ÷ ĝ 的 null 有偏**：除以一个错位的 ĝ 会注入乘性噪声，本身就会让 q 升高。所以 gain 的检验以 "Δq vs 0" 和回归版 **gain (regress)** 作为对照（回归版的 null 不注入噪声）。', '',
      '![Δq](fig_factor_dq.png)', '',
      '## 4. 子集（不进主排名）', '',
      f'### LGd 输入（{int(Tl.n.max()) if len(Tl) else 0} 只鼠，V1 和 LGd 都 ≥ 30 个有效 unit）', '', md_table(Tl) if len(Tl) else '无', '']
if len(Tp):
    L += [f'### 瞳孔（{int(Tp.n.max())} 只鼠）', '', md_table(Tp), '']
else:
    L += ['### 瞳孔', '', '有瞳孔数据、且缺失 < 20% 的 V1 鼠不足以分析，或少于 10 只，所以没有做瞳孔因素。', '']
L += ['## 5. 时间窗口（早期窗口为 exploratory）', '']
if len(W):
    L += [f'{len(W)} 只鼠。q 的中位数（×1e-3）：早期 0.05–0.25 s 为 {e3(W.early.median())}（shuffle {e3(W.early_sh.median())}）；晚期 0.25–2.0 s 为 {e3(W.late.median())}（shuffle {e3(W.late_sh.median())}）。早期 vs 晚期配对 Wilcoxon p = {pv(wil(W.early - W.late))}；早期 q > 0 的鼠 {int((W.early > 0).sum())}/{len(W)}，晚期 {int((W.late > 0).sum())}/{len(W)}。',
          '早期窗口只有 200 ms，计数少；D2 校准的是 2 s 窗口、15 次重复的情况，没有校准这么少的计数，所以早期窗口的结果只作探索性参考。', '', '![windows](fig_window_q.png)', '']
else:
    L += ['窗口数据未完成。', '']
L += ['## 6. 因素之间的相关（共线性）', '', '| 因素对 | 中位数 ρ | IQR | n 鼠 |', '|---|---|---|---|']
for k, (med, a, b, n) in Cq.items():
    L.append(f'| {k} | {med:+.2f} | [{a:+.2f}, {b:+.2f}] | {n} |')
L += ['', '![corr](fig_factor_corr.png)', '',
      '## 7. 排名和结论', '', '按 unique Δq 排序（主集合，越负说明独有贡献越大）：', '']
for i, r in enumerate(T_rank.itertuples(), 1):
    L.append(f'{i}. {LAB[r.factor]}：unique {e3(r.unique)}（Holm p {pv(r.p_unique_holm)}），total {e3(r.total)}，null {e3(r.null)}')
g_ = Tm.set_index('factor')
L += ['', '### 解读（推测，需要讨论）', '',
      f"- **只有“除以 ĝ”会让饱和变弱**（total {e3(g_.loc['gain','total'])}，unique {e3(g_.loc['gain','unique'])}）。其他去除方式（跑速、漂移、瞳孔、LGd，以及用回归去掉 ĝ）都让 q **升高**。",
      f"- 同一个 ĝ，两种去法方向相反：除法 {e3(g_.loc['gain','total'])}，回归 {e3(g_.loc['gainreg','total'])}。一种解释是：乘性 gain 产生的噪声在条件 c 下是 (g−1)μ_c，其中沿信号方向的一项 ¼ΔΔᵀ 随条件变化。系数固定的回归只能去掉沿平均响应方向的那部分（这部分和信号垂直，原本是“帮忙”的），却留下了沿 Δ 的那部分，所以 q 反而上升；除法把两部分一起去掉，所以 q 下降。这和 Nellie H2 的恒等式 ½(μ_Aμ_Aᵀ+μ_Bμ_Bᵀ) = mmᵀ + ¼ΔΔᵀ 一致。",
      '- 跑速、瞳孔、LGd 这些“加性”共享波动被去掉后 q 升高，说明它们在 V1 里主要沿与信号垂直的方向、起“帮忙”作用，并不是饱和的来源。',
      '- 去掉三个主因素后 V1 仍有饱和（第 2 节），说明还有其他来源，这留给 SQ3（沿信号方向的噪声）。']
L += ['', '## 8. 局限', '',
      '- ĝ 和跑速高度相关（见第 6 节），两者的 total 效应有大量重叠，主要应看 unique。',
      '- gain 的除法版本改变了信号尺度；q 与尺度无关，但 σ²∥ 不是，所以 gain 的 Δσ²∥ 要谨慎解读。',
      '- 回归去除只去掉线性（以及平方项）关系；交叉验证防止过拟合，但也让去除得不完全，结果偏保守。',
      '- q 的绝对值受加入顺序影响较大（约 ±1e-3），所以只解读配对的 Δq。',
      '- LGd 只有 13 只鼠；早期窗口没有经过校准。']
open(f'{OUT}/REPORT.md', 'w').write('\n'.join(L) + '\n')
print(Tm[['factor', 'n', 'total', 'p_total0_holm', 'null', 'p_vs_null_holm', 'unique', 'p_unique_holm', 'sig_total']].to_string())
if len(Tl): print(Tl[['factor', 'n', 'total', 'null', 'p_vs_null_holm', 'unique', 'p_unique_holm']].to_string())
if len(Tp): print(Tp[['factor', 'n', 'total', 'null', 'p_vs_null_holm', 'unique', 'p_unique_holm']].to_string())
print(W.median(numeric_only=True).to_string() if len(W) else 'no windows'); print(Cq)
