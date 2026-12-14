"""Alignment (X) vs change in saturation after gain correction (Y), one point per mouse, cross-partition only.

Pre-specified (before looking at the association):
  primary   Spearman rho(X, Y_div) and rho(X, Y_reg) across mice; each cross-assignment (X_P1, Y_P2) and (X_P2, Y_P1)
            of every partition gives one across-mouse rho; the statistic is their mean (mice are the unit; partitions
            are never treated as independent samples). Two-sided permutation test (Y permuted across mice, the same
            permutation in every cross-assignment), bootstrap CI over mice, Holm over the two methods.
  magnitude rho(X, |Y|);  direction: per-mouse sign of Y (mean over partitions), sign test
  reliability across-mouse Spearman of X_P1 vs X_P2 (and Y), averaged over partitions; Spearman-Brown
  N        partial Spearman given N; X at N0 = 35 neurons; alignment index N*X
Writes results/prof/align_summary.txt, results/prof/align_per_mouse.csv, results/prof/fig_align.png"""
import json, glob
import numpy as np
import pandas as pd
from scipy.stats import rankdata, binomtest
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

K = 1e3
SESS = open('results/exp_factors/v1_sessions.txt').read().split()
A = {s: json.load(open(f'results/prof/align/align_{s}.json')) for s in SESS if glob.glob(f'results/prof/align/align_{s}.json')}
mice = list(A)
NM = len(mice)
Nn = np.array([A[s]['N'] for s in mice], float)
RP = min(A[s]['R_PART'] for s in mice)


def tab(key):
    """array [mouse, partition, half(0=P1,1=P2)]"""
    out = np.full((NM, RP, 2), np.nan)
    for i, s in enumerate(mice):
        for r in A[s]['rows']:
            if r['part'] < RP:
                out[i, r['part'], 0 if r['half'] == 'P1' else 1] = r[key]
    return out


def spear(x, y):
    rx, ry = rankdata(x), rankdata(y)
    rx, ry = rx - rx.mean(), ry - ry.mean()
    return float(rx @ ry / np.sqrt((rx @ rx) * (ry @ ry)))


def pspear(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    Z = np.c_[np.ones(len(rz)), rz]
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return float(ex @ ey / np.sqrt((ex @ ex) * (ey @ ey)))


def cross_stat(Xa, Ya, f=spear, idx=None, perm=None):
    """mean over partitions and both cross directions of f(X_P, Y_P') across mice"""
    idx = np.arange(NM) if idx is None else idx
    py = idx if perm is None else idx[perm]
    v = []
    for r in range(RP):
        for h in (0, 1):
            v.append(f(Xa[idx, r, h], Ya[py, r, 1 - h]))
    return float(np.mean(v))


def cross_pstat(Xa, Ya, idx=None, perm=None):
    idx = np.arange(NM) if idx is None else idx
    py = idx if perm is None else idx[perm]
    return float(np.mean([pspear(Xa[idx, r, h], Ya[py, r, 1 - h], Nn[idx]) for r in range(RP) for h in (0, 1)]))


def within_rel(Za):
    r = float(np.mean([spear(Za[:, k, 0], Za[:, k, 1]) for k in range(RP)]))
    return r, 2 * r / (1 + r) if r > -1 else np.nan


rng = np.random.default_rng(11)
X, XN0 = tab('X'), tab('X_N0')
AX = X * Nn[:, None, None]
Yd, Yr = tab('Y_div') * K, tab('Y_reg') * K
lines = [f'Alignment vs saturation change: {NM} mice, {RP} stimulus-stratified partitions x 2 cross directions per mouse',
         f'N per mouse: median {np.median(Nn):.0f} (range {Nn.min():.0f}-{Nn.max():.0f})']
pm = pd.DataFrame(dict(session=mice, N=Nn, X=np.nanmean(X, (1, 2)), X_N0=np.nanmean(XN0, (1, 2)),
                       NX=np.nanmean(AX, (1, 2)), Y_div=np.nanmean(Yd, (1, 2)), Y_reg=np.nanmean(Yr, (1, 2)),
                       q_orig_half=np.nanmean(tab('q_orig'), (1, 2)) * K))
pm.to_csv('results/prof/align_per_mouse.csv', index=False)
lines.append(f'X = cos^2(e1, signal): median {pm.X.median():.4f} (N*X median {pm.NX.median():.2f}; random = 1/N, N*X = 1); '
             f'X at N0=35: median {pm.X_N0.median():.4f} (35*X {35 * pm.X_N0.median():.2f})')
lines.append(f'Y_div median {pm.Y_div.median():+.2f}e-3 (negative in {(pm.Y_div < 0).sum()}/{NM}, sign test p {binomtest(int((pm.Y_div < 0).sum()), NM).pvalue:.2g}); '
             f'Y_reg median {pm.Y_reg.median():+.2f}e-3 (positive in {(pm.Y_reg > 0).sum()}/{NM}, p {binomtest(int((pm.Y_reg > 0).sum()), NM).pvalue:.2g})  [half-trial partitions]')

lines.append('\nSplit-half reliability across mice (Spearman P1 vs P2, mean over partitions; Spearman-Brown for full):')
for nm, Z in (('X', X), ('X_N0', XN0), ('N*X', AX), ('Y_div', Yd), ('Y_reg', Yr)):
    r, sb = within_rel(Z)
    lines.append(f'  {nm:6s} r_half {r:+.2f}  (Spearman-Brown {sb:+.2f})')

NPERM, NBOOT = 5000, 2000


def report(lbl, Xa, Ya, f=spear, partial=False):
    stat = (lambda idx=None, perm=None: cross_pstat(Xa, Ya, idx, perm)) if partial else \
           (lambda idx=None, perm=None: cross_stat(Xa, Ya, f, idx, perm))
    obs = stat()
    null = np.array([stat(perm=rng.permutation(NM)) for _ in range(NPERM)])
    p = (1 + np.sum(np.abs(null) >= abs(obs))) / (1 + NPERM)
    bt = []
    for _ in range(NBOOT):
        idx = rng.choice(NM, NM)
        if len(np.unique(idx)) > 3:
            bt.append(stat(idx=idx))
    lo, hi = np.nanpercentile(bt, [2.5, 97.5])
    lines.append(f'  {lbl:46s} rho {obs:+.3f}  95% CI [{lo:+.2f}, {hi:+.2f}]  perm p {p:.4f}')
    return obs, p


lines.append('\nPRIMARY: Spearman rho(X, Y) across mice, cross-partition (X from one half, Y from the other)')
o1, p1 = report('X vs Y_div (divide)', X, Yd)
o2, p2 = report('X vs Y_reg (regress)', X, Yr)
ps = sorted([(p1, 'div'), (p2, 'reg')])
holm = {ps[0][1]: min(1, 2 * ps[0][0]), ps[1][1]: min(1, max(2 * ps[0][0], ps[1][0]))}
lines.append(f'  Holm-adjusted: divide {holm["div"]:.4f}, regress {holm["reg"]:.4f}')
lines.append('\nSECONDARY (magnitude): rho(X, |Y|)')
report('X vs |Y_div|', X, np.abs(Yd))
report('X vs |Y_reg|', X, np.abs(Yr))
lines.append('\nNEURON-COUNT ROBUSTNESS')
lines.append(f'  rho(N, X) {spear(Nn, pm.X):+.2f}; rho(N, Y_div) {spear(Nn, pm.Y_div):+.2f}; rho(N, Y_reg) {spear(Nn, pm.Y_reg):+.2f}  (per-mouse means, descriptive)')
report('partial rho(X, Y_div | N)', X, Yd, partial=True)
report('partial rho(X, Y_reg | N)', X, Yr, partial=True)
report('X at N0=35 vs Y_div', XN0, Yd)
report('X at N0=35 vs Y_reg', XN0, Yr)
report('N*X (alignment index) vs Y_div', AX, Yd)
report('N*X (alignment index) vs Y_reg', AX, Yr)
txt = '\n'.join(lines)
open('results/prof/align_summary.txt', 'w').write(txt)
print(txt)

# ---------------------------------------------------------------- figure: one point per mouse, partition 0 only
# (X from P1, Y from P2 of partition 0, so the plotted X and Y never share trials)
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
for a, Ya, nm, c, st in ((ax[0], Yd, 'divide by $\\hat g$', '#1f5fbf', o1), (ax[1], Yr, 'regress out $\\hat g$', '#c2410c', o2)):
    a.scatter(X[:, 0, 0], Ya[:, 0, 1], s=22, color=c, alpha=.85)
    a.axhline(0, color='k', lw=.6)
    a.set(xlabel='X = cos$^2$(e$_1$, Δμ)  [partition P1]', ylabel='Y = q$_{corr}$ − q$_{orig}$ (×10$^{-3}$)  [partition P2]',
          title=f'{nm}: mean cross-partition ρ = {st:+.2f}')
    a.spines[['top', 'right']].set_visible(False)
fig.suptitle(f'{NM} BO1.1 mice, one point per mouse (partition 0 shown; statistics average all {RP} partitions × 2 directions)', fontsize=9)
fig.tight_layout()
fig.savefig('results/prof/fig_align.png', dpi=160)
