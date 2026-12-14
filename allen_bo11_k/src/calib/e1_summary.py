"""Summarise E1 / E1b (results/calib/e1/e1_<sid>.json) -> results/calib/e1_summary.json + fig_e1.png.
Per session, every quantity is the mean over reps; tests are across sessions (Wilcoxon, two-sided).
Real-data reference: agent A merged run (results/exp_merged/sq2.csv)."""
import json, glob, numpy as np, pandas as pd
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

S = [json.load(open(f)) for f in sorted(glob.glob('results/calib/e1/e1_*.json'))]
K = 1e3
def mean_v(s, sc, v): return np.mean([r[v] for r in s['E1'][sc]]) * K

rows = []
for s in S:
    r = dict(session=s['session'], corr_g=s['rel']['corr_g'], N=s['N'])
    for sc in ('s1', 's2', 's3', 's4'):
        for v in ('raw', 'div', 'reg'):
            r[f'{sc}_{v}'] = mean_v(s, sc, v)
    for rho, vals in s['E1']['s5'].items():
        r[f's5_{rho}'] = np.mean(vals) * K
    rows.append(r)
df = pd.DataFrame(rows)
gainpart = df.s3_raw - df.s1_raw                    # saturation added by the gain (truth: s3 raw - s1 raw)
df['recovered_s3'] = (df.s3_raw - df.s3_div) / gainpart

def test(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return dict(median=float(np.median(x)), q25=float(np.percentile(x, 25)), q75=float(np.percentile(x, 75)),
                pos=int((x > 0).sum()), n=len(x), p=float(wilcoxon(x).pvalue) if len(x) > 5 else None)

out = dict(n_sessions=len(df), corr_g=test(df.corr_g))
for sc in ('s1', 's2', 's3', 's4'):
    out[sc] = {v: test(df[f'{sc}_{v}']) for v in ('raw', 'div', 'reg')}
    out[sc]['d_div'] = test(df[f'{sc}_div'] - df[f'{sc}_raw'])
    out[sc]['d_reg'] = test(df[f'{sc}_reg'] - df[f'{sc}_raw'])
out['gain_part'] = test(gainpart)
out['s3_div_minus_truth'] = test(df.s3_div - df.s1_raw)
# pooled fraction (median-based, robust to tiny denominators)
out['recovered_s3_ratio_of_medians'] = float((np.median(df.s3_raw) - np.median(df.s3_div)) / np.median(gainpart))
rhos = sorted(S[0]['E1']['s5'], key=float)
out['s5'] = {r: dict(q=test(df[f's5_{r}']),
                     recovered=float((np.median(df.s3_raw) - np.median(df[f's5_{r}'])) / np.median(gainpart))) for r in rhos}
# real data for comparison
try:
    real = pd.read_csv('results/exp_merged/sq2.csv')
    out['real'] = {c: test(real[c] * K) for c in real.columns if c.endswith('_q')}
except Exception as e:
    out['real'] = str(e)

# E1b
b = {}
for nh in S[0]['E1b']:
    est = np.array([[e[0] if e[0] is not None else np.nan for e in s['E1b'][nh]['est']] for s in S]) * K   # sessions x reps
    tru = np.array([[t[0] for t in s['E1b'][nh]['truth']] for s in S]) * K
    # group test as in agent B: across the 30 sessions, Wilcoxon slope > 0, per rep
    p_rep = [wilcoxon(est[:, j][np.isfinite(est[:, j])], alternative='greater').pvalue for j in range(est.shape[1])]
    b[nh] = dict(est=test(np.nanmean(est, 1)), truth=test(tru.mean(1)),
                 bias_rel=float(np.nanmedian((np.nanmean(est, 1) - tru.mean(1)) / np.where(tru.mean(1) != 0, tru.mean(1), np.nan))) if nh != 'None' else None,
                 group_detect_rate=float(np.mean(np.array(p_rep) < 0.05)))
out['E1b'] = b
json.dump(out, open('results/calib/e1_summary.json', 'w'), indent=1)
df.to_csv('results/calib/e1_per_session.csv', index=False)

# ---- figure
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))
names = {'s1': '① no gain', 's2': '② gain only', 's3': '③ gain + rest', 's4': '④ additive'}
for i, sc in enumerate(names):
    for j, (v, col) in enumerate([('div', 'C0'), ('reg', 'C1')]):
        y = df[f'{sc}_{v}'] - df[f'{sc}_raw']
        ax[0].scatter(np.full(len(y), i + (j - .5) * .3) + np.random.uniform(-.06, .06, len(y)), y, s=10, c=col, alpha=.6,
                      label=('÷ ĝ' if v == 'div' else 'regress ĝ') if i == 0 else None)
        ax[0].hlines(np.median(y), i + (j - .5) * .3 - .12, i + (j - .5) * .3 + .12, color='k', lw=2.5)
    truth = {'s1': 0, 's2': -np.median(df.s2_raw), 's3': -np.median(gainpart), 's4': 0}[sc]
    ax[0].hlines(truth, i - .4, i + .4, color='C3', ls='--', lw=1.5, label='ideal ÷ ĝ' if i == 0 else None)
ax[0].axhline(0, color='grey', lw=.8); ax[0].set_xticks(range(4)); ax[0].set_xticklabels(names.values())
ax[0].set_ylabel('Δq = q(removed) − q(raw)  (×10⁻³)'); ax[0].legend(fontsize=8); ax[0].set_title('a  removal methods on known data')
rr = [float(r) for r in rhos]
ax[1].plot(rr, [out['s5'][r]['recovered'] * 100 for r in rhos], 'o-')
ax[1].axvline(out['corr_g']['median'], color='C3', ls='--'); ax[1].axhline(100, color='grey', lw=.8)
ax[1].set_xlabel('corr(ĝ, true gain)'); ax[1].set_ylabel('gain-caused saturation removed (%)'); ax[1].set_title('b  ÷ ĝ vs ĝ reliability (scenario ⑤)')
for nh in b:
    if nh == 'None':
        continue
    e = [np.nanmean(np.array([x[0] if x[0] is not None else np.nan for x in s['E1b'][nh]['est']])) * K for s in S]
    t = [np.mean([x[0] for x in s['E1b'][nh]['truth']]) * K for s in S]
    ax[2].scatter(t, e, s=12, label=f'n½ target {nh}')
lim = ax[2].get_xlim(); ax[2].plot(lim, lim, 'k', lw=.8)
ax[2].set_xlabel('true slope of 1/R vs N (×10⁻³)'); ax[2].set_ylabel('estimated slope (×10⁻³)'); ax[2].legend(fontsize=8)
ax[2].set_title('c  agent B estimator (E1b)')
plt.tight_layout(); plt.savefig('results/calib/fig_e1.png', dpi=130)
print(json.dumps({k: out[k] for k in ('s1', 's3', 'recovered_s3_ratio_of_medians', 'gain_part')}, indent=0)[:3000])
