"""Figure data for the plan page F/I (paper-style panels). Run from repo root after make_results_data.py.
Writes src/nds/site/figs_abc.json"""
import json, glob
import numpy as np

R = 'results/exp_merged/'
pct = lambda a, q: np.nanpercentile(np.array(a, float), q, axis=0)
r3 = lambda a: np.round(np.asarray(a, float), 4).tolist()
out = {}
# ---- SQ1 / SQ3a: spectra
S = [json.load(open(f)) for f in sorted(glob.glob(R + 'spectra/spec_*.json'))]
S = [s for s in S if 'orig' in s]
K = 30
for tag in ['orig', 'norm']:
    lam = [s[tag]['lam'][:K] for s in S]; cos = [s[tag]['cos_beta'][:K] for s in S]
    out['spec_' + tag] = dict(lam=[r3(pct(lam, q)) for q in (25, 50, 75)], cos=[r3(pct(cos, q)) for q in (25, 50, 75)])
# scatter (Rumyantsev 4g): pooled modes, signal share vs variance share
out['scatter'] = [[round(s['orig']['sig'][a], 4), round(s['orig']['lam'][a], 4), int(a == 0)] for s in S for a in range(min(15, s['N']))]
# cumulative variance / information vs fraction of dimensions (Kafashan 8d), norm version
fx = np.linspace(0, 1, 41)
cv, ci = [], []
for s in S:
    N = s['N']; x = np.arange(0, N + 1) / N
    cv.append(np.interp(fx, x, np.r_[0, np.cumsum(s['norm']['lam'])]))
    ci.append(np.interp(fx, x, np.r_[0, np.cumsum(s['norm']['info'])]))
out['cum'] = dict(x=r3(fx), var=[r3(pct(cv, q)) for q in (25, 50, 75)], info=[r3(pct(ci, q)) for q in (25, 50, 75)])
# ---- SQ2: I(N) curves, mice with N >= 50, truncated at 50
P = [json.load(open(f)) for f in sorted(glob.glob(R + 'per_session/merged_*.json'))]
V = [p['areas']['VISp'] for p in P if 'sq2' in p['areas'].get('VISp', {})]
NC = 50
def fitc(I):
    n = np.arange(1, len(I) + 1); s = n >= 10
    b = np.polyfit(1 / n[s], 1 / np.asarray(I)[s], 1)        # slope, intercept
    return float(b[0]), float(b[1])
cur = {}
for key, ver, kind in [('orig', 'orig', 'I_real'), ('norm', 'norm', 'I_real'), ('shuf', 'orig', 'I_shuf'), ('shufn', 'norm', 'I_shuf')]:
    A = [v['sq2'][ver][kind][:NC] for v in V if v['N'] >= NC]
    med = pct(A, 50); sl, ic = fitc(med)
    cur[key] = dict(q=[r3(pct(A, 25)), r3(med), r3(pct(A, 75))], slope=sl, icpt=ic)
cur['k'] = sum(v['N'] >= NC for v in V)
# group model for extrapolation: c = median per-mouse c, n_half = 1 / mean per-mouse q (as in the SQ2 table)
cur['model'] = {ver: dict(c=float(np.median([v['sq2'][ver]['real']['c'] for v in V if v['sq2'][ver]['real']['c']])),
                          nh=float(1 / np.mean([v['sq2'][ver]['real']['q'] for v in V])),
                          cs=float(np.median([v['sq2'][ver]['shuf']['c'] for v in V if v['sq2'][ver]['shuf']['c']])))
                for ver in ['orig', 'norm']}
out['curves'] = cur
# ---- SQ3b: sigma_par(N) normalised to N = 10, per area, gain-normalised version
areas = ['VISp', 'LGd', 'VISl', 'VISrl', 'VISal', 'VISpm', 'VISam', 'LP']
lab = {'LGd': 'LGd', 'VISp': 'V1', 'VISl': 'LM', 'VISrl': 'RL', 'VISal': 'AL', 'VISpm': 'PM', 'VISam': 'AM', 'LP': 'LP'}
grid = [10, 20, 30, 40, 50, 60]
par = []
for a in areas:
    rr, ss = [], []
    for p in P:
        x = p['areas'].get(a, {})
        if 'sigma_par' not in x: continue
        gr = x['sigma_par']['grid']; sp = x['sigma_par']['norm']
        rr.append([sp['real'][gr.index(n)] / sp['real'][0] if n in gr else np.nan for n in grid])
        ss.append([sp['shuf'][gr.index(n)] / sp['shuf'][0] if n in gr else np.nan for n in grid])
    rr, ss = np.array(rr), np.array(ss); cnt = (~np.isnan(rr)).sum(0)
    keep = cnt >= 5
    par.append(dict(a=lab[a], n=[int(c) for c in cnt[keep]], grid=[g for g, k in zip(grid, keep) if k],
                    real=r3(np.nanmedian(rr, 0)[keep]), shuf=r3(np.nanmedian(ss, 0)[keep])))
out['par_curves'] = par
json.dump(out, open('src/nds/site/figs_abc.json', 'w'), allow_nan=False)
print('curves k', cur['k'], cur['model'])
for p_ in par: print(p_['a'], p_['grid'][-1], p_['n'], p_['real'][-1], p_['shuf'][-1])
print('cum at 0.1/0.25', out['cum']['var'][1][4], out['cum']['info'][1][4], out['cum']['var'][1][10], out['cum']['info'][1][10])
