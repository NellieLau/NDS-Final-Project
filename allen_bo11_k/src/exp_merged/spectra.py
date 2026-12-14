"""Per-mode noise spectra for V1 (figures in the style of Rumyantsev 2020 Fig. 4 and Kafashan 2021 Fig. 8).
Same data selection, gain estimate and pooled Sigma as merged.py. Plug-in (no bias correction).
Usage: python -I src/exp_merged/spectra.py <session_id> out.json
"""
import sys, json, numpy as np

sid, out = sys.argv[1], sys.argv[2]
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X0, AREA, ORI, TF, RUN, VALID = d['X'].astype(float), d['area'], d['ori'], d['tf'], d['run'], d['valid']
oris, tfs = np.unique(ORI), np.unique(TF)
NC = len(oris) * len(tfs)
DTH = np.deg2rad(45.0)
VISUAL = {'LGd', 'VISp', 'VISl', 'VISrl', 'VISal', 'VISpm', 'VISam', 'VISmma', 'LP'}
COND = np.searchsorted(oris, ORI) * len(tfs) + np.searchsorted(tfs, TF)
DI = np.searchsorted(oris, ORI)


def stats(Y, cond):
    M = np.zeros((NC, Y.shape[1])); present = np.zeros(NC, bool)
    for c in range(NC):
        ix = cond == c
        if ix.any():
            M[c] = Y[ix].mean(0); present[c] = True
    R = Y - M[cond]
    S = R.T @ R / (len(Y) - present.sum())
    F = []
    for k in range(len(oris)):
        k2 = (k + 1) % len(oris)
        cs1 = [k * len(tfs) + t for t in range(len(tfs)) if present[k * len(tfs) + t] and present[k2 * len(tfs) + t]]
        cs2 = [k2 * len(tfs) + (c - k * len(tfs)) for c in cs1]
        F.append((M[cs2].mean(0) - M[cs1].mean(0)) / DTH)
    return np.array(F), S, R


def gain_estimate(Xref, labels):
    M = np.empty_like(Xref)
    for c in np.unique(labels):
        i = labels == c; k = i.sum()
        M[i] = (Xref[i].sum(0) - Xref[i]) / (k - 1)
    return Xref.sum(1) / np.maximum(M.sum(1), 1e-9)


cols = AREA == 'VISp'
m = VALID[:, cols].all(1)
ref = None
for cand in [~np.isin(AREA, list(VISUAL)), np.isin(AREA, list(VISUAL)) & (AREA != 'VISp')]:
    c2 = cand & VALID[m].all(0) & (X0[m].std(0) > 0)
    if c2.sum() >= 20:
        ref = c2; break
if cols.sum() < 30 or ref is None:
    json.dump(dict(session=sid, skipped=True), open(out, 'w')); sys.exit()
m &= VALID[:, ref].all(1)
Y = X0[np.ix_(m, cols)]; Y = Y[:, Y.std(0) > 0]
cond = COND[m]
g = gain_estimate(X0[np.ix_(m, ref)], cond)
gk = g >= 0.2
res = dict(session=sid, N=int(Y.shape[1]))
for tag, Z, cc in [('orig', Y, cond), ('norm', Y[gk] / g[gk][:, None], cond[gk])]:
    F, S, R = stats(Z, cc)
    lam, E = np.linalg.eigh(S); lam, E = lam[::-1], E[:, ::-1]
    gg = g if tag == 'orig' else g[gk]
    gc = gg - np.array([gg[cc == c].mean() for c in cc])
    beta = R.T @ gc / (gc @ gc)
    proj = (F @ E) ** 2                                   # (pairs, modes): (f'.e_a)^2
    info = proj / lam
    res[tag] = dict(lam=(lam / lam.sum()).tolist(),
                    cos_beta=np.abs(E.T @ beta / np.linalg.norm(beta)).tolist(),
                    sig=np.mean(proj / proj.sum(1, keepdims=True), 0).tolist(),
                    info=np.mean(info / info.sum(1, keepdims=True), 0).tolist())
json.dump(res, open(out, 'w'))
print(sid, res['N'])
