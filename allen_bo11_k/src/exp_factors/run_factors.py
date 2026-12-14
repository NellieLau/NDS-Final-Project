"""Multi-factor decomposition of V1 saturation for one BO1.1 session (agent C).

Usage: python -I run_factors.py <session_id> <mode> [out_dir]
  mode main : factors gain / speed / drift (all mice) and LGd (mice with >= 30 valid LGd units)
  mode win  : early / late count windows, and the pupil factor if the session has pupil data
              (needs results/exp_factors/win/win_<sid>.npz from extract_nwb.py)
Writes <out_dir>/fac_<sid>_<mode>.json
"""
import sys, json, time
import numpy as np
from scipy import stats as sst
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from common import (conditions, measure, residuals, shuffle_within, halves, cv_ols_remove, cv_rrr_remove,
                    spline_basis, gain_estimate, circ_shift, VISUAL)

sid, mode = sys.argv[1], sys.argv[2]
out_dir = sys.argv[3] if len(sys.argv) > 3 else 'results/exp_factors'
N_ORD, N_NULL, MIN_UNITS = 400, 5, 30
rng = np.random.default_rng(int(sid))
t_start = time.time()

d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
X, AREA, VALID = d['X'].astype(float), d['area'], d['valid']
v1 = AREA == 'VISp'
m = VALID[:, v1].all(1)
Y = X[np.ix_(m, v1)]
keep = Y.std(0) > 0
Y = Y[:, keep]
di, cond, n_ori, n_tf = conditions(d['ori'][m], d['tf'][m])
t0 = d['t0'][m].astype(float)
speed = d['run'][m].astype(float)
speed = np.where(np.isfinite(speed), speed, np.nanmedian(speed))
N = Y.shape[1]
perms = np.array([rng.permutation(N) for _ in range(N_ORD)])
fold = halves(cond, rng)
meas = lambda Z: measure(Z, di, cond, n_ori, n_tf, perms)

# --- gain reference: non-visual units valid on all V1 trials; fallback = other visual areas
ref = (~np.isin(AREA, VISUAL)) & VALID[m].all(0)
ref_kind = 'nonvisual'
if ref.sum() < 20:
    ref = np.isin(AREA, VISUAL) & ~v1 & VALID[m].all(0); ref_kind = 'outside'
Xref = X[np.ix_(m, ref)]
g = np.clip(gain_estimate(Xref, cond), 0.1, None)

# --- LGd input
lg = (AREA == 'LGd') & VALID[m].all(0)
has_lgd = lg.sum() >= MIN_UNITS
Rl = residuals(X[np.ix_(m, lg)], cond)[0] if has_lgd else None


def remove(Yin, factors, shifted=None):
    """remove factors in a fixed order: gain (divide) -> speed -> drift -> pupil -> lgd (2-fold CV regressions).
    shifted: name of one factor to replace by a circularly time-shifted copy (null)."""
    info = {}
    def val(name, v):
        return circ_shift(v, t0, rng) if shifted == name else v
    Z = Yin
    if 'gain' in factors:
        Z = Z / val('gain', g)[:, None]
    if any(f in factors for f in ('gainreg', 'speed', 'drift', 'pupil', 'lgd')):
        R, M = residuals(Z, cond)
        if 'gainreg' in factors:
            R = cv_ols_remove(R, val('gainreg', g), cond, fold)
        if 'speed' in factors:
            s = val('speed', speed); R = cv_ols_remove(R, np.c_[s, s ** 2], cond, fold)
        if 'drift' in factors:
            R = cv_ols_remove(R, val('drift', spline_basis(t0)), cond, fold)
        if 'pupil' in factors:
            p = val('pupil', PUPIL); R = cv_ols_remove(R, np.c_[p, p ** 2], cond, fold)
        if 'lgd' in factors:
            R, info['lgd_rank'] = cv_rrr_remove(R, val('lgd', Rl), cond, fold, rng)
        Z = M + R
    return Z, info


def block(factor_set, extra):
    """total, null and unique effects for every factor in factor_set (+ the 'all' versions)"""
    res = {}
    for f in factor_set:
        Zt, inf = remove(Y, [f])
        res[f'total_{f}'] = {**meas(Zt), **inf}
        res[f'null_{f}'] = [meas(remove(Y, [f], shifted=f)[0]) for _ in range(N_NULL)]
    Za, inf = remove(Y, factor_set)
    res['all'] = {**meas(Za), **inf}
    res['all_shuffle'] = meas(shuffle_within(Za, cond, rng))
    for f in factor_set:
        res[f'allbut_{f}'] = meas(remove(Y, [x for x in factor_set if x != f])[0])
    res['set'] = list(factor_set); res.update(extra)
    return res


out = dict(session=sid, mode=mode, N=int(N), trials=int(len(Y)), ref_kind=ref_kind, n_ref=int(ref.sum()),
           n_lgd=int(lg.sum()), has_lgd=bool(has_lgd), stationary_frac=float(np.mean(speed < 1)))

if mode == 'main':
    out['orig'] = meas(Y)
    out['orig_shuffle'] = meas(shuffle_within(Y, cond, rng))
    out['main'] = block(['gain', 'speed', 'drift'], {})
    # sensitivity: gain removed by CV regression instead of division (its shifted null adds no multiplicative noise)
    out['gainreg'] = {'total': meas(remove(Y, ['gainreg'])[0]),
                      'null': [meas(remove(Y, ['gainreg'], shifted='gainreg')[0]) for _ in range(N_NULL)]}
    if has_lgd:
        out['lgd'] = block(['gain', 'speed', 'drift', 'lgd'], {})
    rk = lambda a: sst.rankdata(a)
    out['corr'] = {'gain_speed': float(sst.spearmanr(g, speed).correlation),
                   'gain_t0': float(sst.spearmanr(g, t0).correlation),
                   'speed_t0': float(sst.spearmanr(speed, t0).correlation)}
elif mode == 'win':
    w = np.load(f'{out_dir}/win/win_{sid}.npz', allow_pickle=True)
    assert np.allclose(w['t0'][m], t0), 'trial order mismatch'
    assert np.array_equal(w['unit_id'], d['unit_id'][v1]), 'unit order mismatch'
    for name in ('early', 'late'):
        Yw = w[name].astype(float)[m][:, keep]
        kk = Yw.std(0) > 0
        pw = np.array([rng.permutation(kk.sum()) for _ in range(N_ORD)])
        out[name] = measure(Yw[:, kk], di, cond, n_ori, n_tf, pw)
        out[name + '_shuffle'] = measure(shuffle_within(Yw[:, kk], cond, rng), di, cond, n_ori, n_tf, pw)
        out[name + '_N'] = int(kk.sum())
    if bool(w['has_pupil']):
        p = w['pupil'][m].astype(float)
        ok = np.isfinite(p)
        out['pupil_nan_frac'] = float(1 - ok.mean())
        if ok.mean() >= 0.8:
            PUPIL = np.where(ok, p, np.nanmedian(p))
            out['orig'] = meas(Y)
            out['pupil'] = block(['gain', 'speed', 'drift', 'pupil'], {})
            out['corr'] = {'gain_pupil': float(sst.spearmanr(g, PUPIL).correlation),
                           'speed_pupil': float(sst.spearmanr(speed, PUPIL).correlation),
                           'pupil_t0': float(sst.spearmanr(PUPIL, t0).correlation)}
out['seconds'] = round(time.time() - t_start, 1)
json.dump(out, open(f'{out_dir}/fac_{sid}_{mode}.json', 'w'))
print(sid, mode, 'N', N, 'done in', out['seconds'], 's')
