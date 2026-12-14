"""Neuron-specific multiplicative gain correction, cross-fitted on Plan C's 2-fold split (the fold cv_ols_remove uses).
For test half h: k_i, gbar from the other half only (condition means of Y and g from training trials; k_i = OLS of
within-condition residuals on mu_i(s) * (g - gbar_s)); D_ti = 1 + k_i (g_t - gbar_train); r_corr = r / D.
Stability rules (fixed from the real-data denominator inspection, before any saturation result was computed):
  floor5  D <- max(D, 0.5)   PRIMARY: caps amplification at 2x, the order of the largest amplification uniform division
                             already applies (1/min g_hat = 1.3-2.3x across mice); D <= 0 means the linear coupling
                             model predicts a non-positive rate, i.e. it is outside its valid range
  floor   D <- max(D, 0.1)   sensitivity: Plan C's nominal g_hat floor (up to 10x amplification)
  skip    neurons with any D < 0.5 in a test half are left uncorrected in that half (sensitivity)"""
import numpy as np

FLOOR = 0.1


def fit_k(Y, cond, g):
    k_all = np.zeros(Y.shape[1]); num = np.zeros(Y.shape[1]); den = np.zeros(Y.shape[1])
    for c in np.unique(cond):
        ix = cond == c
        mu = Y[ix].mean(0); gg = g[ix] - g[ix].mean()
        num += ((Y[ix] - mu) * (mu[None] * gg[:, None])).sum(0)
        den += (mu ** 2) * (gg @ gg)
    return num / np.maximum(den, 1e-12)


def mk_correct(Y, cond, g, fold, rule='floor5', k_oracle=None, gbar_oracle=None):
    """returns corrected Y and diagnostics (raw denominators, k per test half)"""
    out = Y.copy(); Draw = np.zeros_like(Y); ks = []
    for h in (0, 1):
        tr, te = fold != h, fold == h
        if k_oracle is None:
            k = fit_k(Y[tr], cond[tr], g[tr]); gb = g[tr].mean()
        else:
            k, gb = k_oracle, gbar_oracle
        D = 1 + k[None] * (g[te] - gb)[:, None]
        Draw[te] = D; ks.append(k)
        if rule == 'floor':
            Du = np.maximum(D, FLOOR)
        elif rule == 'floor5':
            Du = np.maximum(D, 0.5)
        elif rule == 'skip':
            Du = np.where((D < 0.5).any(0)[None], 1.0, D)
        out[te] = Y[te] / Du
    return out, dict(D=Draw, k=ks)


if __name__ == '__main__':          # denominator inspection on real data (no saturation computed)
    import sys, json
    sys.path.insert(0, 'src/prof'); sys.path.insert(0, 'src/exp_factors')
    from repro_c import plan_c_inputs
    rows = []
    for sid in open('results/exp_factors/v1_sessions.txt').read().split():
        P = plan_c_inputs(sid)
        _, dg = mk_correct(P['Y'], P['cond'], P['g'], P['fold'])
        D = dg['D']; kk = np.where(P['fold'][:, None] == 0, dg['k'][0][None], dg['k'][1][None])
        km = 0.5 * (dg['k'][0] + dg['k'][1])
        neg, strong = km < 0, km > 2
        rows.append(dict(sid=sid, N=D.shape[1], f_lt0=(D < 0).mean(), f_lt01=(D < .1).mean(), f_lt05=(D < .5).mean(),
                         f_gt3=(D > 3).mean(), Dmin=D.min(), Dmax=D.max(), n_neu_lt01=int((D < .1).any(0).sum()),
                         n_neg=int(neg.sum()), n_strong=int(strong.sum()),
                         f_lt01_neg=(D[:, neg] < .1).mean() if neg.any() else 0, f_lt01_strong=(D[:, strong] < .1).mean() if strong.any() else 0,
                         f_lt01_mid=(D[:, ~neg & ~strong] < .1).mean(), share_lt01_from_negstrong=(D[:, neg | strong] < .1).sum() / max((D < .1).sum(), 1),
                         k_halves_r=np.corrcoef(dg['k'][0], dg['k'][1])[0, 1], k_min=km.min(), k_max=km.max(),
                         g_min=P['g'].min(), g_max=P['g'].max(), g_clipped=(P['g'] <= .1).mean()))
    import pandas as pd
    df = pd.DataFrame(rows); df.to_csv('results/prof/mk/denominators.csv', index=False)
    pd.set_option('display.width', 250)
    print(df.describe(percentiles=[.5]).T[['mean', '50%', 'min', 'max']].round(4))
