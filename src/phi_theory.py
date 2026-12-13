"""Theory curve: realized fraction of the uniform-gain ceiling, phi, vs coupling heterogeneity CV(beta).

Analytic covariances (no sampling noise), two stimuli separated by dtheta, von Mises tuning:
  real   : Sigma = D + sigma^2 * 1/2 sum_s (beta o mu_s)(beta o mu_s)^T
  normed : Sigma = D + sigma^2 * 1/2 sum_s ((beta - 1) o mu_s)((beta - 1) o mu_s)^T     (divide by common g, 1st order)
  D = k * diag(mean mu)   (k > 1 adds private measurement noise, e.g. calcium)
Then fit Delta_g(n) = 1/d'^2_real - 1/d'^2_norm = eps0 + c/n over the dataset's n range, phi = eps0 / (sigma^2/4).
Regimes are matched to each dataset by its gain variance, n range and gain-normalized information at n_max.
"""
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def phi_curve(sg2, ns, dtheta_deg, target_d2_norm, kappas, n_pool=4000, seeds=5):
    out = []
    for seed in range(seeds):
        r = np.random.default_rng(seed)
        pref = r.uniform(0, 2 * np.pi, n_pool)            # direction tuning (drifting gratings)
        amp = r.gamma(2.0, 2.0, n_pool)
        kap = r.uniform(0.5, 3, n_pool)
        base = r.gamma(2.0, 1.0, n_pool)
        mu = lambda th: base + amp * np.exp(kap * (np.cos(th - pref) - 1))
        dth = np.deg2rad(dtheta_deg)
        muA, muB = mu(np.pi - dth / 2), mu(np.pi + dth / 2)
        z = r.normal(size=n_pool)

        def d2(n, beta, k, normed):
            a, b = muA[:n], muB[:n]
            bb = (beta[:n] - 1) if normed else beta[:n]
            S = k * np.diag(0.5 * (a + b)) + sg2 * 0.5 * (np.outer(bb * a, bb * a) + np.outer(bb * b, bb * b))
            D = a - b
            return D @ np.linalg.solve(S, D)

        # choose private-noise factor k so that the no-gain information at n_max matches the dataset
        nm = ns[-1]
        I0 = (muA[:nm] - muB[:nm]) @ ((muA[:nm] - muB[:nm]) / (0.5 * (muA[:nm] + muB[:nm])))
        k = I0 / target_d2_norm
        for kp in kappas:
            beta = np.clip(1 + kp * z, 0, None)
            beta = beta / beta.mean()
            dg = np.array([1 / d2(n, beta, k, False) - 1 / d2(n, beta, k, True) for n in ns])
            e0 = np.linalg.lstsq(np.c_[np.ones(len(ns)), 1 / np.array(ns, float)], dg, rcond=None)[0][0]
            cv = beta.std() / beta.mean()
            out.append(dict(seed=seed, kappa=kp, cv_beta=cv, phi=e0 / (sg2 / 4)))
    return pd.DataFrame(out).groupby("kappa")[["cv_beta", "phi"]].agg(["mean", "std"])


if __name__ == "__main__":
    kappas = [0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.3, 1.7, 2.2]
    regimes = {
        # Allen Neuropixels: 0-2 s spike counts, 45 deg pairs, n 20..120, gain-normalized d'^2 ~ 240 at n=120
        "neuropixels": dict(sg2=0.036, ns=[20, 30, 40, 50, 60, 80, 100, 120], dtheta_deg=45, target_d2_norm=240),
        # Rumyantsev calcium: 0-1.11 s, +-30 deg (60 deg apart), n 25..500, gain-normalized d'^2 ~ 35 at n=400-500
        "calcium": dict(sg2=0.032, ns=[25, 50, 100, 200, 300, 400, 500], dtheta_deg=60, target_d2_norm=35),
    }
    res = []
    for name, kw in regimes.items():
        c = phi_curve(kappas=kappas, **kw)
        c.columns = ["cv_beta", "cv_sd", "phi", "phi_sd"]
        c = c.reset_index().assign(regime=name)
        res.append(c)
        print(name); print(c.round(3).to_string(index=False))
    pd.concat(res).to_csv(ROOT / "results/phi_theory.csv", index=False)


def phi_vs_snr(cv_kappa=0.8, sg2=0.035, ns=(20, 30, 40, 50, 60, 80, 100, 120), dtheta_deg=45,
               info_per_neuron=(0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2), seeds=8):
    """phi as a function of gain-normalized information per neuron (d'^2_norm / n at n_max)."""
    rows = []
    for ipn in info_per_neuron:
        c = phi_curve(sg2=sg2, ns=list(ns), dtheta_deg=dtheta_deg, target_d2_norm=ipn * ns[-1],
                      kappas=[cv_kappa], seeds=seeds)
        c.columns = ["cv_beta", "cv_sd", "phi", "phi_sd"]
        rows.append(dict(info_per_neuron=ipn, cv_beta=c.cv_beta.iloc[0], phi=c.phi.iloc[0], phi_sd=c.phi_sd.iloc[0]))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    out = []
    for kp in [0.0, 0.5, 1.0]:
        for name, ns in [("n20-120", (20, 30, 40, 50, 60, 80, 100, 120)), ("n25-500", (25, 50, 100, 200, 300, 400, 500))]:
            c = phi_vs_snr(cv_kappa=kp, ns=ns).assign(kappa=kp, nrange=name)
            out.append(c)
            print(f"kappa={kp} {name}:", c[["info_per_neuron", "cv_beta", "phi", "phi_sd"]].round(3).to_dict("list"))
    pd.concat(out).to_csv(ROOT / "results/phi_theory_snr.csv", index=False)
