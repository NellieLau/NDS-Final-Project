"""Information-limiting noise vs shared gain, for Allen Visual Coding Neuropixels sessions.

Core quantities (pair of stimuli A, B; population of n neurons):
  Delta = mu_A - mu_B,  m = (mu_A + mu_B)/2,  Sigma = (Sigma_A + Sigma_B)/2   (Rumyantsev 2020 definition)
  d'^2  = Delta^T Sigma^{-1} Delta
  Unbiased estimator (Gaussian, pooled dof nu = T_A + T_B - 2; Kanitscheider et al. 2015):
      d'^2_ub = (nu - n - 1)/nu * d'^2_plugin - n (1/T_A + 1/T_B)
  Scaling law (Rumyantsev 2020 / Kafashan 2021):  1/d'^2(n) = a/n + eps,  asymptote 1/eps
  Gain floor (this project): shared gain g with Var(g)=sigma_g^2  =>  eps_gain = sigma_g^2 / 4
"""
from dataclasses import dataclass, field

import h5py
import numpy as np
import pandas as pd

VISUAL = ["LGd", "VISp", "VISl", "VISrl", "VISal", "VISpm", "VISam", "VISmma", "LP"]
CORTEX = ["VISp", "VISl", "VISrl", "VISal", "VISpm", "VISam", "VISmma"]


def _dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a])


# ----------------------------------------------------------------------------- loading
@dataclass
class Session:
    path: str
    units: pd.DataFrame = field(init=False)

    def __post_init__(self):
        with h5py.File(self.path, "r") as f:
            u = f["units"]
            cols = ["id", "peak_channel_id", "firing_rate", "isi_violations",
                    "amplitude_cutoff", "presence_ratio", "snr"]
            df = pd.DataFrame({k: u[k][()] for k in cols})
            e = f["general/extracellular_ephys/electrodes"]
            loc = dict(zip(e["id"][()], _dec(e["location"][()])))
            df["area"] = df["peak_channel_id"].map(loc)
            df["row"] = np.arange(len(df))
            self._idx = u["spike_times_index"][()]
            self.session_id = int(_dec([f["general/session_id"][()]])[0]) if "general/session_id" in f else -1
        qc = (df.isi_violations < 0.5) & (df.amplitude_cutoff < 0.1) & (df.presence_ratio > 0.9)
        self.units = df[qc].reset_index(drop=True)

    def stim_blocks(self):
        with h5py.File(self.path, "r") as f:
            return {k.replace("_presentations", ""): f["intervals"][k]["start_time"].shape[0]
                    for k in f["intervals"] if k.endswith("_presentations")}

    def stim(self, name, cols=("orientation", "temporal_frequency", "contrast", "spatial_frequency", "phase")):
        with h5py.File(self.path, "r") as f:
            g = f[f"intervals/{name}_presentations"]
            df = pd.DataFrame({"start": g["start_time"][()], "stop": g["stop_time"][()]})
            for c in cols:
                if c in g:
                    v = g[c][()]
                    v = _dec(v) if v.dtype == object or v.dtype.kind == "S" else v
                    df[c] = pd.to_numeric(pd.Series(v), errors="coerce").to_numpy()
        return df

    def spikes(self, rows):
        with h5py.File(self.path, "r") as f:
            st = f["units/spike_times"]
            starts = np.r_[0, self._idx[:-1]]
            return [st[starts[r]:self._idx[r]] for r in rows]

    def running(self):
        with h5py.File(self.path, "r") as f:
            g = f["processing/running/running_speed"]
            return g["timestamps"][()], g["data"][()]

    def counts(self, rows, starts, t0, t1):
        sp = self.spikes(rows)
        X = np.empty((len(starts), len(rows)))
        for j, s in enumerate(sp):
            X[:, j] = np.searchsorted(s, starts + t1) - np.searchsorted(s, starts + t0)
        return X

    def trial_speed(self, starts, stops):
        t, v = self.running()
        i0, i1 = np.searchsorted(t, starts), np.searchsorted(t, stops)
        return np.array([v[a:b].mean() if b > a else np.nan for a, b in zip(i0, i1)])


# ----------------------------------------------------------------------------- estimators
def dprime2(XA, XB, unbiased=True):
    """Pair-specific linear discriminability with pooled covariance (Rumyantsev 2020 definition)."""
    RA, RB = XA - XA.mean(0), XB - XB.mean(0)
    live = ((RA ** 2).sum(0) + (RB ** 2).sum(0)) > 0     # silent-in-both neurons carry Delta = 0: drop exactly
    XA, XB, RA, RB = XA[:, live], XB[:, live], RA[:, live], RB[:, live]
    TA, TB, n = len(XA), len(XB), XA.shape[1]
    D = XA.mean(0) - XB.mean(0)
    nu = TA + TB - 2
    S = (RA.T @ RA + RB.T @ RB) / nu
    d2 = float(D @ np.linalg.solve(S, D))
    if unbiased:
        d2 = (nu - n - 1) / nu * d2 - n * (1 / TA + 1 / TB)
    return d2


def shuffle_within(X, rng):
    """Permute trials independently per neuron (destroys noise correlations, keeps marginals)."""
    return np.take_along_axis(X, rng.permuted(np.tile(np.arange(len(X))[:, None], (1, X.shape[1])), axis=0), 0)


def loo_means(X, labels):
    """Leave-one-out condition means (trial t's own response excluded)."""
    M = np.empty_like(X, dtype=float)
    for c in np.unique(labels):
        i = labels == c
        k = i.sum()
        M[i] = (X[i].sum(0) - X[i]) / (k - 1)
    return M


def gain_estimate(Xref, labels):
    """g_t = sum_j x_tj / sum_j mu_{c(t),j} using a reference population disjoint from the decoded one."""
    M = loo_means(Xref, labels)
    return Xref.sum(1) / np.maximum(M.sum(1), 1e-9)


def gain_variance(g, Xref, labels):
    """Var(g) corrected for Poisson estimation noise of the ratio estimator: Var(g_hat) - E[1/sum mu]."""
    M = loo_means(Xref, labels)
    var_hat = np.mean([np.var(g[labels == c], ddof=1) for c in np.unique(labels)])
    noise = np.mean(g / np.maximum(M.sum(1), 1e-9))  # Poisson: Var(sum x)/ (sum mu)^2 = g/sum mu
    return var_hat - noise, var_hat, noise


def gain_variance_split(Xref, labels, rng, nsplit=10):
    """Model-free gain variance (no Poisson assumption; valid for deconvolved calcium too).
    Split the reference population into halves R1, R2:  g_k = g + delta_k  with delta_1, delta_2 independent, so
        sigma_g^2 = Cov(g1, g2 | s)      and   Var(delta_full) = w1^2 Var(delta_1) + w2^2 Var(delta_2),
    where g_full = w1 g1 + w2 g2 (w_k = share of expected spikes). Returns (sigma_g^2, Var(delta_full))."""
    M = loo_means(Xref, labels)
    N = Xref.shape[1]
    s2s, nzs = [], []
    for _ in range(nsplit):
        p = rng.permutation(N)
        h1, h2 = p[: N // 2], p[N // 2:]
        m1, m2 = np.maximum(M[:, h1].sum(1), 1e-9), np.maximum(M[:, h2].sum(1), 1e-9)
        g1, g2 = Xref[:, h1].sum(1) / m1, Xref[:, h2].sum(1) / m2
        w1 = m1 / (m1 + m2)
        cs, ns = [], []
        for c in np.unique(labels):
            i = labels == c
            C = np.cov(g1[i], g2[i])
            s2 = C[0, 1]
            v1, v2 = C[0, 0] - s2, C[1, 1] - s2
            w = w1[i].mean()
            cs.append(s2)
            ns.append(w ** 2 * v1 + (1 - w) ** 2 * v2)
        s2s.append(np.mean(cs))
        nzs.append(np.mean(ns))
    return float(np.mean(s2s)), float(np.mean(nzs))


def coupling_cv_split(X, g, labels):
    """Heterogeneity of gain coupling, corrected for estimation noise with a split-trial covariance:
    Var_true(beta) ~= Cov(beta_odd, beta_even) across neurons. Returns (mean beta, CV_true, split-half r)."""
    idx = np.arange(len(X))
    b = []
    for h in (0, 1):
        i = idx % 2 == h
        b.append(coupling(X[i], g[i], labels[i]))
    cov = np.cov(b[0], b[1])[0, 1]
    mb = 0.5 * (b[0].mean() + b[1].mean())
    return mb, np.sqrt(max(cov, 0)) / abs(mb), np.corrcoef(b[0], b[1])[0, 1]


def coupling(X, g, labels):
    """Per-neuron gain coupling beta_i from x_ti - mu_ci = beta_i (g_t - 1) mu_ci + noise (LS through origin)."""
    M = loo_means(X, labels)
    z = (g - 1)[:, None] * M
    return (z * (X - M)).sum(0) / np.maximum((z * z).sum(0), 1e-12)


def fit_scaling(n, d2, w=None):
    """Fit 1/d'^2 = a/n + eps by weighted least squares in (1/n, 1/d'^2). Returns a, eps."""
    n, d2 = np.asarray(n, float), np.asarray(d2, float)
    ok = d2 > 0
    x, y = 1 / n[ok], 1 / d2[ok]
    W = np.ones_like(x) if w is None else np.asarray(w, float)[ok]
    A = np.c_[x, np.ones_like(x)] * np.sqrt(W)[:, None]
    a, eps = np.linalg.lstsq(A, y * np.sqrt(W), rcond=None)[0]
    return a, eps


def snr_modes(XA, XB):
    """Rumyantsev 2020 eq.: d'^2 = sum_a (Delta . e_a)^2 / lambda_a  (plug-in). Returns lam, signal^2, cos(e_a, m)."""
    D = XA.mean(0) - XB.mean(0)
    m = 0.5 * (XA.mean(0) + XB.mean(0))
    RA, RB = XA - XA.mean(0), XB - XB.mean(0)
    S = (RA.T @ RA + RB.T @ RB) / (len(XA) + len(XB) - 2)
    lam, E = np.linalg.eigh(S)
    lam, E = lam[::-1], E[:, ::-1]
    sig2 = (E.T @ D) ** 2
    cos_m = np.abs(E.T @ m) / np.linalg.norm(m)
    return lam, sig2, cos_m
