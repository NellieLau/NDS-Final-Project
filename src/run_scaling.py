"""Information scaling per area: real vs trial-shuffled vs gain-normalized.

Usage:  python src/run_scaling.py <session.nwb> [--contrast 0.8] [--state all|still|run] [--ref outside|nonvisual|complement]

Reference population for the gain estimate g_hat (always disjoint from the decoded neurons):
  outside    : all units outside the decoded group (for CTX: outside cortex, LGd, LP)
  nonvisual  : only units outside visual cortex, LGd and LP (hippocampus, midbrain, other thalamus, ...)
  complement : the decoded group's own units not in the current subset (same-"field of view" analogue of
               what is possible in single-area calcium data such as Rumyantsev 2020)
For each group, random subsets of n neurons, each direction pair: unbiased d'^2 for real, shuffled, gain-normalized.
Gain variance: split-half (model-free) estimator sigma_g^2 = Cov(g1, g2) and Var(delta) of the full-reference g_hat.
"""
import argparse
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from infolimit import (CORTEX, VISUAL, Session, coupling_cv_split, dprime2, gain_estimate, gain_variance,
                       gain_variance_split, shuffle_within)

ROOT = Path(__file__).resolve().parents[1]
STILL_CMS, RUN_CMS = 0.5, 2.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("nwb")
    ap.add_argument("--block", default="drifting_gratings_75_repeats")
    ap.add_argument("--state", default="all", choices=["all", "still", "run"])
    ap.add_argument("--ref", default="outside", choices=["outside", "nonvisual", "complement"])
    ap.add_argument("--contrast", type=float, default=None)
    ap.add_argument("--t0", type=float, default=0.0)
    ap.add_argument("--t1", type=float, default=2.0)
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--nmax", type=int, default=120)
    ap.add_argument("--min_area", type=int, default=20)
    ap.add_argument("--no_shuf", action="store_true")
    ap.add_argument("--thin", type=float, default=1.0,
                    help="binomial thinning: keep each spike with prob p (lowers SNR, preserves multiplicative gain)")
    args = ap.parse_args()

    S = Session(args.nwb)
    sid = Path(args.nwb).stem.split("_")[-1]
    st = S.stim(args.block).dropna(subset=["orientation"])
    if "contrast" in st and st.contrast.notna().any():
        c = st.contrast.max() if args.contrast is None else args.contrast
        st = st[np.isclose(st.contrast, c)]
    st = st.reset_index(drop=True)
    spd = S.trial_speed(st.start.to_numpy(), st.stop.to_numpy())
    if args.state == "still":
        keep_t = spd < STILL_CMS
    elif args.state == "run":
        keep_t = spd > RUN_CMS
    else:
        keep_t = np.ones(len(st), bool)
    st, spd = st[keep_t].reset_index(drop=True), spd[keep_t]
    lab = st.orientation.to_numpy()
    dirs = np.sort(np.unique(lab))
    counts = [int((lab == d).sum()) for d in dirs]
    print(f"session {sid} c={args.contrast} state={args.state} ref={args.ref}: {len(st)} trials, per dir {counts}")
    if min(counts) < 25:
        print("  too few trials per direction; skipping")
        return

    X = S.counts(S.units.row.to_numpy(), st.start.to_numpy(), args.t0, args.t1)
    keep = X.mean(0) >= 0.5 * (args.t1 - args.t0)
    U, X = S.units[keep].reset_index(drop=True), X[:, keep]
    if args.thin < 1.0:
        X = np.random.default_rng(1).binomial(X.astype(np.int64), args.thin).astype(float)
    U["area"] = U.area.fillna("none")
    vis_all = U.area.isin(VISUAL + CORTEX).to_numpy()
    groups = {a: (U.area == a).to_numpy() for a in VISUAL if (U.area == a).sum() >= args.min_area}
    ctx = U.area.isin(CORTEX).to_numpy()
    if ctx.sum() >= args.min_area:
        groups["CTX"] = ctx

    rng = np.random.default_rng(0)
    ttag = "" if args.thin >= 1.0 else f"_thin{args.thin:g}"
    pairs = list(itertools.combinations(dirs, 2))
    rows, grows = [], []
    for gname, P in groups.items():
        idxP = np.flatnonzero(P)
        Np = len(idxP)
        if args.ref == "outside":
            ref = ~P if gname != "CTX" else ~(P | U.area.isin(["LGd", "LP"]).to_numpy())
        elif args.ref == "nonvisual":
            ref = ~vis_all
        else:
            ref = None
        nmax = min(Np if ref is not None else Np // 2, args.nmax)
        ngrid = [n for n in [5, 10, 15, 20, 30, 40, 50, 60, 80, 100, 120, 140] if n <= nmax]
        if not ngrid:
            continue
        if ref is not None:
            g_fixed = gain_estimate(X[:, ref], lab)
            s2, nz = gain_variance_split(X[:, ref], lab, rng)
            mb, cvb, rb = coupling_cv_split(X[:, P], g_fixed, lab)
            grows.append(dict(session=sid, state=args.state, contrast=args.contrast, ref=args.ref + ttag, group=gname,
                              n_units=Np, n_ref=int(ref.sum()), sigma_g2=s2, var_delta=nz,
                              sigma_g2_poisson=gain_variance(g_fixed, X[:, ref], lab)[0],
                              beta_mean=mb, beta_cv_true=cvb, beta_split_r=rb,
                              r_gain_logspeed=np.corrcoef(g_fixed, np.log1p(np.clip(spd, 0, None)))[0, 1]
                              if np.std(spd) > 0 else np.nan))
        s2_acc, nz_acc = [], []
        for n in ngrid:
            for r in range(args.reps if n < Np else 1):
                sub = rng.choice(idxP, n, replace=False)
                if ref is None:
                    comp = np.setdiff1d(idxP, sub)
                    g = gain_estimate(X[:, comp], lab)
                    if r < 3:
                        a_, b_ = gain_variance_split(X[:, comp], lab, rng, nsplit=4)
                        s2_acc.append(a_); nz_acc.append(b_)
                else:
                    g = g_fixed
                XS, XN = X[:, sub], X[:, sub] / g[:, None]
                for a, b in pairs:
                    iA, iB = lab == a, lab == b
                    if iA.sum() + iB.sum() - 2 <= n + 5:
                        continue
                    sep = abs(b - a) % 360
                    sep = min(sep, 360 - sep)
                    A, B, An, Bn = XS[iA], XS[iB], XN[iA], XN[iB]
                    row = dict(session=sid, state=args.state, contrast=args.contrast, ref=args.ref + ttag, group=gname,
                               n=n, rep=r, A=a, B=b, sep=sep, real=dprime2(A, B), gnorm=dprime2(An, Bn))
                    if not args.no_shuf:
                        row["shuf"] = dprime2(shuffle_within(A, rng), shuffle_within(B, rng))
                    rows.append(row)
        if ref is None:
            g_all = gain_estimate(X[:, P], lab)
            grows.append(dict(session=sid, state=args.state, contrast=args.contrast, ref=args.ref + ttag, group=gname,
                              n_units=Np, n_ref=Np - ngrid[-1], sigma_g2=np.mean(s2_acc), var_delta=np.mean(nz_acc),
                              sigma_g2_poisson=np.nan, beta_mean=np.nan, beta_cv_true=np.nan, beta_split_r=np.nan,
                              r_gain_logspeed=np.corrcoef(g_all, np.log1p(np.clip(spd, 0, None)))[0, 1]
                              if np.std(spd) > 0 else np.nan))
        print(f"  {gname}: N={Np}, n<={ngrid[-1]}, sigma_g2={grows[-1]['sigma_g2']:.4f}, "
              f"var_delta={grows[-1]['var_delta']:.4f}", flush=True)

    out = ROOT / "results" / "scaling"
    out.mkdir(parents=True, exist_ok=True)
    ttag = "" if args.thin >= 1.0 else f"_thin{args.thin:g}"
    tag = f"{sid}_c{args.contrast:g}_{args.state}_{args.ref}{ttag}"
    pd.DataFrame(rows).to_csv(out / f"{tag}_scaling.csv", index=False)
    pd.DataFrame(grows).to_csv(out / f"{tag}_gain.csv", index=False)


if __name__ == "__main__":
    main()
