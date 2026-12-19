"""Geometric view of the saturation strength (SQ3): correlated noise along the signal direction, before vs after
stimulus-dependent subtraction. For a subset of N neurons and an adjacent direction pair, u = f'_N/|f'_N| (unit signal
direction), sigma2_par = u' S_N u (noise along the signal), sigma2_ind = u' diag(S_N) u (what it would be with
independent neurons, i.e. trial shuffle). Under I(N) = I0 N/(1 + eps N) with Sigma = Sigma_0 + eps_I f'f'^T, the
correlated excess along the signal grows with the signal: (sigma2_par - sigma2_ind) / |f'_N|^2 -> eps_I = 1/I_inf.
Inputs and corrections identical to Nellie's sub_real.py (Plan C inputs; sub10eb = correct_v2 'sub', 10-fold, EB).
Usage: python -I src/mech/geom_eps.py <sid> out.json [n_orderings=100]"""
import os, sys, json, numpy as np
sys.path.insert(0, 'src/exp_factors')
P_ = 'src/prof' if os.path.isdir('src/prof') else '/scratch/qt2113/nellie_repo/allen_bo11_k/src/prof'
sys.path.insert(0, P_)
from common import stats
from repro_c import plan_c_inputs
from subcorr import correct_v2, kfolds

sid, out = sys.argv[1], sys.argv[2]
NO = int(sys.argv[3]) if len(sys.argv) > 3 else 100
P = plan_c_inputs(sid)                                             # reads results/saturation/dg_<sid>.npz (run from the project root)
Y, cond, g = P['Y'], P['cond'], P['g']
NC = P['n_ori'] * P['n_tf']
F10 = kfolds(cond, 10, np.random.default_rng([int(sid), 21]))      # same 10-fold partition as sub_real.py
V = dict(orig=Y, sub=correct_v2(Y, cond, g, F10, 'sub', True, NC))
perms = P['perms'][:NO]
N = Y.shape[1]; grid = np.arange(10, N + 1)
res = dict(session=sid, N=int(N), grid=grid.tolist())
for name, Z in V.items():
    F, S, nu, T = stats(Z, P['di'], cond, P['n_ori'], P['n_tf'])
    ex = np.zeros(len(grid)); sp = np.zeros(len(grid)); si = np.zeros(len(grid)); f2 = np.zeros(len(grid))
    for pm in perms:
        for f in F:
            for j, n in enumerate(grid):
                idx = pm[:n]; fn = f[idx]; Sn = S[np.ix_(idx, idx)]
                nf2 = fn @ fn; u = fn / np.sqrt(nf2)
                a = u @ Sn @ u; b = u @ (np.diag(Sn) * u)
                ex[j] += (a - b) / nf2; sp[j] += a; si[j] += b; f2[j] += nf2
    k = len(perms) * len(F)
    res[name] = dict(eps_par=(ex / k).tolist(), sig_par=(sp / k).tolist(), sig_ind=(si / k).tolist(), f2=(f2 / k).tolist())
json.dump(res, open(out, 'w'))
e0, e1 = res['orig']['eps_par'][-1], res['sub']['eps_par'][-1]
print(sid, 'N', N, 'eps_par(full N) orig %.2e sub %.2e ratio %.2f' % (e0, e1, e1 / e0), flush=True)
