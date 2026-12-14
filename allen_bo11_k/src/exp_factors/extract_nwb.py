"""S1 (agent C): from one BO1.1 NWB, extract V1 early/late window counts, per-trial pupil area and gaze,
and eye-tracking coverage. Unit order and trial order follow results/saturation/dg_<sid>.npz.

Usage: python -I extract_nwb.py <session_id> <nwb path> <out_dir>
Writes <out_dir>/win_<sid>.npz and <out_dir>/cov_<sid>.json
"""
import sys, json
import numpy as np, h5py

sid, nwb, out = sys.argv[1:4]
d = np.load(f'results/saturation/dg_{sid}.npz', allow_pickle=True)
v1 = d['area'] == 'VISp'
uid = d['unit_id'][v1]
f = h5py.File(nwb, 'r')

# drifting-grating trials, same filter as load_allen.py
G = f['intervals']['drifting_gratings_presentations']
ori = np.array([x.decode() if isinstance(x, bytes) else x for x in G['orientation'][:]])
t0 = G['start_time'][:].astype(float)[[str(o) not in ('null', 'nan') for o in ori]]
assert np.allclose(t0, d['t0']), 'trial times differ from dg npz'

U = f['units']; ids = U['id'][:]; st = U['spike_times'][:]; idx = U['spike_times_index'][:]
starts = np.r_[0, idx[:-1]]; pos = {u: k for k, u in enumerate(ids)}
W = {'early': (0.05, 0.25), 'late': (0.25, 2.0), 'full': (0.05, 2.0)}
C = {k: np.zeros((len(t0), len(uid)), np.float32) for k in W}
for j, u in enumerate(uid):
    k = pos[u]; s = st[starts[k]:idx[k]]
    for name, (a, b) in W.items():
        C[name][:, j] = (np.searchsorted(s, t0 + b) - np.searchsorted(s, t0 + a)) / (b - a)
# sanity: full window must equal the dg npz counts
full_ok = bool(np.allclose(C['full'], d['X'][:, v1], atol=1e-3))


def per_trial(path, a=0.05, b=2.0):
    g = f[path]; x = g['data'][:]; ts = g['timestamps'][:]
    if x.ndim == 1:
        x = x[:, None]
    lo = np.searchsorted(ts, t0 + a); hi = np.searchsorted(ts, t0 + b)
    mean = np.full((len(t0), x.shape[1]), np.nan); sd = np.full((len(t0), x.shape[1]), np.nan)
    for i, (p, q) in enumerate(zip(lo, hi)):
        seg = x[p:q]
        seg = seg[np.isfinite(seg).all(1)]
        if len(seg) >= 3:
            mean[i] = seg.mean(0); sd[i] = seg.std(0)
    return mean, sd


proc = f['processing']
cov = dict(session=sid, has_eye_tracking='eye_tracking' in proc, has_gaze='filtered_gaze_mapping' in proc,
           has_pupil='filtered_gaze_mapping' in proc and 'pupil_area' in proc['filtered_gaze_mapping'],
           n_v1=int(v1.sum()), full_window_matches=full_ok)
pupil = np.full(len(t0), np.nan); gaze = np.full((len(t0), 2), np.nan); gaze_sd = np.full((len(t0), 2), np.nan)
if cov['has_pupil']:
    pupil = per_trial('processing/filtered_gaze_mapping/pupil_area')[0][:, 0]
    cov['pupil_nan_frac'] = float(np.mean(~np.isfinite(pupil)))
if cov['has_gaze'] and 'screen_coordinates_spherical' in proc['filtered_gaze_mapping']:
    gaze, gaze_sd = per_trial('processing/filtered_gaze_mapping/screen_coordinates_spherical')
np.savez(f'{out}/win_{sid}.npz', early=C['early'], late=C['late'], t0=t0, unit_id=uid, pupil=pupil,
         has_pupil=cov['has_pupil'], gaze=gaze, gaze_sd=gaze_sd)
json.dump(cov, open(f'{out}/cov_{sid}.json', 'w'))
print(cov)
