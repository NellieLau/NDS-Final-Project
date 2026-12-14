"""Allen session -> per-area drifting-grating count matrices (npz).
Usage: python -I load_allen.py session.nwb units.csv channels.csv out.npz
"""
import sys, numpy as np, pandas as pd, h5py

nwb, ucsv, ccsv, out = sys.argv[1:5]
f = h5py.File(nwb, 'r')

# ---- units: ids + spike times
U = f['units']
uid = U['id'][:]
st = U['spike_times'][:]
idx = U['spike_times_index'][:]
starts = np.r_[0, idx[:-1]]

# ---- quality + area from the cache tables (same values AllenSDK uses)
u = pd.read_csv(ucsv).set_index('id')
c = pd.read_csv(ccsv).set_index('id')
u = u.loc[[i for i in uid if i in u.index]]
u['area'] = c.loc[u['ecephys_channel_id'], 'ecephys_structure_acronym'].values
good = (u.isi_violations < 0.5) & (u.amplitude_cutoff < 0.1) & (u.presence_ratio > 0.9)
print('units in nwb', len(uid), '| matched', len(u), '| pass default QC', int(good.sum()))
print(u.loc[good, 'area'].value_counts().to_string())

# ---- drifting gratings
G = f['intervals']['drifting_gratings_presentations']
def col(name):
    v = G[name][:]
    if v.dtype.kind in 'SO':
        v = np.array([x.decode() if isinstance(x, bytes) else x for x in v])
    return v
t0 = col('start_time').astype(float); t1 = col('stop_time').astype(float)
ori = col('orientation'); tf = col('temporal_frequency')
keep = np.array([str(o) not in ('null', 'nan') for o in ori])
ori = ori[keep].astype(float); tf = tf[keep].astype(float); t0 = t0[keep]; t1 = t1[keep]
if 'invalid_times' in f['intervals']:
    inv = f['intervals']['invalid_times']; i0 = inv['start_time'][:]; i1 = inv['stop_time'][:]
    tags = [t.decode() for t in inv['tags'][:]]; tix = inv['tags_index'][:]; tst = np.r_[0, tix[:-1]]
    inv_probe = [int(tags[a:b][1]) for a, b in zip(tst, tix)]   # probe id per invalid interval
else:                                                          # some sessions have no invalid intervals
    i0, i1, inv_probe = [], [], []
u['probe'] = c.loc[u['ecephys_channel_id'], 'ecephys_probe_id'].values
print('DG trials', len(t0), '| orientations', np.unique(ori), '| TFs', np.unique(tf))
print('duration median', np.median(t1 - t0))

W0, W1 = 0.05, 2.0
order = {i: k for k, i in enumerate(uid)}
units = [i for i in u.index[good] if u.loc[i, 'area'] not in ('grey', 'root')]
X = np.zeros((len(t0), len(units)), np.float32)
for j, i in enumerate(units):
    k = order[i]
    s = st[starts[k]:idx[k]]
    a = np.searchsorted(s, t0 + W0); b = np.searchsorted(s, t0 + W1)
    X[:, j] = (b - a) / (W1 - W0)   # Hz

# ---- running speed per trial
run = None
for path in ['processing/running/running_speed', 'processing/running/running_speed/']:
    if path.rstrip('/') in f:
        g = f[path.rstrip('/')]
        rs = g['data'][:]; ts = g['timestamps'][:]
        if ts.ndim == 2: ts = ts.mean(1)
        run = np.array([rs[(ts >= a + W0) & (ts < a + W1)].mean() for a in t0])
        break
print('running speed found:', run is not None)
if run is not None:
    print('mean speed', np.nanmean(run), '| frac trials < 1 cm/s', np.mean(run < 1))

# per-unit trial validity (invalid_times are probe-specific)
valid = np.ones((len(t0), len(units)), bool)
for (a0, a1, pr) in zip(i0, i1, inv_probe):
    tb = (t0 < a1) & (t1 > a0)
    valid[np.ix_(tb, np.array([u.loc[i, 'probe'] == pr for i in units]))] = False
ar = np.array([u.loc[i, 'area'] for i in units])
for a in np.unique(ar):
    print(a, 'units', (ar == a).sum(), '| trials valid for all units in area', int(valid[:, ar == a].all(1).sum()))
np.savez(out, valid=valid, X=X, area=np.array([u.loc[i, 'area'] for i in units]), unit_id=np.array(units),
         ori=ori, tf=tf, t0=t0, run=run if run is not None else np.full(len(t0), np.nan))
print('saved', out, X.shape)
