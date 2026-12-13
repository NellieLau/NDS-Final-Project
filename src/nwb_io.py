"""Minimal h5py loader for Allen Brain Observatory Neuropixels NWB files (no allensdk needed)."""
import os
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

# lab-9 session; set LAB9_NWB to override (download: python scripts/download_data.py --lab9)
NWB = os.environ.get("LAB9_NWB", str(Path(__file__).resolve().parents[1] / "data/raw/lab9/ecephys_session_715093703.nwb"))


def _dec(a):
    return np.array([x.decode() if isinstance(x, bytes) else x for x in a])


def load_units(path=NWB, allen_qc=True):
    """Unit table with brain area (from peak channel). Allen default QC filter if allen_qc."""
    with h5py.File(path, "r") as f:
        u = f["units"]
        df = pd.DataFrame({k: u[k][()] for k in
                           ["id", "peak_channel_id", "firing_rate", "isi_violations",
                            "amplitude_cutoff", "presence_ratio", "snr"]})
        df["quality"] = _dec(u["quality"][()])
        e = f["general/extracellular_ephys/electrodes"]
        loc = dict(zip(e["id"][()], _dec(e["location"][()])))
        df["area"] = df["peak_channel_id"].map(loc)
        df["row"] = np.arange(len(df))
    if allen_qc:
        df = df[(df.isi_violations < 0.5) & (df.amplitude_cutoff < 0.1) & (df.presence_ratio > 0.9)]
    return df.reset_index(drop=True)


def load_spike_times(rows, path=NWB):
    """List of spike-time arrays (s) for the given unit row indices."""
    with h5py.File(path, "r") as f:
        idx = f["units/spike_times_index"][()]
        st = f["units/spike_times"]
        starts = np.r_[0, idx[:-1]]
        return [st[starts[r]:idx[r]] for r in rows]


def load_stim(name, path=NWB, cols=("orientation", "temporal_frequency", "contrast")):
    with h5py.File(path, "r") as f:
        g = f[f"intervals/{name}_presentations"]
        df = pd.DataFrame({"start": g["start_time"][()], "stop": g["stop_time"][()]})
        for c in cols:
            if c in g:
                v = g[c][()]
                df[c] = _dec(v) if v.dtype == object else v
    return df


def count_matrix(spikes, starts, t0=0.0, t1=None, stops=None):
    """trials x neurons spike counts in [start+t0, start+t1) (or until stop)."""
    ends = starts + t1 if t1 is not None else stops
    out = np.empty((len(starts), len(spikes)))
    for j, s in enumerate(spikes):
        out[:, j] = np.searchsorted(s, ends) - np.searchsorted(s, starts + t0)
    return out
