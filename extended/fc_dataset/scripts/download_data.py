"""Download every raw dataset the project uses into data/raw/ (standard library only; resumable; verified).

    python scripts/download_data.py --all                  # everything (~25 GB)
    python scripts/download_data.py --allen                # 8 Allen FC sessions (~21.7 GB)
    python scripts/download_data.py --allen --sessions 766640955 767871931   # a subset
    python scripts/download_data.py --lab9                 # course lab-9 session 715093703 (~2.9 GB)
    python scripts/download_data.py --rumyantsev           # Rumyantsev et al. 2020 calcium data (~0.28 GB)
    python scripts/download_data.py --all --check          # only verify what is already on disk

Sources
  Allen Brain Observatory, Visual Coding - Neuropixels (public AWS bucket, no account needed):
      https://allen-brain-observatory.s3.us-west-2.amazonaws.com/visual-coding-neuropixels/ecephys-cache/
  Rumyantsev et al. (2020) data, Zenodo record 12522419 (CC BY 4.0):
      https://zenodo.org/records/12522419
Interrupted downloads resume where they stopped (HTTP Range). Files are checked against the byte sizes
(Allen) and the md5 (Zenodo .mat) recorded when the analysis was run.
"""
import argparse
import hashlib
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
S3 = "https://allen-brain-observatory.s3.us-west-2.amazonaws.com/visual-coding-neuropixels/ecephys-cache"

# functional-connectivity sessions used in the analysis -> expected size in bytes
ALLEN_FC = {
    "766640955": 2881013020, "767871931": 2644247736, "768515987": 2852449060, "771160300": 2784039716,
    "771990200": 2456324796, "774875821": 2251686372, "778240327": 2839369128, "778998620": 2989635376,
}
LAB9 = ("715093703", 2856232912)
ZENODO = "https://zenodo.org/records/12522419/files"
RUMYANTSEV = [("AllOlegData_30Deg.mat", 283813372, "1f87fba0018cdac26a0f3376e4dd0461"),
              ("readme.rtf", None, None)]


def human(n):
    for unit in ["B", "KB", "MB", "GB"]:
        if n < 1024:
            return f"{n:.1f} {unit}"
        n /= 1024
    return f"{n:.1f} TB"


def md5sum(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def verify(path, size=None, md5=None):
    if not path.exists():
        return False, "missing"
    have = path.stat().st_size
    if size is not None and have != size:
        return False, f"size {have} != expected {size}"
    if md5 is not None and md5sum(path) != md5:
        return False, "md5 mismatch"
    return True, f"ok ({human(have)})"


def fetch(url, dest, size=None, md5=None, retries=8, check_only=False):
    dest.parent.mkdir(parents=True, exist_ok=True)
    ok, msg = verify(dest, size, md5)
    if ok or check_only:
        print(f"[{'ok' if ok else 'MISSING' if msg == 'missing' else 'BAD'}] {dest.relative_to(ROOT)}: {msg}")
        return ok
    part = dest.with_name(dest.name + ".part")
    for attempt in range(1, retries + 1):
        start = part.stat().st_size if part.exists() else 0
        req = urllib.request.Request(url, headers={"User-Agent": "nds-final-project-downloader"})
        if start:
            req.add_header("Range", f"bytes={start}-")
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                if start and r.status != 206:          # server ignored Range: restart from scratch
                    start = 0
                total = size or (start + int(r.headers.get("Content-Length", 0)))
                mode = "ab" if start else "wb"
                with open(part, mode) as f:
                    done, t0, last = start, time.time(), 0.0
                    while True:
                        block = r.read(1 << 20)
                        if not block:
                            break
                        f.write(block)
                        done += len(block)
                        if time.time() - last > 2:
                            rate = (done - start) / max(time.time() - t0, 1e-6)
                            pct = f"{100 * done / total:5.1f}%" if total else ""
                            print(f"\r  {dest.name}: {pct} {human(done)} at {human(rate)}/s   ", end="", flush=True)
                            last = time.time()
            print()
            if size is None or part.stat().st_size >= size:
                break
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            print(f"\n  attempt {attempt}/{retries} interrupted ({e}); resuming in 5 s")
            time.sleep(5)
    else:
        print(f"[FAILED] {dest.name} after {retries} attempts")
        return False
    part.replace(dest)
    ok, msg = verify(dest, size, md5)
    print(f"[{'ok' if ok else 'BAD'}] {dest.relative_to(ROOT)}: {msg}")
    if not ok:
        bad = dest.with_name(dest.name + ".bad")
        dest.replace(bad)
        print(f"  moved to {bad.name}; rerun to download again")
    return ok


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--allen", action="store_true", help="8 Allen functional-connectivity sessions")
    ap.add_argument("--sessions", nargs="+", help="subset of Allen FC session ids")
    ap.add_argument("--lab9", action="store_true", help="course lab-9 session 715093703 (static-grating pilot)")
    ap.add_argument("--rumyantsev", action="store_true", help="Rumyantsev et al. 2020 calcium data")
    ap.add_argument("--check", action="store_true", help="verify files on disk, download nothing")
    a = ap.parse_args()
    if not (a.all or a.allen or a.lab9 or a.rumyantsev):
        ap.print_help()
        return 0
    results = []
    if a.all or a.allen:
        ids = a.sessions or list(ALLEN_FC)
        unknown = [s for s in ids if s not in ALLEN_FC]
        if unknown:
            sys.exit(f"unknown session ids {unknown}; known: {list(ALLEN_FC)}")
        need = sum(ALLEN_FC[s] for s in ids)
        print(f"Allen FC sessions: {len(ids)} files, {human(need)} total")
        for s in ids:
            results.append(fetch(f"{S3}/session_{s}/session_{s}.nwb", RAW / "allen_fc" / f"session_{s}.nwb",
                                 size=ALLEN_FC[s], check_only=a.check))
    if a.all or a.lab9:
        s, size = LAB9
        print("Lab-9 course session")
        results.append(fetch(f"{S3}/session_{s}/session_{s}.nwb", RAW / "lab9" / f"ecephys_session_{s}.nwb",
                             size=size, check_only=a.check))
    if a.all or a.rumyantsev:
        print("Rumyantsev et al. 2020 (Zenodo 12522419)")
        for name, size, md5 in RUMYANTSEV:
            results.append(fetch(f"{ZENODO}/{name}?download=1", RAW / "rumyantsev2020" / name, size=size, md5=md5,
                                 check_only=a.check))
    n_ok = sum(results)
    print(f"\n{n_ok}/{len(results)} files verified.")
    return 0 if n_ok == len(results) else 1


if __name__ == "__main__":
    sys.exit(main())
