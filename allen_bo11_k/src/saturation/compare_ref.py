"""Compare a Torch sat_<sid>.json with the cloud reference (results/saturation/ref).
Usage: python -I compare_ref.py new.json ref.json
Pass rule (TORCH_PROMPT): real I_end within 2 %, shuffle I_end within 3 %."""
import sys, json
new, ref = (json.load(open(p)) for p in sys.argv[1:3])
ok = True
for a, rv in ref['areas'].items():
    for tag in rv:
        r, n = rv[tag], new['areas'][a][tag]
        re_, ne_ = r['real']['I_mean'][-1], n['real']['I_mean'][-1]
        rs, ns = r['shuf']['I_mean'][-1], n['shuf']['I_mean'][-1]
        dr, ds = (ne_ - re_) / re_, (ns - rs) / rs
        good = abs(dr) <= 0.02 and abs(ds) <= 0.03 and r['N'] == n['N'] and r['trials'] == n['trials']
        ok &= good
        print(f"{a:6s} {tag:10s} N {n['N']:3d} | real {ne_:7.1f} vs {re_:7.1f} ({dr:+.2%}) | shuf {ns:7.1f} vs {rs:7.1f} ({ds:+.2%})"
              f" | intercept {n['real']['intercept']:+.4f} vs {r['real']['intercept']:+.4f} | {'ok' if good else 'MISMATCH'}")
print('PASS' if ok else 'FAIL')
