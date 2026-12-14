"""Compare reproduced smoke-test JSON with the original (prints per-area max relative difference).
Usage: python -I e0_compare.py original.json reproduced.json
"""
import sys, json, numpy as np
A, B = (json.load(open(p)) for p in sys.argv[1:3])
def flat(d, pre=''):
    out = {}
    if isinstance(d, dict):
        for k, v in d.items(): out.update(flat(v, f'{pre}{k}.'))
    elif isinstance(d, list):
        for i, v in enumerate(d): out.update(flat(v, f'{pre}{i}.'))
    elif isinstance(d, (int, float)) and d is not None:
        out[pre[:-1]] = float(d)
    return out
fa, fb = flat(A), flat(B)
keys = sorted(set(fa) & set(fb)); miss = sorted(set(fa) ^ set(fb))
rel = {k: abs(fa[k] - fb[k]) / max(abs(fa[k]), 1e-9) for k in keys}
worst = sorted(rel.items(), key=lambda kv: -kv[1])[:10]
print(f'compared {len(keys)} numbers | only in one file: {len(miss)}')
print(f'max rel diff {max(rel.values()):.2e} | n with rel diff > 1e-3: {sum(v > 1e-3 for v in rel.values())}')
for k, v in worst: print(f'  {k}: {fa[k]:.6g} vs {fb[k]:.6g} (rel {v:.2e})')
