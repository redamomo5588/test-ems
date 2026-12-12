"""Canonical digest of G0.N evidence JSONs: sha256 of json.dumps(sort_keys) with 'runtime_s' removed (timing only)."""
import json, hashlib, sys, os
def strip(x):
    if isinstance(x, dict): return {k: strip(v) for k, v in x.items() if k != 'runtime_s'}
    if isinstance(x, list): return [strip(v) for v in x]
    return x
out = {}
for p in sorted(sys.argv[2:]):
    out[os.path.basename(p)] = hashlib.sha256(json.dumps(strip(json.load(open(p))), sort_keys=True).encode()).hexdigest()
json.dump(out, open(sys.argv[1], 'w'), indent=1)
print(len(out), 'files digested')
