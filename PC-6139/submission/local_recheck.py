"""Re-run the local argument at rho (local.check, exact expansion point) for every sigma-slab recorded in runs/*.jsonl,
with the radius each slab used. The branch-and-bound boxes themselves do not depend on local.py except through the
skipped square, which local.check now covers with margin PAD (see local.py)."""
import json, glob, sys
import lat, cert4, local

# cutoffs each run used (main: bnb.py defaults; replay: replay.py)
PARAMS = {'main': (38.0, 60.0), 'replay': (44.0, 90.0)}

ok_all = True
for fn in sorted(glob.glob(sys.argv[1] if len(sys.argv) > 1 else 'runs/*.jsonl')):
    lat.LAM0, cert4.Q0 = PARAMS['replay' if 'replay' in fn else 'main']
    rows = [json.loads(l) for l in open(fn)]
    mus, Ms, margins, bad = [], [], [], []
    for row in rows:
        slo, shi = row['slab']; r = row['r']
        ok, mu, M, rad = local.check(r, slo, shi)[:4]
        mus.append(mu); Ms.append(M); margins.append(rad - (r + local.PAD))
        if not ok:
            bad.append((slo, shi, r))
    ok_all &= not bad
    print('%s: %d slabs, all local checks ok: %s; min mu %.3f, max M %.1f, min (3mu/M - R) %.2e'
          % (fn, len(rows), not bad, min(mus), max(Ms), min(margins)))
    if bad:
        print('  FAILED:', bad)
print('ALL LOCAL CHECKS (exact rho):', ok_all)
