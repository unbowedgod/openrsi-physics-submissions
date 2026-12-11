"""Summarize B&B result files: every slab ok, slabs contiguous, union = requested sigma range."""
import json, sys
def summ(files, lo, hi):
    rows = []
    for f in files:
        rows += [json.loads(l) for l in open(f)]
    rows.sort(key=lambda r: r['slab'][0])
    contiguous = all(abs(rows[i]['slab'][1] - rows[i + 1]['slab'][0]) < 1e-9 for i in range(len(rows) - 1))
    allok = all(r['ok'] and r['nfails'] == 0 for r in rows)
    cover = abs(rows[0]['slab'][0] - lo) < 1e-9 and abs(rows[-1]['slab'][1] - hi) < 1e-9
    print('files:', files)
    print('  slabs: %d  sigma range: [%g, %g]  contiguous: %s  covers [%g,%g]: %s  all ok: %s'
          % (len(rows), rows[0]['slab'][0], rows[-1]['slab'][1], contiguous, lo, hi, cover, allok))
    print('  total boxes evaluated: %d   min certified lower bound: %.3e   local radii: %s'
          % (sum(r['boxes'] for r in rows), min(r['min_lb'] for r in rows), sorted({r['r'] for r in rows})))
    print('  min local mu: %.3f   max local M: %.1f' % (min(r['local_mu'] for r in rows), max(r['local_M'] for r in rows)))
    return contiguous and allok and cover
ok1 = summ(['runs/main_a.jsonl', 'runs/main_b.jsonl'], 2.6, 7.25)
ok2 = summ(['runs/replay_a.jsonl', 'runs/replay_b.jsonl'], 2.6, 7.25)
print('VERDICT: Phi > 0 on (D minus rho) x [2.6, 7.25] certified by main run:', ok1, ' and by replay:', ok2)
