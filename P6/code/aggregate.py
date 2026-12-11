"""Aggregate per-code exact scan records (m3exact output) into results/summary.json and
results/per_code_<L>.jsonl (code index, beat, tie, nonpos, best, best_below, argmax)."""
import os, sys, json, glob
src = sys.argv[1]; dst = sys.argv[2]
os.makedirs(dst, exist_ok=True)
summary = {}
for L in ['4', '6', '8', '10', '12', '14', '16', '18', '20', '22e']:
    R = []
    for f in sorted(glob.glob(os.path.join(src, f'm3x_{L}_*.jsonl'))):
        R += [json.loads(l) for l in open(f)]
    if not R:
        continue
    R.sort(key=lambda d: d['code'])
    assert len({d['code'] for d in R}) == len(R)
    with open(os.path.join(dst, f'per_code_{L}.jsonl'), 'w', newline='\n') as f:
        for d in R:
            po = d['per_output']
            jb = max(po, key=lambda r: r[4]); jl = max(po, key=lambda r: r[6])
            f.write(json.dumps({'code': d['code'], 'N': d['N'], 'beat': d['beat'], 'tie': d['tie'], 'nonpos': d['nonpos'],
                                'max_ratio': d['best'], 'max_ratio_output': jb[0], 'max_ratio_twist': jb[5],
                                'best_below_1': d['below'], 'below_output': jl[0], 'below_twist': jl[7]}) + '\n')
    bl = max(R, key=lambda d: d['below'])
    jl = max(bl['per_output'], key=lambda r: r[6])
    summary[L] = {'N': R[0]['N'], 'inputs': R[0]['N'] - 1, 'codes': len(R),
                  'cases': sum(len(d['per_output']) * (1 << (d['N'] - 1)) for d in R),
                  'beat': sum(d['beat'] for d in R), 'tie': sum(d['tie'] for d in R), 'nonpos': sum(d['nonpos'] for d in R),
                  'max_ratio': max(d['best'] for d in R),
                  'best_below_1': bl['below'], 'best_below_1_at': {'code': bl['code'], 'output': jl[0], 'twist_mask': jl[7]}}
json.dump(summary, open(os.path.join(dst, 'summary.json'), 'w', newline='\n'), indent=1)
for k, v in summary.items():
    print(k, v)
