"""Collect the summary lines of every check into check_output.txt. Usage: python -I make_check_output.py <work_dir> <out>"""
import sys, os, json, glob, re, ast
w, outp = os.path.abspath(sys.argv[1]), sys.argv[2]
rel = os.path.join(w, 'zenodo_x', 'LeeMarshall1113-heptagon-packing-f39d6ae')
L = []
A = L.append
A('PC-90003: summary of the audit checks. There is no checking program for this problem (catalog verification: "expert").')
A('Release: Zenodo 24451168 v1.0.1, heptagon-packing-v1.0.1.zip, 1,884,579 bytes, md5 2a887037dac556e1e2943d03929699db (= Zenodo),')
A('         sha256 53c19877f8daae7e3cf4a867b8b0af23e81732055a9e5b5c4e61578e9decd45c')
A('')
A('== 1. coverage.py (all bnb2 logs of the release) ==')
cov = open(os.path.join(w, 'coverage_out.txt'), encoding='utf-8').read().splitlines()
A(cov[0])
A('PROBLEMS lines (only the two intermediate links of the slice-38 resume chain are expected here):')
i = [k for k, l in enumerate(cov) if l.startswith('PROBLEMS')][0]
L.extend(cov[i:])
A('')
A('== 2. check_rig_consts.py (exact check of constant enclosures) ==')
L.extend(l for l in open(os.path.join(w, 'search', 'rig_consts.txt'), encoding='utf-8').read().splitlines() if 'FAIL' in l or 'max relative' in l or l.startswith('P') or l.startswith('U_'))
A('')
A('== 3. crosscheck_code.py (released code vs independent evaluator of the written definitions) ==')
L.extend(open(os.path.join(w, 'search', 'crosscheck_code.txt'), encoding='utf-8').read().splitlines())
A('')
A('== 4. search.py seed 90003 (random sample, 60 admissible points per root, interval-checked; then random-descent minima, float) ==')
L.extend(l for l in open(os.path.join(w, 'search', 'search.out'), encoding='utf-8').read().splitlines() if 'random sample' in l or 'done' in l)
A('')
A('== 5. search2.py (SLSQP adversarial search; end points interval-checked) ==')
for m in ('main', 'obt'):
    s = json.load(open(os.path.join(w, 'search', f'slsqp_{m}.json')))['summary']
    A(json.dumps(s))
A('')
A('== 6. from-scratch replays of released bnb2.py (final JSON line of the replay vs the original a1 log) ==')
A('Progress lines are printed by time, so the replay and the original share only some "processed" counts;')
A('at every shared count all counters must be identical (the run is deterministic).')
keys = ('processed', 'infeasible', 'first', 'second', 'dual', 'split', 'stuck', 'chart', 'done', 'open')
def progress(p):
    d = {}
    for l in open(p, encoding='utf-8'):
        m = re.match(r"\s*(\{'processed'.*?\})", l)
        if m:
            r = ast.literal_eval(m.group(1)); d[r['processed']] = r
    return d
for f in sorted(glob.glob(os.path.join(w, 'replay', '*.part*.log'))):
    name = os.path.basename(f); mode, k = name.split('.')[0].split('_k')
    op = os.path.join(rel, 'runs', 'sweep_main_a1' if mode == 'main' else 'sweep_obt_a1', f'k{k}.log')
    fin = [l for l in open(f, encoding='utf-8').read().splitlines() if l.startswith('{') and '"done"' in l]
    orig = [l for l in open(op, encoding='utf-8').read().splitlines() if l.startswith('{') and '"done"' in l]
    pa, pb = progress(f), progress(op); common = sorted(set(pa) & set(pb))
    A(f'{name}: progress lines replay {len(pa)}, original {len(pb)}; shared counts {len(common)}, identical '
      f'{sum(pa[c] == pb[c] for c in common)}; largest shared count {common[-1] if common else None}')
    if not fin: A(f'{name}: no final line (not finished)'); continue
    a, b = json.loads(fin[-1]), json.loads(orig[-1])
    same = all(a.get(x) == b.get(x) for x in keys)
    A(f'{name}: replay  ' + json.dumps({x: a.get(x) for x in keys if x in a}))
    A(f'{" " * len(name)}  original ' + json.dumps({x: b.get(x) for x in keys if x in b}))
    A(f'{" " * len(name)}  all counters identical: {same}')
open(outp, 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
print('\n'.join(L))
