"""For each nonlocal NS vertex class (ns_vertex_classes.json), find a facet in a known class that it violates
(exact). Output JSON."""
import sys, os, json, numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ns_check import solve_alpha, min_over_orbit, exact_value
from adm2244 import VCG, NV, V64
def cg_of_full(p):
    # p over coords (a,b,x,y) ordered x,y,a,b ; CG: pA(a|x) a<3, pB(b|y) b<3, p(ab|xy) a,b<3
    P = {}; k = 0
    for x in range(2):
        for y in range(2):
            for a in range(4):
                for b in range(4): P[(a, b, x, y)] = p[k]; k += 1
    r = []
    for x in range(2):
        for a in range(3): r.append(sum(P[(a, b, x, 0)] for b in range(4)))
    for y in range(2):
        for b in range(3): r.append(sum(P[(a, b, 0, y)] for a in range(4)))
    for x in range(2):
        for y in range(2):
            for a in range(3):
                for b in range(3): r.append(P[(a, b, x, y)])
    return r
st = json.load(open('adm_state.json'))
known = sorted([c for c in st['classes'].values() if c['tight'] != 240], key=lambda c: c['orbit'])
res = []
for vc in json.load(open(sys.argv[1])):
    p = [Fraction(t) for t in vc['N']]
    local = set(str(t) for t in p) <= {'0', '1'}
    if local: res.append(dict(values=sorted(set(map(str, p))), local=True)); continue
    alpha = solve_alpha(cg_of_full(p))
    # sanity: alpha reproduces p in full coords
    rec = [sum(alpha[i] * int(V64[i][e]) for i in range(NV)) for e in range(64)]
    assert rec == p and sum(alpha) == 1
    found = None
    for K in known:
        val, wit = min_over_orbit(K['S'], alpha)
        if val < -1e-9:
            ex, U = exact_value(K['S'], alpha, wit)
            if ex < 0: found = dict(class_tight=K['tight'], class_orbit=K['orbit'], violation=str(ex), facet_slack=[int(t) for t in U]); break
    res.append(dict(values=sorted(set(map(str, p))), local=False, rep=vc['N'], witness=found))
    print(res[-1]['values'], {k: v for k, v in (found or {}).items() if k != 'facet_slack'}, flush=True)
ok = all(r['local'] or r['witness'] for r in res)
json.dump(dict(classes=res, all_nonlocal_have_known_witness=ok), open(sys.argv[2], 'w'), indent=1)
print('ALL NONLOCAL NS VERTEX CLASSES VIOLATE A KNOWN FACET:', ok)
