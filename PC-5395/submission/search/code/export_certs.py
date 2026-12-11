"""Export all exclusion certificates in a self-describing, index-free JSON format for replay.py.
Subsets are written as strings of element labels: '1'..'5' original variables, 'W','V' auxiliary ones."""
import json, sys
from fractions import Fraction as Fr
from pm import *
from dmlp import build_rows, dm_instances, nontrivial
from ext import w_rows
from exact import certify, verify
LB = '12345WV'
S = lambda mask: name(mask, LB) if mask else ''
R = load_rays()

def row_desc(eqs_meta, e):
    return eqs_meta[e]

def meta_rows(insts):
    meta = [{'type': 'value', 'set': S(T)} for T in range(1, 32)]
    for t, (A, B, C, D) in enumerate(insts):
        w = LB[5 + t]
        meta.append({'type': 'function_of', 'aux': w, 'of': S(B | D)})
        meta.append({'type': 'function_of', 'aux': w, 'of': S(C | D)})
        meta.append({'type': 'markov', 'aux': w, 'A': S(A), 'rest': S(B | C | D)})
    return meta

def ykey(k):
    return {'type': 'FD', 'i': LB[k[1]]} if k[0] == 'FD' else {'type': 'CI', 'i': LB[k[1]], 'j': LB[k[2]], 'K': S(k[3])}

def pack(cert, m, meta, T=None):
    el = elemental(m)
    d = {'y': [[ykey(el[int(i)][0]), str(v)] for i, v in cert['y'].items()],
         'z': [[meta[int(e)], str(v)] for e, v in cert['z'].items()]}
    if T is not None:
        d['target'] = {S(k): v for k, v in T.items()}
    return d

def step_desc(inst, t):
    A, B, C, D = inst
    return {'aux': LB[5 + t], 'A': S(A), 'B': S(B), 'C': S(C), 'D': S(D)}

def Iform(A, B, C):
    d = {}
    for T, c in ((A | C, 1), (B | C, 1), (A | B | C, -1), (C, -1)):
        if T: d[T] = d.get(T, 0) + c
    return {T: c for T, c in d.items() if c}

out = {}
def single(k, inst):
    h = vec_to_h(R[k]); m, eqs = build_rows(h, [inst])
    c = certify(m, eqs); assert c and verify(m, eqs, c)
    meta = meta_rows([inst])
    return {'ray': k, 'vector': R[k], 'steps': [step_desc(inst, 0)], 'premise_certificates': [],
            'infeasibility_certificate': pack(c, m, meta)}

X = lambda *e: sum(1 << (i - 1) for i in e)
targets = {333: (X(5), X(2), X(3, 4), 0), 419: (X(2), X(1), X(4, 5), 0),
           612: (X(3), X(1), X(2, 5), 0), 874: (X(2), X(1), X(4, 5), 0)}
for k, inst in targets.items():
    out[str(k)] = single(k, inst); print(k, 'ok')
# 1313: two steps
h = vec_to_h(R[1313]); i1 = (X(1), X(2), X(3), X(5)); i2 = (X(4), X(2), X(5) | 32, 0)
m1, eq1 = build_rows(h, [i1]); meta1 = meta_rows([i1])
prem = []
for (A, B, C) in [(X(4), X(2), X(5) | 32), (X(4), X(5) | 32, X(2))]:
    T = Iform(A, B, C); c = certify(m1, eq1, T); assert c and verify(m1, eq1, c, T)
    prem.append({'step': 1, 'statement': {'A': S(A), 'B': S(B), 'C': S(C)}, 'certificate': pack(c, m1, meta1, T)})
eq2 = eq1 + w_rows(i2, 6); meta2 = meta_rows([i1, i2])
c = certify(7, eq2); assert c and verify(7, eq2, c)
out['1313'] = {'ray': 1313, 'vector': R[1313], 'steps': [step_desc(i1, 0), step_desc(i2, 1)],
               'premise_certificates': prem, 'infeasibility_certificate': pack(c, 7, meta2)}
print(1313, 'ok')
# controls: the 11 Ingleton-violating undecided types (also excluded by a single W)
ctrl = {}
for k in [277, 373, 421, 590, 879, 910, 918, 940, 1138, 1185, 1198]:
    hk = vec_to_h(R[k])
    from dmlp import feasible
    inst = next(x for x in dm_instances(hk) if nontrivial(hk, x) and feasible(hk, [x])[0] == 2)
    ctrl[str(k)] = single(k, inst)
print('controls ok', len(ctrl))
json.dump({'targets': out, 'other_undecided': ctrl}, open(sys.argv[1], 'w'), indent=1)
