"""Independent exact check (no permanents): expand prod_i (sum_o U[o,i] x_o) symbolically in Q(sqrt2),
read Fock amplitudes, and certify the heralded GHZ yield of the 12-mode circuit exactly.
Usage: python verify_exact.py circuit.json"""
import json, sys, math, itertools
import sympy as sp
from collections import defaultdict

def load(path):
    c = json.load(open(path))
    U = sp.Matrix(c['unitary']).applyfunc(sp.nsimplify)   # entries as exact strings e.g. "sqrt(2)/2"
    return c, U

def tau3(a):  # Cayley hyperdeterminant based 3-tangle numerator, a: dict bits->amp
    g = lambda i,j,k: a[(i,j,k)]
    d1 = g(0,0,0)**2*g(1,1,1)**2 + g(0,0,1)**2*g(1,1,0)**2 + g(0,1,0)**2*g(1,0,1)**2 + g(1,0,0)**2*g(0,1,1)**2
    d2 = (g(0,0,0)*g(1,1,1)*g(0,1,1)*g(1,0,0) + g(0,0,0)*g(1,1,1)*g(1,0,1)*g(0,1,0)
          + g(0,0,0)*g(1,1,1)*g(1,1,0)*g(0,0,1) + g(0,1,1)*g(1,0,0)*g(1,0,1)*g(0,1,0)
          + g(0,1,1)*g(1,0,0)*g(1,1,0)*g(0,0,1) + g(1,0,1)*g(0,1,0)*g(1,1,0)*g(0,0,1))
    d3 = g(0,0,0)*g(1,1,0)*g(1,0,1)*g(0,1,1) + g(1,1,1)*g(0,0,1)*g(0,1,0)*g(1,0,0)
    return d1 - 2*d2 + 4*d3

def main(path):
    c, U = load(path)
    m = U.shape[0]; inp = c['input_modes']; pairs = [tuple(p) for p in c['output_pairs']]
    outm = [x for p in pairs for x in p]; her = [k for k in range(m) if k not in outm]
    assert sp.simplify(U.H * U - sp.eye(m)) == sp.zeros(m), 'not unitary'
    assert m <= 18 and len(inp) == 6
    xs = sp.symbols(f'x0:{m}')
    poly = sp.Poly(sp.expand(sp.prod([sum(U[o, i] * xs[o] for o in range(m)) for i in inp])), *xs)
    byh = defaultdict(dict); total = 0
    for mon, coef in poly.terms():
        a = sp.nsimplify(coef * sp.sqrt(sp.prod([sp.factorial(n) for n in mon])))
        total += sp.Abs(a)**2
        byh[tuple(mon[k] for k in her)][tuple(mon[k] for k in outm)] = a
    assert sp.nsimplify(sp.simplify(total)) == 1, total
    succ = sp.Integer(0); rows = []
    for h, vec in sorted(byh.items()):
        p = sp.nsimplify(sp.simplify(sum(sp.Abs(v)**2 for v in vec.values())))
        if p == 0: continue
        amp = {}; leak = sp.Integer(0)
        for o, v in vec.items():
            occ = dict(zip(outm, o))
            bits = []
            for (r0, r1) in pairs:
                if occ[r0] + occ[r1] != 1: bits = None; break
                bits.append(occ[r1])
            if bits is None: leak += sp.Abs(v)**2
            else: amp[tuple(bits)] = v
        for b in itertools.product([0,1], repeat=3): amp.setdefault(b, sp.Integer(0))
        leak = sp.nsimplify(sp.simplify(leak))
        t = sp.nsimplify(sp.simplify(4 * sp.Abs(tau3(amp)) / p**2)) if leak == 0 else 0
        ok = (leak == 0 and t == 1)
        if ok: succ += p
        rows.append((h, p, leak, t, ok))
    for r in rows:
        if r[4]: print('herald', r[0], 'p =', r[1], 'tau3 =', r[3])
    print('nonzero heralds:', len(rows), ' successful:', sum(r[4] for r in rows))
    print('EXACT total success probability =', sp.nsimplify(succ))
    return succ

if __name__ == '__main__':
    main(sys.argv[1])
