"""Exact upper bound on the kernel of the linearised master equations at each degree n.

Rows = linearised equation evaluated at random integer points, reduced mod a prime p.
rank_p(sampled rows) <= rank_Q(true operator), so  computed kernel >= true kernel.
The exponential family supplies true kernel vectors (1 per odd n, 0 per even n), so when the
computed kernel equals that count the true kernel is exactly the family's tangent space.
usage: python fastkernel.py SECTORS NMAX [p]
"""
import sys, random, sympy as sp
from master import x1, x2, x3, g2, k2
from normal import S, D
from linear import unique_eqs

P = 2**61 - 1

def compile_eqs(eqs):
    """each equation -> list of (coef_fn, (kind1, a1, b1), (kind2, a2, b2)); args as int-linear lambdas."""
    out = []
    for e in eqs:
        if sp.expand(e) == 0: continue
        terms = []
        for term in sp.Add.make_args(sp.expand(e)):
            fs = [f for f in sp.Mul.make_args(term) if isinstance(f, sp.Function) or (f.is_Pow and isinstance(f.base, sp.Function))]
            flat = []
            for f in fs:
                if f.is_Pow: flat += [f.base] * int(f.exp)
                else: flat.append(f)
            assert len(flat) == 2, term
            coef = term / sp.Mul(*fs)
            cf = sp.lambdify((x1, x2, x3), coef, 'math')
            fac = [(('S' if f.func == S else 'D'), sp.lambdify((x1, x2, x3), f.args[0]), sp.lambdify((x1, x2, x3), f.args[1])) for f in flat]
            terms.append((cf, fac[0], fac[1]))
        out.append(terms)
    return out

def basis_fns(n):
    """S_n = s t P sym (P deg n-2), D_n = s^{n-q}(s+2t)^q, q even < n."""
    Sb, Db = [], []
    if n >= 2:
        for i in range(0, (n - 2)//2 + 1):
            j = n - 2 - i
            if i == j: Sb.append(lambda s, t, i=i, j=j: s*t*s**i*t**j)
            else: Sb.append(lambda s, t, i=i, j=j: s*t*(s**i*t**j + s**j*t**i))
    for q in range(0, n, 2):
        Db.append(lambda s, t, q=q: s**(n-q)*(s+2*t)**q)
    return Sb, Db

def rank_mod(rows, ncol):
    rows = [r[:] for r in rows]; r = 0
    for c in range(ncol):
        piv = next((i for i in range(r, len(rows)) if rows[i][c] % P), None)
        if piv is None: continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][c], P - 2, P)
        rows[r] = [v * inv % P for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c] % P:
                f = rows[i][c]; rows[i] = [(a - f*b) % P for a, b in zip(rows[i], rows[r])]
        r += 1
    return r

def kernel_dim(ceqs, n, rng):
    Sb, Db = basis_fns(n); nc = len(Sb) + len(Db)
    rows = []
    for terms in ceqs:
        for _ in range(nc + 4):
            X = [rng.randrange(-10**6, 10**6) for _ in range(3)]
            row = [0]*nc
            for cf, f1, f2 in terms:
                c = int(cf(*X))
                for kind, a, b in (f1, f2):
                    A, B = a(*X), b(*X)
                    vals = [fn(A, B) for fn in (Sb if kind == 'S' else Db)]
                    off = 0 if kind == 'S' else len(Sb)
                    for k, v in enumerate(vals): row[off + k] += c * v
            rows.append([v % P for v in row])
    return nc, nc - rank_mod(rows, nc)

if __name__ == '__main__':
    secs = sys.argv[1].split(','); N = int(sys.argv[2])
    eqs = unique_eqs(secs)
    ceqs = compile_eqs([e.subs({g2: 1, k2: 1}) for e in eqs])
    rng = random.Random(4385)
    print('sectors', secs, 'unique equations', len(eqs), flush=True)
    for n in range(1, N + 1):
        nc, kd = kernel_dim(ceqs, n, rng)
        fam = 1 if n % 2 else 0
        print(f'n={n:3d} unknowns={nc:3d} kernel<={kd}  family={fam}  {"OK" if kd == fam else "MISMATCH"}', flush=True)
