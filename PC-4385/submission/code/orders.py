"""R2: order-by-order NONLINEAR solution of the 41 safe mixed+triple master equations with no family ansatz,
exact rational arithmetic, compared with the printed heterotic-branch tables of arXiv:2610.12318
(Sec. 4.1, eq:SUSY_akq / eq:SUSY_bkq, hatted, g = kappa = 1).

The diagonal parameters bhat_{0,0}, bhat_{2,2}, ... are given random rational values (the only freedom the
solver finds: one per odd degree); everything else is SOLVED from the equations evaluated at random integer
points and compared exactly with the paper's polynomials evaluated at the same parameter values.
usage: python orders.py NMAX [ntrials]
"""
import sys, random
from fractions import Fraction as Fr
import sympy as sp
from fastkernel import compile_eqs
from linear import unique_eqs
from master import g2, k2

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 9
NTR = int(sys.argv[2]) if len(sys.argv) > 2 else 2

def paper_tables():
    B0, B2, B4, B6, B8 = sp.symbols('B00 B22 B44 B66 B88'); R = sp.Rational
    pa = {(0,0): 0, (1,0): 4*B2, (2,0): 0, (2,1): 0, (3,0): 16*B4, (3,1): 32*B4, (4,0): 0, (4,1): -8*B2**2, (4,2): -16*B2**2,
          (5,0): 64*B6, (5,1): 192*B6, (5,2): 320*B6, (6,0): 0, (6,1): -64*B2*B4, (6,2): -192*B2*B4, (6,3): -256*B2*B4,
          (7,0): 256*B8, (7,1): 1024*B8, (7,2): R(32,3)*B2**3 + R(7168,3)*B8, (7,3): 32*B2**3 + 3584*B8}
    pb = {(0,0): B0, (2,2): B2, (4,4): B4, (6,6): B6, (8,8): B8,
        (1,0): -B0**2, (2,0): B0**3 - B2, (3,0): B0*B2 - B0**4, (3,2): -B0*B2,
        (4,0): B0**5 - B2*B0**2 - 3*B4, (4,2): B2*B0**2 + 2*B4,
        (5,0): -B0**6 + B2*B0**3 + 3*B4*B0 - R(1,2)*B2**2, (5,2): -2*B4*B0 + B2**2 - B0**3*B2, (5,4): -R(1,2)*B2**2 - B0*B4,
        (6,0): B0**7 - B2*B0**4 - 3*B4*B0**2 + R(1,2)*B2**2*B0 - 9*B6, (6,2): B2*B0**4 + 2*B4*B0**2 - B2**2*B0 + 3*B6,
        (6,4): B4*B0**2 + R(1,2)*B2**2*B0 + 5*B6,
        (7,0): -B0**8 + B2*B0**5 + 3*B4*B0**3 - R(1,2)*B2**2*B0**2 + 9*B6*B0 - 3*B2*B4,
        (7,2): -2*B4*B0**3 + B2**2*B0**2 - 3*B6*B0 - B0**5*B2 + 5*B2*B4,
        (7,4): -B4*B0**3 - R(1,2)*B2**2*B0**2 - 5*B6*B0 - B2*B4, (7,6): -B2*B4 - B0*B6,
        (8,0): B0**9 - B2*B0**6 - 3*B4*B0**4 + R(1,2)*B2**2*B0**3 - 9*B6*B0**2 + 3*B2*B4*B0 - R(1,6)*B2**3 - R(85,3)*B8,
        (8,2): B2*B0**6 + 2*B4*B0**4 - B2**2*B0**3 + 3*B6*B0**2 - 5*B2*B4*B0 + R(1,2)*B2**3 + 4*B8,
        (8,4): B4*B0**4 + R(1,2)*B2**2*B0**3 + 5*B6*B0**2 + B2*B4*B0 - R(1,2)*B2**3 + 14*B8,
        (8,6): R(1,6)*B2**3 + B0*B4*B2 + B0**2*B6 + R(28,3)*B8}
    return (B0, B2, B4, B6, B8), pa, pb

def solve_exact(rows, rhs, ncol):
    """Gauss-Jordan over Q; returns (solution with None for free columns, rank, consistent)."""
    M = [r[:] + [v] for r, v in zip(rows, rhs)]; piv = []; r = 0
    for c in range(ncol):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; inv = 1 / M[r][c]; M[r] = [v * inv for v in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c]; M[i] = [a - f*b for a, b in zip(M[i], M[r])]
        piv.append(c); r += 1
    consistent = all(row[-1] == 0 for row in M[r:])
    sol = [None]*ncol
    for i, c in enumerate(piv): sol[c] = M[i][-1]
    return sol, r, consistent

class Series:
    """S_n, D_n homogeneous parts from coefficient dicts a[(k,q)], b[(k,q)] (2610.12318 conventions)."""
    def __init__(self): self.a, self.b = {}, {}
    def A(self, k, q): return self.a[(k, min(q, k - q))]
    def S(self, n, p, q):
        if n == 0: return Fr(1)
        if n < 2: return Fr(0)
        k = n - 2
        return -p*q*sum(self.A(k, j) * p**(k-j) * q**j for j in range(k + 1))
    def D(self, n, p, q):
        if n == 0: return Fr(1)
        k = n - 1
        return -p*sum(self.b[(k, j)] * p**(k-j) * (2*q + p)**j for j in range(0, k + 1, 2))

def run_trial(ceqs, params, rng):
    ser = Series(); free_log = []
    for n in range(1, NMAX + 1):
        unk = ([('a', n-2, j) for j in range(0, (n-2)//2 + 1)] if n >= 2 else []) + [('b', n-1, j) for j in range(0, n, 2)]
        rows, rhs = [], []
        for terms in ceqs:
            for _ in range(len(unk) + 3):
                X = [rng.randint(-60, 60) for _ in range(3)]
                row = [Fr(0)]*len(unk); r_ = Fr(0)
                for cf, f1, f2 in terms:
                    c = Fr(int(cf(*X)))
                    args = [(kind, Fr(int(a_(*X))), Fr(int(b_(*X)))) for kind, a_, b_ in (f1, f2)]
                    val = lambda kind, m, p, q: ser.S(m, p, q) if kind == 'S' else ser.D(m, p, q)
                    # known part: sum_{m=1}^{n-1} F1_m F2_{n-m}
                    r_ += c * sum(val(args[0][0], m, *args[0][1:]) * val(args[1][0], n - m, *args[1][1:]) for m in range(1, n))
                    for kind, p, q in args:   # linear part F_n * 1
                        for i, (typ, k, j) in enumerate(unk):
                            if (typ == 'a') == (kind == 'S'):
                                if typ == 'a':
                                    mono = p**(k-j)*q**j + (p**j*q**(k-j) if j != k - j else 0)
                                    row[i] += c * (-p*q*mono)
                                else:
                                    row[i] += c * (-p * p**(k-j) * (2*q + p)**j)
                rows.append(row); rhs.append(-r_)
        sol, rank, ok = solve_exact(rows, rhs, len(unk))
        assert ok, f'inconsistent at n={n}'
        free = [unk[i] for i in range(len(unk)) if sol[i] is None]
        rank0 = rank
        if free:
            # impose the diagonal parameter bhat_{n-1,n-1} and re-solve
            assert free and n % 2 == 1, (n, free)
            diag = unk.index(('b', n-1, n-1))
            pin = [Fr(0)]*len(unk); pin[diag] = Fr(1)
            sol, rank, ok = solve_exact(rows + [pin], rhs + [params[n-1]], len(unk))
            assert ok and None not in sol, (n, sol)
        free_log.append((n, len(unk), rank0, [f for f in free]))
        for (typ, k, j), v in zip(unk, sol):
            (ser.a if typ == 'a' else ser.b)[(k, j)] = v
    return ser, free_log

if __name__ == '__main__':
    eqs = [e.subs({g2: 1, k2: 1}) for e in unique_eqs(['MIX', 'TRIPLE'])]
    ceqs = compile_eqs([e for e in eqs if sp.expand(e) != 0])
    syms, pa, pb = paper_tables()
    rng = random.Random(2610)
    for trial in range(NTR):
        params = {k: Fr(rng.randint(-30, 30), rng.randint(1, 7)) for k in range(0, NMAX, 2)}
        ser, log = run_trial(ceqs, params, rng)
        if trial == 0:
            for n, nu, rk, fr in log: print(f'  degree {n}: unknowns {nu}, rank {rk}, undetermined {fr}')
        subs = {sym: sp.Rational(params[2*i].numerator, params[2*i].denominator) for i, sym in enumerate(syms) if 2*i in params}
        bad, cnt = [], 0
        for (k, q), P in pa.items():
            if k <= NMAX - 2:
                cnt += 1; v = ser.A(k, q)
                if sp.Rational(v.numerator, v.denominator) != sp.sympify(P).subs(subs): bad.append(('a', k, q))
        for (k, q), P in pb.items():
            if k <= NMAX - 1:
                cnt += 1; v = ser.b[(k, q)]
                if sp.Rational(v.numerator, v.denominator) != sp.sympify(P).subs(subs): bad.append(('b', k, q))
        print(f'trial {trial}: params {dict((k, str(v)) for k, v in params.items())}; compared {cnt} coefficients with 2610.12318; mismatches: {bad}')
