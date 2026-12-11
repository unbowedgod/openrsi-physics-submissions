"""DFZ (arXiv 0910.0284) 24 five-variable linear rank inequalities, LHS <= RHS.
Terms: (coef, X, Y, Z) meaning coef*I(X;Y|Z), letters ABCDE."""
import re
from itertools import permutations
from pm import *
RAW = {
1:"I(A;B) <= I(A;B|C) + I(A;B|D) + I(C;D|E) + I(A;E)",
2:"I(A;B) <= I(A;B|C) + I(A;C|D) + I(A;D|E) + I(B;E)",
3:"I(A;B) <= I(A;C) + I(A;B|D) + I(B;E|C) + I(A;D|CE)",
4:"I(A;B) <= I(A;C) + I(A;B|DE) + I(B;D|C) + I(A;E|CD)",
5:"I(A;B) <= I(A;C) + I(B;D|C) + I(A;E|D) + I(A;B|CE) + I(B;C|DE)",
6:"I(A;B) <= I(A;C) + I(B;D|E) + I(D;E|C) + I(A;B|CD) + I(A;C|DE)",
7:"I(A;B) <= I(A;C|D) + I(A;E|C) + I(B;D) + I(B;D|CE) + I(A;B|DE)",
8:"2I(A;B) <= I(A;B|C) + I(A;B|D) + I(A;B|E) + I(C;D) + I(CD;E)",
9:"2I(A;B) <= I(A;C) + I(A;B|D) + I(A;B|E) + I(D;E) + I(B;DE|C)",
10:"2I(A;B) <= I(A;B|C) + I(A;B|D) + I(C;D) + I(A;E) + I(B;D|E) + I(A;C|DE)",
11:"I(A;BC) <= I(A;C|BD) + I(A;CE) + I(A;B|DE) + I(B;D|CE)",
12:"I(A;BC) <= I(A;C) + I(A;B|D) + I(A;D|E) + I(B;E|C) + I(A;C|BE) + I(C;E|BD)",
13:"I(A;BC) <= I(A;B|D) + I(A;CE) + I(B;D|CE) + I(A;C|BE) + I(C;E|BD)",
14:"I(A;BC) <= I(A;D) + I(B;E|D) + I(A;B|CE) + I(A;C|BD) + I(A;C|DE)",
15:"I(A;BC) <= I(A;D) + I(B;E|D) + I(A;C|E) + I(A;B|CD) + I(A;C|BD) + I(B;D|CE)",
16:"I(A;BC) <= I(A;B|CD) + I(A;C|BD) + I(BC;D|E) + I(B;C|DE) + I(A;E)",
17:"I(AB;CD) <= I(AB;D) + I(A;D|BC) + I(B;D|AC) + I(A;C|BE) + I(B;C|AE) + I(A;B|DE) + I(C;E|D)",
18:"I(A;B) + I(A;C) <= I(B;C) + I(A;B|D) + I(A;C|D) + I(B;D|E) + I(C;D|E) + I(A;E)",
19:"I(A;B) + I(A;C) <= I(B;D) + 2I(A;C|D) + I(A;B|E) + I(D;E) + I(B;E|CD) + I(C;D|BE)",
20:"I(A;B) + I(A;C) <= I(B;C) + I(B;D) + I(A;C|D) + I(A;B|E) + I(A;E|B) + I(C;D|E) + I(B;E|CD)",
21:"I(A;B) + I(A;C) <= I(B;D) + I(A;C|D) + I(A;D|E) + I(C;E) + I(A;B|CE) + I(B;C|DE) + I(B;E|CD)",
22:"2I(A;B) + I(A;C) <= I(A;B|C) + I(A;B|D) + I(C;D) + I(A;C|E) + I(A;D|E) + 2I(B;E) + I(B;C|DE) + I(C;E|BD)",
23:"I(A;B) + I(A;BC) <= I(A;B|D) + 2I(A;C|E) + I(B;E) + I(D;E) + I(A;B|CD) + 2I(B;D|CE) + I(C;E|BD)",
24:"I(A;CD) + I(B;CD) <= I(B;D) + I(B;C|E) + I(C;E|D) + I(A;E) + I(A;C|BD) + I(AB;D|C) + I(A;D|BE) + I(A;B|DE)",
}
TERM = re.compile(r'(\d*)I\(([A-E]+);([A-E]+)(?:\|([A-E]+))?\)')
def parse(s):
    lhs, rhs = s.split('<=')
    f = lambda side: [(int(c or 1), x, y, z or '') for c, x, y, z in TERM.findall(side)]
    return f(lhs), f(rhs)
INEQ = {k: parse(v) for k, v in RAW.items()}
def mask(letters, perm):
    return sum(1 << perm['ABCDE'.index(c)] for c in letters)
def slack(h, k, perm):
    """RHS - LHS (>=0 for linear polymatroids). perm: tuple, letter index -> element."""
    lhs, rhs = INEQ[k]
    p = dict(enumerate(perm))
    val = lambda t: t[0] * I(h, mask(t[1], p), mask(t[2], p), mask(t[3], p))
    return sum(map(val, rhs)) - sum(map(val, lhs))
if __name__ == '__main__':
    import sys
    R = load_rays()
    ks = [int(a) for a in sys.argv[1:]] or [333, 419, 612, 874, 1313]
    for k in ks:
        h = vec_to_h(R[k]); viol = []
        for i in INEQ:
            for perm in permutations(range(5)):
                s = slack(h, i, perm)
                if s < 0:
                    viol.append((i, ''.join('ABCDE'[perm.index(e)] for e in range(5)), s))
        print(k, 'DFZ violations:', len(viol), sorted(set(v[0] for v in viol)), viol[:4])
