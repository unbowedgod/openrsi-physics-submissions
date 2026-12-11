"""R2: turn each exact certificate into a short human-checkable conditional inequality.
Keeps y-terms that do not vanish merely because W is a function of B and of C (and of anything containing them),
then substitutes H(S u W) = H(S) when S contains B or C, and H(A u W) - H(W) = H(A) - I(A;BC)."""
import json
from fractions import Fraction as F
from pm import *
from dmlp import build_rows
R = load_rays(); C = json.load(open('../certs_dm.json'))
LB = '12345W'
def hs(S): return 'h' + name(S, LB)
out = {}
for k in ['333', '419', '612', '874']:
    A, B, Cc, D = C[k]['inst']; h = vec_to_h(R[int(k)]); m, rows = build_rows(h, [(A, B, Cc, D)])
    el = elemental(m); W = 1 << 5
    def red(S):  # substitute functional dependence of W
        if S & W and ((S & ~W) & B == B or (S & ~W) & Cc == Cc):
            return S & ~W
        return S
    terms = []; lin = {}
    for i, v in C[k]['y'].items():
        key, d = el[int(i)]
        dd = {}
        for T, c in d.items():
            T2 = red(T); dd[T2] = dd.get(T2, 0) + c
        dd = {T: c for T, c in dd.items() if c}
        if not dd: continue
        terms.append((F(v), key))
        for T, c in dd.items(): lin[T] = lin.get(T, 0) + F(v) * c
    lin = {T: c for T, c in lin.items() if c}
    # remaining W-masks must be exactly {A|W:+1, W:-1} -> H(A|W) = H(A) - I(A;BC)
    wpart = {T: c for T, c in lin.items() if T & W}
    assert wpart == {A | W: 1, W: -1}, wpart
    rest = {T: c for T, c in lin.items() if not T & W}
    IA = I(h, A, B | Cc)
    val = h[A] - IA + sum(c * h[T] for T, c in rest.items())
    tstr = ' + '.join(('' if v == 1 else str(v)) + (f"H({LB[kk[1]]}|rest)" if kk[0] == 'FD' else f"I({LB[kk[1]]};{LB[kk[2]]}|{name(kk[3], LB)})") for v, kk in terms)
    lstr = ' '.join(f"{'+' if c > 0 else '-'}{'' if abs(c) == 1 else abs(c)}{hs(T)}" for T, c in sorted(rest.items(), key=lambda t: (bin(t[0]).count('1'), t[0])))
    print(f"ray {k}: premises X{name(A)} _|_ X{name(B)} | X{name(Cc)}  and  X{name(A)} _|_ X{name(Cc)} | X{name(B)}")
    print(f"   0 <= {tstr}")
    print(f"     = h{name(A)} - I({name(A)};{name(B|Cc)}) {lstr}")
    print(f"   on the ray: h{name(A)}={h[A]}, I({name(A)};{name(B|Cc)})={IA}, value = {val}")
    out[k] = dict(premise=[name(A), name(B), name(Cc)], terms=tstr, linear=f"h{name(A)} - I({name(A)};{name(B|Cc)}) {lstr}", value=str(val))
json.dump(out, open('../reduced_certs.json', 'w'), indent=1)
