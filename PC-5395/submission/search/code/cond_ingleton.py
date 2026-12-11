"""Studeny 2021 (arXiv 2012.04092) Theorem 1: for entropic h and disjoint X,Y,Z,U,
Ingleton expression sq(X,Y|Z,U) (M.1: = D(Z,U|X)+D(Z,U|Y)+D(X,Y|0)-D(Z,U|0)) is >= 0 if
 [1cI] D(X,Y|0)=0=D(X,Y|Z)   [2cI] D(X,Y|Z)=0=D(Y,U|Z)   [3cI] D(X,Z|U)=0=D(X,U|Z)
 [4cI] D(X,Z|U)=0=D(Z,U|X)   [5cI] D(X,Z|U)=0=D(Y,Z|U)
(and versions under X<->Y, Z<->U). Conditioned on W (all terms | W) also valid."""
from pm import *
from itertools import product
R = load_rays()
def D(h,A,B,C,W): return I(h,A,B,C|W)
def sq(h,X,Y,Z,U,W): return D(h,Z,U,X,W)+D(h,Z,U,Y,W)+D(h,X,Y,0,W)-D(h,Z,U,0,W)
FORMS = {
 '1cI': lambda h,X,Y,Z,U,W: [D(h,X,Y,0,W), D(h,X,Y,Z,W)],
 '2cI': lambda h,X,Y,Z,U,W: [D(h,X,Y,Z,W), D(h,Y,U,Z,W)],
 '3cI': lambda h,X,Y,Z,U,W: [D(h,X,Z,U,W), D(h,X,U,Z,W)],
 '4cI': lambda h,X,Y,Z,U,W: [D(h,X,Z,U,W), D(h,Z,U,X,W)],
 '5cI': lambda h,X,Y,Z,U,W: [D(h,X,Z,U,W), D(h,Y,Z,U,W)],
}
def scan(k):
    h = vec_to_h(R[k]); hits=[]; nviol=0
    for lab in product('XYZUWo', repeat=5):
        if not all(c in lab for c in 'XYZU'): continue
        m = {c: sum(1<<i for i,l in enumerate(lab) if l==c) for c in 'XYZUW'}
        X,Y,Z,U,W = (m[c] for c in 'XYZUW')
        v = sq(h,X,Y,Z,U,W)
        if v >= 0: continue
        nviol += 1
        for f,prem in FORMS.items():
            # the theorem is stated for a fixed (X,Y|Z,U); symmetric versions are
            # covered because the labeling loop already runs over all swaps
            if all(p == 0 for p in prem(h,X,Y,Z,U,W)):
                hits.append((''.join(lab), f, v))
    return nviol, hits
if __name__ == '__main__':
    import sys
    ks = [int(a) for a in sys.argv[1:]] or [333,419,612,874,1313]
    for k in ks:
        nv, hits = scan(k)
        print(k, 'violated Ingleton labelings', nv, 'conditional-Ingleton contradictions', len(hits), hits[:8])
