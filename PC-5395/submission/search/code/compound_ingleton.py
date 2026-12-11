from pm import *
from itertools import product
R = load_rays()
def assignments(n=5):
    # each element -> A,B,C,D,Z (conditioning), or dropped (X)
    for lab in product('ABCDZX', repeat=n):
        if all(c in lab for c in 'ABCD'):
            yield lab
def ing(h, lab):
    m = {c: sum(1<<i for i,l in enumerate(lab) if l==c) for c in 'ABCDZ'}
    A,B,C,D,Z = (m[c] for c in 'ABCDZ')
    return I(h,A,B,C|Z)+I(h,A,B,D|Z)+I(h,C,D,Z)-I(h,A,B,Z)
targets=[333,419,612,874,1313]
import sys
for k in targets:
    h=vec_to_h(R[k]); viol=[]
    for lab in assignments():
        v=ing(h,lab)
        if v<0: viol.append((''.join(lab),v))
    print(k, R[k], 'compound Ingleton violations:', len(viol), viol[:6])
