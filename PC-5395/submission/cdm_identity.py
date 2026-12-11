#!/usr/bin/env python3
"""Symbolic check of the identity behind the conditional inequality (CDM):
   premises X_a _|_ X_b | X_cX_d and X_a _|_ X_cX_d | X_b; W from Studeny's Lemma 8:
   H(bW)=H(b), H(cdW)=H(cd) (and so H(SW)=H(S) for S containing b or cd), I(a;bcd|W)=0.
Claim: I(e;a|W)+I(b;c|eW)+I(c;W|ea)+I(d;a|ecW)
       = I(a;cde) + I(b;c|e) - I(a;c|e) - I(a;bcd).
Entropies H(S) are free symbols; only the lemma's relations are used. Standard library only."""
from fractions import Fraction as F

def I(A, B, C=''):
    d = {}
    for S, c in ((A + C, 1), (B + C, 1), (A + B + C, -1), (C, -1)):
        S = ''.join(sorted(set(S)))
        if S:
            d[S] = d.get(S, 0) + c
    return d

def add(*forms, signs=None):
    out = {}
    for f, s in zip(forms, signs or [1] * len(forms)):
        for k, v in f.items():
            out[k] = out.get(k, 0) + s * v
    return {k: v for k, v in out.items() if v}

def reduce_w(form):
    """H(S u W) -> H(S) if S contains b or both c,d (W is a function of b and of cd)."""
    out = {}
    for S, v in form.items():
        if 'W' in S:
            T = S.replace('W', '')
            if 'b' in T or ('c' in T and 'd' in T):
                S = T
        if S:
            out[S] = out.get(S, 0) + v
    return {k: v for k, v in out.items() if v}

lhs = reduce_w(add(I('e', 'a', 'W'), I('b', 'c', 'eW'), I('c', 'W', 'ea'), I('d', 'a', 'ecW')))
# Markov: I(a;bcd|W) = 0  <=>  H(aW) - H(W) = H(abcdW) - H(bcdW) = H(abcd) - H(bcd)  (after reduction)
markov = reduce_w(I('a', 'bcd', 'W'))       # this form equals 0 for the realization
lhs_m = add(lhs, markov, signs=[1, -1])      # subtract 0
rhs = add(I('a', 'cde'), I('b', 'c', 'e'), I('a', 'c', 'e'), I('a', 'bcd'), signs=[1, 1, -1, -1])
diff = add(lhs_m, rhs, signs=[1, -1])
print('LHS (after lemma relations) - RHS =', diff if diff else 0)
print('IDENTITY_OK' if not diff else 'IDENTITY_FAILS')
