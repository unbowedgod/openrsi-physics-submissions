# Symbolic (not sampled) checks of the inputs of Lemma 2.4 (proof.md Sec. 2.4), written by the second referee
# (referee_report2.md) with its own code; it does not import the package. Needs only sympy (1.14.0).
# Part (1): geometry on the WHOLE locus, parameters (p3,p5,p6) kept symbolic (closes lemma_check.py (1), which samples
#           exact points), plus an independent check of lemma_check.py (3).
# Part (2): Schouten annihilation and R U_T = U_T with generic symbolic spinors (closes lemma_check.py (2)).
# Run: python lemma_check_symbolic.py   (about 1.5 min on 1 core)
import itertools, sympy as sp

ALL_OK = True

# ---------------------------------------------------------------------------------------------------------------
# Part (1). Chart = 2610.02124 App. B eq:ambient (8 coords), locus = eq:collision-chart.
print('(1) local geometry on the whole locus (symbolic) and s_T | PP(U_T)')
X = sp.symbols('x1:9')            # xi_1..xi_8 of the paper
x1,x2,x3,x4,x5,x6,x7,x8 = X
lam = {1:(1,0),2:(0,1),3:(1,x1),4:(1,x2),5:(1,x3),6:(1,x4)}
lt = {3:(1,0),4:(0,1),5:(x5,x6),6:(x7,x8)}
lt[1] = tuple(-sum(lt[i][a] for i in (3,4,5,6)) for a in (0,1))
lt[2] = tuple(-sum(X[i-3]*lt[i][a] for i in (3,4,5,6)) for a in (0,1))
ang = lambda i,j: lam[i][0]*lam[j][1]-lam[i][1]*lam[j][0]
sq  = lambda i,j: lt[i][0]*lt[j][1]-lt[i][1]*lt[j][0]
s2 = lambda i,j: sp.expand(ang(i,j)*sq(i,j))
s3 = lambda T: sp.expand(s2(T[0],T[1])+s2(T[0],T[2])+s2(T[1],T[2]))
# momentum conservation sanity (chart is momentum conserving)
mom = [sp.expand(sum(lam[i][a]*lt[i][b] for i in range(1,7))) for a in (0,1) for b in (0,1)]
ok = all(m == 0 for m in mom); ALL_OK &= ok
print('momentum conservation identically:', ok)
p3,p5,p6 = sp.symbols('p3 p5 p6')
loc = {x1: p3*(p6-p5), x2: p3*(p6-p5)*p6/(1+p5), x3: p3, x4: p3*(p6-p5), x5: p5, x6: p6, x7: 1, x8: 0}
CH = [(1,2,3),(2,3,4),(3,4,5),(1,3,4),(1,3,5),(1,4,6)]
ok = all(sp.cancel(s3(T).subs(loc)) == 0 for T in CH); ALL_OK &= ok
print('six s_T vanish on whole locus:', ok)
print('s36 on locus:', sp.cancel(s2(3,6).subs(loc)), '; <36>,[36]:', sp.cancel(ang(3,6).subs(loc)), sp.cancel(sq(3,6).subs(loc)))
G = sp.Matrix([[sp.cancel(sp.diff(s3(T), v).subs(loc)) for v in X] for T in CH])
pair_ok = {}
for i,j in itertools.combinations(range(6),2):
    minors = [sp.cancel(G[i,a]*G[j,b]-G[i,b]*G[j,a]) for a,b in itertools.combinations(range(8),2)]
    pair_ok[(CH[i],CH[j])] = any(m != 0 for m in minors)
ok = all(pair_ok.values()); ALL_OK &= ok
print('pairwise gradients independent as rational functions on the locus (generic P):', ok)
rk = G.rank(simplify=True); ALL_OK &= (rk == 5)
print('generic rank of the six gradients:', rk)
# which of the other invariants vanish identically on the locus
others2 = {(i,j): sp.factor(sp.cancel(s2(i,j).subs(loc))) for i,j in itertools.combinations(range(1,7),2)}
z2 = [k for k,v in others2.items() if v == 0]; ALL_OK &= (z2 == [(3,6)])
print('two-particle invariants identically zero on locus:', z2)
allT = [T for T in itertools.combinations(range(1,7),3) if 1 in T]
z3 = [T for T in allT if sp.cancel(s3(T).subs(loc)) == 0]
# (1,2,6) and (1,5,6) are the complements of 345 and 234, so these are exactly the six channels
ALL_OK &= (z3 == [(1,2,3),(1,2,6),(1,3,4),(1,3,5),(1,4,6),(1,5,6)])
print('three-particle (1xx reps) identically zero on locus:', z3)
# PP(U_T) via the closed-form projection identity of 2610.02124 Sec. 2.3 (independent implementation)
def lin_coeffs(T, br):
    a,b,c = T; w = {i:0 for i in range(1,7)}
    w[c] += br(a,b); w[a] += br(b,c); w[b] += br(c,a); return w
def Gam(trip, br, om):  # <ij> om_k - <ik> om_j + <jk> om_i   (br = ang for unhatted, sq for hatted)
    i,j,k = trip; return br(i,j)*om[k] - br(i,k)*om[j] + br(j,k)*om[i]
for T in CH:
    w = lin_coeffs(T, sq)   # hat-Gamma_T(eta) has square-bracket coefficients
    v = lin_coeffs(T, ang)  # Gamma_T(hat eta) has angle-bracket coefficients
    phi  = Gam((1,2,3),ang,w)*Gam((1,4,6),ang,w)*Gam((1,3,6),sq,v)*Gam((1,2,4),sq,v)
    phib = Gam((4,5,6),ang,w)*Gam((2,3,5),ang,w)*Gam((2,4,5),sq,v)*Gam((3,5,6),sq,v)
    PP = sp.expand(phib - phi); sT = s3(T)
    r1 = sp.reduced(PP, [sT], *X, order='grevlex')[1]; r1 = sp.Poly(r1, *X)
    # second, different test: s_T is linear in some chart coordinate; substitute its root
    var = next(z for z in X if sp.degree(sT, z) == 1)
    root = sp.solve(sT, var)[0]
    r2 = sp.cancel(PP.subs(var, root))
    irr = len(sp.factor_list(sT)[1]) == 1 and sp.factor_list(sT)[1][0][1] == 1
    ALL_OK &= bool(r1.is_zero and r2 == 0 and irr)
    print(f'T {T}: rem(PP, s_T) grevlex = 0: {r1.is_zero}; PP|_(s_T=0 via {var}) = 0: {r2 == 0}; s_T irreducible: {irr}')

# ---------------------------------------------------------------------------------------------------------------
# Part (2). Schouten annihilation and R U_T = U_T with generic symbolic spinors.
print('(2) R-invariance and supersymmetry of U_T, generic symbolic spinors')
L = {i: sp.symbols(f'l{i}_0 l{i}_1') for i in range(1,7)}; Lt = {i: sp.symbols(f'm{i}_0 m{i}_1') for i in range(1,7)}
ang = lambda i,j: L[i][0]*L[j][1]-L[i][1]*L[j][0]; sq = lambda i,j: Lt[i][0]*Lt[j][1]-Lt[i][1]*Lt[j][0]
def sgn(p):
    s=1
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if p[i]>p[j]: s=-s
    return s
def mul(A,B):
    o={}
    for ma,ca in A.items():
        for mb,cb in B.items():
            if set(ma)&set(mb): continue
            seq=ma+mb; idx=sorted(range(len(seq)),key=lambda k:seq[k]); key=tuple(seq[k] for k in idx)
            o[key]=sp.expand(o.get(key,0)+sgn(idx)*ca*cb)
    return {k:v for k,v in o.items() if v!=0}
def act_R(A):  # eta^1 -> -eta^1 ; hat-eta_1' <-> hat-eta_2'
    o={}
    for m,c in A.items():
        sign=1; new=[]
        for g in m:
            if g[0]=='e' and g[1]==1: sign=-sign; new.append(g)
            elif g[0]=='h': new.append(('h',3-g[1],g[2]))
            else: new.append(g)
        idx=sorted(range(len(new)),key=lambda k:new[k]); key=tuple(new[k] for k in idx)
        o[key]=sp.expand(o.get(key,0)+sign*sgn(idx)*c)
    return {k:v for k,v in o.items() if v!=0}
ok=True
for T in [(1,2,3),(2,3,4),(3,4,5),(1,3,4),(1,3,5),(1,4,6)]:
    a,b,c=T
    Gh=lambda I:{(('e',I,c),):sq(a,b),(('e',I,a),):sq(b,c),(('e',I,b),):sq(c,a)}
    Gm=lambda I:{(('h',I,c),):ang(a,b),(('h',I,a),):ang(b,c),(('h',I,b),):ang(c,a)}
    U=mul(mul(mul(Gh(1),Gh(2)),Gm(1)),Gm(2))
    rinv = all(sp.expand(act_R(U).get(k,0)-U.get(k,0))==0 for k in set(U)|set(act_R(U)))
    schout = all(sp.expand(sq(a,b)*Lt[c][al]+sq(b,c)*Lt[a][al]+sq(c,a)*Lt[b][al])==0 and
                 sp.expand(ang(a,b)*L[c][al]+ang(b,c)*L[a][al]+ang(c,a)*L[b][al])==0 for al in (0,1))
    print(T,'R U_T = U_T symbolically:',rinv,'| Schouten (Qbar Gammahat = hatQbar Gamma = 0) symbolically:',schout, '| monomials', len(U))
    ok &= rinv and schout
ALL_OK &= ok
print('SYMBOLIC (ii):','PASS' if ok else 'FAIL')

print('SYMBOLIC LEMMA CHECKS PASS' if ALL_OK else 'SYMBOLIC LEMMA CHECKS FAIL')
