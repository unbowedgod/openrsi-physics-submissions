"""Assemble the computer-assisted KAM proof for Moth I from the rigorous segment data.

Inputs: moth1_setup.json (exact energy E and section centres z_i), point images P_i(z_i) (pts_*.json),
3-jets of P_i over X_i = z_i + [-eps,eps]^4 (jets_*.json). All numbers are Arb balls; every step below is
ball arithmetic, so the printed enclosures are rigorous given the segment data.

Steps:
 1. Krawczyk test for the 64-dim parallel-shooting system F_i(Z) = P_i(z_i) - z_{i+1} (cyclic).
 2. 3-jet of the full-period return map T = T_16 o ... o T_1 at z_1* (deviation coordinates), by exact
    composition of the midpoint jets plus a telescoping error bound (no products of interval factors).
 3. Linear stability: palindromic characteristic polynomial, mu = lambda + 1/lambda.
 4. Nonresonance k1 nu1 + k2 nu2 not in Z for 0 < |k1|+|k2| <= 4.
 5. Birkhoff normal form to order 3 in an eigenbasis; twist matrix and its determinant.
"""
import sys, json, glob, itertools
sys.path.insert(0, '.')
from flint import arb, acb, arb_mat, acb_mat, ctx
import kam3b as K
from common import de, ser, setup

ctx.prec = int(sys.argv[1]) if len(sys.argv) > 1 else 192
JS = K.JetSpace(4, 3)
M = JS.M
LIN = [JS.idx[tuple(1 if t == b else 0 for t in range(4))] for b in range(4)]
report = {}


def covers(start, centre, e_exp):
    """At 2048 bits (exact for the stored dyadics): every start ball contains centre (+ [-2^e_exp, 2^e_exp])."""
    p0 = ctx.prec
    ctx.prec = 2048
    try:
        ok = True
        for a, c in zip(start, centre):
            b = arb(int(a[0])) * arb(2) ** int(a[1]) + arb(0, arb(int(a[2])) * arb(2) ** int(a[3]))
            x = arb(int(c[0])) * arb(2) ** int(c[1])
            assert int(c[2]) == 0, 'centres must be exact dyadics'
            if e_exp is not None:
                x = arb(x, arb(2) ** e_exp)
            ok = ok and b.contains(x)
        return ok
    finally:
        ctx.prec = p0



def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------ load data
E, centers, setupd = setup()
pts, jets = {}, {}
for f in sorted(glob.glob('pts_*.json')):
    pts.update(json.load(open(f)))
eps_set = set()
for f in sorted(glob.glob('jets_*.json')):
    d = json.load(open(f))
    assert covers([d['E']], [setupd['E']], None), 'jet file %s: energy ball does not contain E' % f
    eps_set.add(d['eps_exp'])
    jets.update(d['segments'])
assert len(eps_set) == 1, 'jet files use different box sizes'
eps_exp = eps_set.pop()
n = 16
assert all(str(i) in pts and str(i) in jets for i in range(n)), 'missing segment data'
eps = arb(2) ** eps_exp



# chart consistency and syzygy word
word = ''
T_period = arb(0)
for i in range(n):
    s = jets[str(i)]
    nxt = centers[(i + 1) % n]
    assert s['mid'] == centers[i][1] and s['sgn'] == centers[i][2]
    assert covers(s['start'], setupd['centers'][i]['z'], None), 'jet run %d not started at z_%d' % (i, i)  # box = start + eps (section_jets)
    assert covers(pts[str(i)]['start'], setupd['centers'][i]['z'], None), 'point run %d not started at z_%d' % (i, i)
    assert covers([pts[str(i)]['E']], [setupd['E']], None), 'point run %d: energy ball does not contain E' % i
    assert s['end_letter'] == nxt[1] and s['end_dir'] == nxt[2], 'segment end chart != next start chart'
    assert pts[str(i)]['letter'] == nxt[1] and pts[str(i)]['dir'] == nxt[2]
    word += centers[i][1]
    T_period += de(s['jet_time'])
log('syzygy word', word, 'period enclosure (over X)', T_period.str(20))
report['word'] = word

# ------------------------------------------------------------------ 1. Krawczyk
N4 = 4 * n
Zc = [x for i in range(n) for x in centers[i][0]]
Fz = []
for i in range(n):
    img = [de(a) for a in pts[str(i)]['image']]
    for k in range(4):
        Fz.append(img[k] - centers[(i + 1) % n][0][k])
DF = arb_mat(N4, N4)
for i in range(n):
    J = [[de(c) for c in comp] for comp in jets[str(i)]['jets']]
    for a in range(4):
        for b in range(4):
            DF[4 * i + a, 4 * i + b] = J[a][LIN[b]]
        DF[4 * i + a, 4 * ((i + 1) % n) + a] = arb(-1)
mid = arb_mat(N4, N4)
for r in range(N4):
    for c in range(N4):
        mid[r, c] = DF[r, c].mid()
Cinv = mid.inv()
C = arb_mat(N4, N4)
for r in range(N4):
    for c in range(N4):
        C[r, c] = Cinv[r, c].mid()
Fv = arb_mat(N4, 1, Fz)
Xd = arb_mat(N4, 1, [arb(0, eps) for _ in range(N4)])
Kd = -(C * Fv) + (arb_mat(N4, N4, [arb(int(r == c)) for r in range(N4) for c in range(N4)]) - C * DF) * Xd    # K(X) - Zc
ok = all(Xd[r, 0].contains_interior(Kd[r, 0]) for r in range(N4))
kr = max(float(abs(Kd[r, 0]).upper()) for r in range(N4))
log('Krawczyk: |K(X)-Zc| <= %.3e, eps = %.3e, inclusion in int X: %s' % (kr, float(eps), ok))
log('  max |F(Zc)| = %.3e' % max(float(abs(x).upper()) for x in Fz))
report['krawczyk'] = dict(ok=ok, K_minus_center=kr, eps=float(eps), maxF=max(float(abs(x).upper()) for x in Fz))
assert ok, 'Krawczyk failed'
X1 = [centers[0][0][k] + Kd[k, 0] for k in range(4)]   # refined enclosure of z_1*
report['fixed_point'] = [x.str(40) for x in X1]
log('fixed point z1* in', [x.str(30) for x in X1])


# ------------------------------------------------------------------ 2. composition
def segjets(i):
    """T_i (deviation coordinates, no constant): midpoint polynomial and error polynomial."""
    J = [[de(c) for c in comp] for comp in jets[str(i)]['jets']]
    That = [[arb(0)] + [J[a][k].mid() for k in range(1, M)] for a in range(4)]
    Err = [[arb(0)] + [arb(0, J[a][k].rad()) for k in range(1, M)] for a in range(4)]
    return That, Err


def monomials_of(S):
    """S: 4 jets without constant term; returns list P with P[k] = S^mons[k] (P[0] = 1)."""
    one = [S[0][0] * 0 + 1] + [S[0][0] * 0] * (M - 1)
    P = [None] * M
    P[0] = one
    for k in range(1, M):
        m = JS.mons[k]
        j = next(t for t in range(4) if m[t] > 0)
        prev = list(m); prev[j] -= 1
        P[k] = JS.mul(P[JS.idx[tuple(prev)]], S[j])
    return P


def compose(T, S):
    """T o S truncated at degree 3 (T, S: 4 jets, constant terms of S zero, T's constant used)."""
    P = monomials_of(S)
    out = []
    for a in range(4):
        acc = [x * 0 for x in P[0]]
        for k in range(M):
            c = T[a][k]
            if k == 0:
                acc[0] = acc[0] + c
                continue
            acc = [x + c * y for x, y in zip(acc, P[k])]
        out.append(acc)
    return out


def diff(L, A, Ee):
    """L(A + Ee) - L(A) for polynomial map L (no constant), every term containing at least one Ee factor."""
    out = [[A[0][0] * 0] * M for _ in range(4)]
    for k in range(1, M):
        m = JS.mons[k]
        fac = [j for j in range(4) for _ in range(m[j])]
        tot = None
        for mask in range(1, 2 ** len(fac)):
            prod = None
            for t, j in enumerate(fac):
                f = Ee[j] if (mask >> t) & 1 else A[j]
                prod = f if prod is None else JS.mul(prod, f)
            tot = prod if tot is None else JS.add(tot, prod)
        for a in range(4):
            c = L[a][k]
            out[a] = [x + c * y for x, y in zip(out[a], tot)]
    return out


ident = [[arb(0)] * M for _ in range(4)]
for a in range(4):
    ident[a][LIN[a]] = arb(1)
zero_map = [[arb(0)] * M for _ in range(4)]

TH, ER = zip(*[segjets(i) for i in range(n)])
# point composites R_hat_i (i = 0..n) and backward L_hat_i
Rh = [ident]
for i in range(n):
    Rh.append(compose(TH[i], Rh[i]))
Lh = [None] * n
acc = ident
for i in range(n - 1, -1, -1):
    Lh[i] = acc                      # T_hat_{n-1} o ... o T_hat_{i+1}
    acc = compose(acc, TH[i])
Err = [zero_map]
for i in range(n):
    Rball = [JS.add(Rh[i][a], Err[i][a]) for a in range(4)]
    e1 = diff(TH[i], Rh[i], Err[i])
    e2 = compose(ER[i], Rball)
    Err.append([JS.add(e1[a], e2[a]) for a in range(4)])
total = [list(x) for x in Rh[n]]
for i in range(n):
    Rball = [JS.add(Rh[i][a], Err[i][a]) for a in range(4)]
    A_i = compose(TH[i], Rball)
    E_i = compose(ER[i], Rball)
    D_i = diff(Lh[i], A_i, E_i)
    total = [JS.add(total[a], D_i[a]) for a in range(4)]
T = total
for deg in (1, 2, 3):
    ks = [k for k in range(M) if JS.deg[k] == deg]
    log('composite jet degree %d: max|c| %.3e  max rad %.3e   (crude chain err rad %.3e)' % (
        deg, max(float(abs(T[a][k].mid())) for a in range(4) for k in ks),
        max(float(T[a][k].rad()) for a in range(4) for k in ks),
        max(float(abs(Err[n][a][k]).upper()) for a in range(4) for k in ks)))
report['jet_radius'] = {str(d): max(float(T[a][k].rad()) for a in range(4) for k in range(M) if JS.deg[k] == d)
                        for d in (1, 2, 3)}

# ------------------------------------------------------------------ 3. linear stability
A = arb_mat(4, 4, [T[a][LIN[b]] for a in range(4) for b in range(4)])
log('DP =')
for a in range(4):
    log('  ', [A[a, b].str(15) for b in range(4)])
Jm = arb_mat([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
sd = A.transpose() * Jm * A - Jm
log('symplectic defect (should contain 0): max |.| <= %.2e, all contain 0: %s' % (
    max(float(abs(sd[r, c]).upper()) for r in range(4) for c in range(4)),
    all(sd[r, c].contains(0) for r in range(4) for c in range(4))))
tr = sum((A[i, i] for i in range(4)), arb(0))
s2 = sum((A[i, i] * A[j, j] - A[i, j] * A[j, i] for i in range(4) for j in range(i + 1, 4)), arb(0))
disc = tr * tr - 4 * (s2 - 2)
assert disc > 0, 'discriminant not positive'
mu1 = (tr - disc.sqrt()) / 2
mu2 = (tr + disc.sqrt()) / 2
ell = (mu1 > -2) and (mu1 < 2) and (mu2 > -2) and (mu2 < 2) and (mu2 - mu1 > 0)
log('trace', tr.str(20), ' s2', s2.str(20))
log('mu1', mu1.str(20), ' mu2', mu2.str(20), ' two distinct elliptic pairs:', ell)
assert ell
th1 = (mu1 / 2).acos(); th2 = (mu2 / 2).acos()
nu1 = th1 / (2 * arb.pi()); nu2 = th2 / (2 * arb.pi())
log('nu1', nu1.str(20), ' nu2', nu2.str(20))
report['linear'] = dict(trace=tr.str(25), s2=s2.str(25), mu1=mu1.str(25), mu2=mu2.str(25), nu1=nu1.str(25),
                        nu2=nu2.str(25), elliptic=ell)

# ------------------------------------------------------------------ 4. nonresonance
worst = None
for k1 in range(-4, 5):
    for k2 in range(-4, 5):
        if (k1, k2) == (0, 0) or abs(k1) + abs(k2) > 4:
            continue
        f = k1 * nu1 + k2 * nu2
        assert not f.contains_integer(), 'possible resonance %s' % ((k1, k2),)
        dist = min(abs(f - f.mid().floor()), abs(f - f.mid().floor() - 1))
        if worst is None or float(dist.lower()) < worst[0]:
            worst = (float(dist.lower()), k1, k2)
log('nonresonant to order 4; min distance to Z: %.6f at k=(%d,%d)' % worst)
report['nonresonance'] = dict(order=4, min_dist=worst[0], at=[worst[1], worst[2]])

# ------------------------------------------------------------------ 5. Birkhoff normal form
I4 = acb_mat(4, 4, [acb(int(r == c)) for r in range(4) for c in range(4)])
lam1 = (mu1 + acb(0, 1) * (4 - mu1 * mu1).sqrt()) / 2
lam2 = (mu2 + acb(0, 1) * (4 - mu2 * mu2).sqrt()) / 2
Ac = acb_mat(4, 4, [acb(A[a, b]) for a in range(4) for b in range(4)])


def adj_col(Mx):
    """Column of the adjugate with largest midpoint norm (an eigenvector when Mx is singular of rank 3)."""
    best = None
    for col in range(4):
        v = []
        for row in range(4):
            # adj[row, col] = (-1)^(row+col) * minor(col, row)
            rows = [r for r in range(4) if r != col]
            cols = [c for c in range(4) if c != row]
            m3 = acb_mat(3, 3, [Mx[r, c] for r in rows for c in cols])
            v.append(m3.det() * (-1) ** (row + col))
        nrm = sum(float(abs(x.mid())) for x in v)
        if best is None or nrm > best[0]:
            best = (nrm, v)
    return best[1]


v1 = adj_col(Ac - lam1 * I4)
v2 = adj_col(Ac - lam2 * I4)
cols = [v1, v2, [x.conjugate() for x in v1], [x.conjugate() for x in v2]]
Cm = acb_mat(4, 4, [cols[c][r] for r in range(4) for c in range(4)])
Ci = Cm.inv()
lams = [lam1, lam2, lam1.conjugate(), lam2.conjugate()]
# G(w) = Ci T(C w)
z0 = acb(0)
lin_w = [[z0] * M for _ in range(4)]
for a in range(4):
    lin_w[a] = [z0] + [z0] * (M - 1)
    for b in range(4):
        lin_w[a][LIN[b]] = Cm[a, b]
Tc = [[acb(x) for x in comp] for comp in T]
TCw = compose(Tc, lin_w)
G = [[sum((Ci[a, b] * TCw[b][k] for b in range(4)), acb(0)) for k in range(M)] for a in range(4)]
offd = max(float(abs(G[a][LIN[b]]).upper()) for a in range(4) for b in range(4) if a != b)
log('eigenbasis: max |off-diagonal linear| <= %.2e (true value 0)' % offd)
for a in range(4):
    assert G[a][LIN[a]].overlaps(lams[a]), 'diagonal entry does not match eigenvalue'


def lampow(m):
    r = acb(1)
    for t in range(4):
        r = r * lams[t] ** m[t]
    return r


# exact linear part = diag(lams); quadratic normalisation h2
Gx = [[z0] * M for _ in range(4)]
h2 = [[z0] * M for _ in range(4)]
for a in range(4):
    for k in range(1, M):
        if JS.deg[k] == 1:
            Gx[a][k] = lams[a] if k == LIN[a] else z0
        else:
            Gx[a][k] = G[a][k]
        if JS.deg[k] == 2:
            den = lampow(JS.mons[k]) - lams[a]
            assert not den.contains(0), 'order-2 resonance'
            h2[a][k] = G[a][k] / den
phi = [[(1 if k == LIN[a] else 0) * acb(1) + h2[a][k] for k in range(M)] for a in range(4)]
idc = [[acb(1) if k == LIN[a] else z0 for k in range(M)] for a in range(4)]
psi = [list(r) for r in idc]
for _ in range(3):
    hp = compose(h2, psi)
    psi = [[idc[a][k] - hp[a][k] for k in range(M)] for a in range(4)]
Gt = compose(psi, compose(Gx, phi))
q2max = max(float(abs(Gt[a][k]).upper()) for a in range(4) for k in range(M) if JS.deg[k] == 2)
log('after quadratic normalisation: max |quadratic coeff| <= %.2e (true value 0)' % q2max)
res = {(0, 0): (2, 0, 1, 0), (0, 1): (1, 1, 0, 1), (1, 0): (1, 1, 1, 0), (1, 1): (0, 2, 0, 1)}
d = {}
for (j, l), mon in res.items():
    c = Gt[j][JS.idx[mon]]
    d[(j, l)] = c / lams[j]
    log('c%d%d = %s   d%d%d = c/lambda = %s' % (j + 1, l + 1, c.str(12), j + 1, l + 1, d[(j, l)].str(12)))
realparts0 = all(d[k].real.contains(0) for k in d)
log('Re d_jl contain 0 (consistency with symplecticity):', realparts0)
tau = {k: d[k].imag for k in d}
det = tau[(0, 0)] * tau[(1, 1)] - tau[(0, 1)] * tau[(1, 0)]
log('twist matrix Im(d) =', [[tau[(0, 0)].str(10), tau[(0, 1)].str(10)], [tau[(1, 0)].str(10), tau[(1, 1)].str(10)]])
log('det = %s   nonzero: %s' % (det.str(15), not det.contains(0)))
# eigenvector-scaling invariant form: tau_jl / kappa_l, kappa_l = Im(v_l^T J conj(v_l))
Jc = acb_mat(4, 4, [acb(Jm[r, c]) for r in range(4) for c in range(4)])
kap = []
for v in (v1, v2):
    vc = acb_mat(4, 1, v)
    kap.append((vc.transpose() * Jc * acb_mat(4, 1, [x.conjugate() for x in v]))[0, 0].imag)
taun = {(j, l): tau[(j, l)] / kap[l] for (j, l) in tau}
detn = taun[(0, 0)] * taun[(1, 1)] - taun[(0, 1)] * taun[(1, 0)]
log('normalised twist tau_jl/kappa_l =', [[taun[(0, 0)].str(12), taun[(0, 1)].str(12)],
                                          [taun[(1, 0)].str(12), taun[(1, 1)].str(12)]])
symok = (taun[(0, 1)] - taun[(1, 0)]).contains(0)
log('normalised twist symmetric (tau12/k2 - tau21/k1 contains 0): %s, difference %s' % (symok, (taun[(0, 1)] - taun[(1, 0)]).str(5)))
log('normalised det = %s  (Krein signs %s)' % (detn.str(15), [('+' if k > 0 else '-' if k < 0 else '?') for k in kap]))
report['bnf'] = dict(d={'%d%d' % (j + 1, l + 1): d[(j, l)].str(15) for (j, l) in d}, re_contains_0=realparts0,
                     det=det.str(20), det_nonzero=not det.contains(0), offdiag=offd, quad_after=q2max,
                     tau_normalised={'%d%d' % (j + 1, l + 1): taun[(j, l)].str(15) for (j, l) in taun},
                     det_normalised=detn.str(20), normalised_symmetric=symok)
report['KAM'] = bool(ok and ell and not det.contains(0))
log('KAM criterion satisfied:', report['KAM'])
json.dump(report, open('proof_report.json', 'w'), indent=1)
