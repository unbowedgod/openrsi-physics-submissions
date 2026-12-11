"""Exact local verifier for the two PC-430 parameter paths. Run with Python and SymPy."""

import os
from math import isqrt
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import sympy as sp

I = sp.I
Q = sp.Rational
X, T = sp.symbols("X T", real=True)
W = 4
eye = sp.eye(W)
edge = eye[:, 0]
proj = edge * edge.T
omega, loss = -Q(9, 4), Q(1, 4)


def harper(momentum):
    """Momentum in units of pi/2; rows numbered from one in the Landau gauge."""
    return sp.Matrix(W, W, lambda j, k: (
        (-2, 0, 2, 0)[(momentum - (j + 1)) % 4] if j == k else -int(abs(j - k) == 1)
    ))


h = harper(1)
interior = h[1:, 1:] - (omega + I * loss) * sp.eye(W - 1)
a = sp.Matrix([1]).col_join(interior.inv() * (-h[1:, 0])).applyfunc(sp.expand_complex)
z = sp.expand_complex(omega + I * loss - (h * a)[0])
v, b = map(sp.factor, z.as_real_imag())


def field(momentum):
    return -I * (harper(momentum) - omega * eye + z * proj) - loss * eye


def assemble(top, bottom, rho, sat):
    m = sp.diag(top, bottom, sp.zeros(1))
    m[:W, -1] = (b - I * v) * edge
    m[W:2*W, -1] = (b + I * v) * edge
    m[-1, 0] = m[-1, W] = -sat
    m[-1, -1] = -rho - sat
    return m


def block(q, rho, sat):
    """sat = R |psi_1|^2, rho = gamma_R. Last coordinate is fractional edge density."""
    return assemble(field(1 + q), field(1 - q).conjugate(), rho, sat)


def char(m):
    dm = m.applyfunc(sp.expand).to_DM().convert_to(sp.QQ_I)
    coeff = dm.charpoly_berk()
    return sp.Poly.from_list([sp.QQ_I.to_sympy(c) for c in coeff], X, extension=I)


def real_poly(expr, var):
    return sp.Poly(expr, var, domain=sp.QQ)


def evaluate_interval(poly, box):
    """Horner evaluation with exact rational endpoints."""
    lo = hi = 0
    for coeff in poly.all_coeffs():
        vals = [a * t + coeff for a in (lo, hi) for t in box]
        lo, hi = min(vals), max(vals)
    return lo, hi


def ratio_box(num, den, box):
    u, v0 = evaluate_interval(num, box), evaluate_interval(den, box)
    assert v0[0] > 0
    quotients = [x / y for x in u for y in v0]
    return min(quotients), max(quotients)


def box_in(box, low, high):
    return Q(low) < box[0] <= box[1] < Q(high)


def axis_candidates(a0, slope):
    # P(it,r) = A(it)+r B(it). Im(A conj(B))=0 exhausts the candidates.
    c, d = sp.expand_complex(a0.as_expr().subs(X, I*T)).as_real_imag()
    e, f = sp.expand_complex(slope.as_expr().subs(X, I*T)).as_real_imag()
    c, d, e, f = (real_poly(j, T) for j in (c, d, e, f))
    cross = d*e - c*f
    num, den = -(c*e + d*f), e*e + f*f
    out = []
    for pair, multiplicity in cross.intervals(eps=Q(1, 10**28)):
        # Handle zeros of B separately; a common A,B zero would be permanent.
        if evaluate_interval(den, pair)[0] <= 0:
            assert pair[0] == pair[1] and den.eval(pair[0]) == 0
            assert c.eval(pair[0]) != 0 or d.eval(pair[0]) != 0
            continue
        out.append((pair, ratio_box(num, den, pair), multiplicity))
    return out


def rhp(poly):
    """Exact Routh first-column sign variations, for regular tables."""
    coeff = real_poly(poly.as_expr(), X).all_coeffs()
    if len(coeff) == 1:
        return 0
    top, current = coeff[::2], coeff[1::2]
    current += [0] * (len(top) - len(current))
    first = [top[0], current[0]]
    for _ in range(len(coeff) - 2):
        assert current[0] != 0
        row = [(current[0]*top[j+1] - top[0]*current[j+1]) / current[0]
               for j in range(len(top)-1)] + [0]
        assert row[0] != 0
        # Positive normalization keeps integer size modest and preserves signs.
        row = [sp.cancel(val / abs(row[0])) for val in row]
        first.append(row[0])
        top, current = current, row
    signs = [int(sp.sign(c)) for c in first]
    return sum(a*b < 0 for a, b in zip(signs, signs[1:]))


def drop_phase(p):
    return p.exquo(sp.Poly(X, X, extension=I))


def paths(name, rho):
    return rho if name == "tracking" else 1 - rho


def continuant(top, bottom, rho, sat, domain):
    """Independent determinant via two tridiagonal minors and one carrier row."""
    one = sp.Poly(1, X, domain=domain)

    def minors(matrix):
        tail, nxt = one, one
        for j in reversed(range(W)):
            diag = sp.Poly(X - matrix[j, j], X, domain=domain)
            new = diag * tail
            if j < W - 1:
                new -= matrix[j, j+1] * matrix[j+1, j] * nxt
            tail, nxt = new, tail
        return tail, nxt

    p, pp = minors(top)
    q, qq = minors(bottom)
    return (sp.Poly(X + rho + sat, X, domain=domain)*p*q
            + sat*((b-I*v)*pp*q + (b+I*v)*p*qq))


def certify_wave():
    assert (field(1)*a).applyfunc(sp.simplify) == sp.zeros(W, 1)
    power = sp.simplify((a.conjugate().T*a)[0])
    assert b == loss*power and b > 0
    assert 1/power == Q(154529,196009)
    hp = sp.diag(0,-2,0,2)
    current = sp.factor((a.conjugate().T*hp*a)[0]/power)
    assert current == -Q(75664,196009)
    # The bare strip eigenvalue is isolated continuously along H+t*z*proj.
    passive = sp.Poly.from_list(h.charpoly().all_coeffs(), X, domain=sp.QQ)
    windows = [("-2.46","-2.45"), ("-0.57","-0.56"), ("0.26","0.27"), ("2.75","2.76")]
    for ends in windows:
        assert passive.count_roots(*map(Q, ends)) == 1
    assert v*v+b*b < Q(41,100)**2
    assert max((omega-Q(y))**2 for y in windows[0]) + loss**2 < Q(41,100)**2
    # Flux-quarter bulk trace with c=cos(k), s=sin(k).
    c, s = sp.symbols("c s", real=True)
    transfer = sp.eye(2)
    for onsite in (-2*s, 2*c, 2*s, -2*c):
        transfer = sp.Matrix([[onsite-X,-1],[1,0]])*transfer
    target = X**4-8*X**2+4-2*(8*c**4-8*c*c+1)
    assert sp.rem(transfer.trace()-target, s*s+c*c-1, s) == 0
    assert omega**4-8*omega**2+4 < -4
    print("profile", list(a), "v =", v, "b =", b)
    print("edge power fraction", 1/power, "circulating current per photon", current)


def test_real_space():
    """Direct differentiation in real space by a polynomial directional derivative."""
    rho, sat = Q(1,2), Q(1,2)
    eps = sp.symbols("eps", real=True)
    # Dense perturbation with contributions to each momentum and each transverse row.
    psi = sp.Matrix(4, W, lambda x,y: (2*x-y+1)*(x+y+1)+I*(2*y-x+1)*(1+x*x))
    n = sp.Matrix([1,-2,4,3])
    deriv = sp.zeros(4, W)
    dcarrier = sp.zeros(4,1)
    for x in range(4):
        for j in range(W):
            def amp(x0, row):
                return (I**(x0%4)*(a[row]+eps*psi[x0%4,row])) if 0 <= row < W else 0
            flux = I**(-(j+1))
            hopping = -(amp(x,j+1)+amp(x,j-1)+flux*amp(x+1,j)+sp.conjugate(flux)*amp(x-1,j))
            material = z*(1+eps*n[x]) if j == 0 else 0
            raw = (-I*hopping+(-I*(material-omega)-loss)*amp(x,j)) / I**x
            deriv[x,j] = sp.expand(raw).coeff(eps,1)
        e1 = a[0]+eps*psi[x,0]
        rate = (rho+sat) - (rho+sat*e1*sp.conjugate(e1))*(1+eps*n[x])
        dcarrier[x] = sp.expand(rate).coeff(eps,1)

    def fourier_pair(opt, carrier, q):
        phase = sp.Matrix([[I**(-q*x)/4 for x in range(4)]])
        u = (phase*opt).T
        w = (phase*opt.conjugate()).T
        return u.col_join(w).col_join(phase*carrier)

    for q in range(4):
        left = fourier_pair(deriv,dcarrier,q)
        right = block(q,rho,sat)*fourier_pair(psi,n,q)
        assert (left-right).applyfunc(sp.expand) == sp.zeros(2*W+1,1)
    print("real-space derivative and Fourier blocks agree in all four sectors")


def phase_results():
    rho, sat = Q(1,2), Q(1,2)
    m = block(0,rho,sat).applyfunc(sp.expand)
    phase = (I*a).col_join(-I*a.conjugate()).col_join(sp.zeros(1,1))
    left_space = m.T.nullspace()
    assert len(left_space) == 1
    left = (left_space[0]/left_space[0].dot(phase)).applyfunc(sp.simplify)
    assert (m*phase).applyfunc(sp.expand) == sp.zeros(9,1)
    # Ordinary q derivatives at k0 for the field and conjugate-field blocks.
    hp, hpp = sp.diag(0,-2,0,2), sp.diag(2,0,-2,0)
    d, d2 = sp.diag(-I*hp,-I*hp,0), sp.diag(-I*hpp,I*hpp,0)
    speed = sp.factor(left.dot(d*phase))
    rhs = ((speed*sp.eye(9)-d)*phase).col_join(sp.zeros(1,1))
    # For arbitrary rho and S, divide the carrier row by S. It has zero RHS.
    # Here h = rho/S. Only one entry in the bordered solve varies with h.
    def border(ratio):
        base = block(0,ratio,1).applyfunc(sp.expand)
        assert (left.T*base).applyfunc(sp.expand) == sp.zeros(1,9)
        return base.row_join(phase).col_join(left.T.row_join(sp.zeros(1,1))).applyfunc(sp.expand)
    m0, m1 = border(0), border(1)
    delta = m1-m0
    assert delta[8,8] == -1 and sum(c != 0 for c in delta) == 1
    det0, det1 = [mat.to_DM().convert_to(sp.QQ_I).det() for mat in (m0,m1)]
    assert det0 == det1 and det0 != sp.QQ_I.zero
    sol0 = (m0.inv()*rhs).applyfunc(sp.simplify)
    sol1 = (m1.inv()*rhs).applyfunc(sp.simplify)
    step = sol1-sol0
    # sol0+h*step solves the pencil for every h, with zero Lagrange multiplier.
    assert (m0*step+delta*sol0).applyfunc(sp.expand) == sp.zeros(10,1)
    assert delta*step == sp.zeros(10,1) and sol0[-1] == sol1[-1] == 0
    curv0 = sp.simplify(left.dot(d*sol0[:9,:]+d2*phase/2))
    curv_step = sp.simplify(left.dot(d*step[:9,:]))
    assert speed == Q(11336247440,36328825937)*I
    assert curv0 == Q(16098335951350187232655900661799,47946188459511783452809166931953)
    assert curv_step == Q(1105058718802458827193749980160,47946188459511783452809166931953)
    # Transform the covector back to real optical quadratures (u=x+iy, w=x-iy).
    quadratures = (left[:W,:]+left[W:2*W,:]).col_join(I*(left[:W,:]-left[W:2*W,:]))
    quadratures = quadratures.applyfunc(sp.simplify)
    assert all(c.is_real for c in quadratures) and left[-1] == 0
    norm = quadratures.dot(quadratures)
    assert norm == Q(1850358049671449802770,1319783593960843927969)
    print("phase eigenvalue: q coefficient", speed, "q^2 coefficient", curv0, "+ (rho/S) *", curv_step)
    print("additive optical quadrature phase projection, squared norm", norm)


def finite_size_witness():
    """Taylor/Rouche test at L=12, q=5*pi/6, using rational enclosures of sqrt(3)."""
    root = sp.sqrt(3)
    rate = Q(1,2)
    def generator(q):
        onsite = sp.diag(*[-2*sp.cos(sp.pi/2+q-sp.pi*(j+1)/2) for j in range(W)])
        matrix = onsite + h-sp.diag(*h.diagonal())
        return -I*(matrix-omega*eye+z*proj)-loss*eye
    q = 5*sp.pi/6
    poly = continuant(generator(q),generator(-q).conjugate(),rate,rate,
                      sp.QQ.algebraic_field(root,I))
    radius = Q(1,10**8)
    center = (3395983-4579930240*I)/10**9
    ten = 10**30
    a0 = isqrt(3*ten*ten)
    sqrt_box = Q(a0,ten), Q(a0+1,ten)
    assert sqrt_box[0]**2 < 3 < sqrt_box[1]**2
    def bounds(expr):
        expr = sp.expand(expr)
        const, multiple = expr.coeff(root,0), expr.coeff(root,1)
        assert const.is_Rational and multiple.is_Rational and expr == const+multiple*root
        endpoints = sorted(const+multiple*k for k in sqrt_box)
        low, high = endpoints
        return max(0,low,-high), max(abs(low),abs(high))
    shifted = poly.shift(center)
    linear_lower = 0
    remainder_upper = 0
    for j in range(shifted.degree()+1):
        real, imag = map(bounds, shifted.nth(j).as_real_imag())
        if j == 1:
            linear_lower = radius*max(real[0],imag[0])
        else:
            remainder_upper += radius**j*(real[1]+imag[1])
    assert remainder_upper < linear_lower and sp.re(center) > radius
    print("L=12 q=5*pi/6: one growing root, disk center", center, "radius", radius)
    print("  Taylor remainder / linear lower bound <", Q(1,10))
    assert remainder_upper < linear_lower/10


def run_path(name, rbox, tbox, sample_counts):
    pieces = []
    for q in range(3):
        at_zero = char(block(q, 0, paths(name, 0)))
        at_one = char(block(q, 1, paths(name, 1)))
        for rate, actual in ((0,at_zero),(1,at_one)):
            independent = continuant(field(1+q),field(1-q).conjugate(),rate,paths(name,rate),sp.QQ_I)
            assert actual == independent.set_domain(actual.domain)
        if q in (0,2):
            assert all(c.is_real for c in at_zero.all_coeffs() + at_one.all_coeffs())
        if q == 0:
            at_zero, at_one = map(drop_phase, (at_zero, at_one))
        slope = at_one - at_zero
        # Each parameter-dependent entry is in the last row (affine determinant).
        assert char(block(q, 2, paths(name, 2))) == (
            (at_zero + 2*slope) * (sp.Poly(X, X, extension=I) if q == 0 else 1))
        pieces.append((at_zero, slope))
        hits = []
        for freq, rate, mult in axis_candidates(at_zero, slope):
            if rate[1] <= 0 or (name == "fixed" and rate[0] >= 1):
                continue
            assert rate[0] > 0 and (name != "fixed" or rate[1] < 1)
            hits.append((freq, rate, mult))
        if q != 2:
            assert not hits, (name, q, hits)
        else:
            assert len(hits) == 2
            for sign, (freq, rate, mult) in zip((-1, 1), hits):
                assert mult == 1
                assert box_in(rate, *rbox), (name, float(rate[0]), float(rate[1]))
                abs_freq = freq if sign == 1 else (-freq[1], -freq[0])
                assert box_in(abs_freq, *tbox), (name, float(abs_freq[0]), float(abs_freq[1]))
        print(f"  q={q}*pi/2: {len(hits)} admissible axis frequencies")
    for rate, expected in sample_counts:
        counts = []
        for q, (base, slope) in enumerate(pieces):
            p = base + slope*rate
            if q == 1:
                p *= sp.Poly(sp.conjugate(p.as_expr()), X, extension=I)
            counts.append(rhp(p))
        assert counts == expected, (rate, counts)
        print(f"  rho={rate}: right-half-plane counts (0, paired +/-pi/2, pi) = {counts}")
    print(f"  critical rho in {rbox}, abs frequency in {tbox}")


def run():
    if not __debug__:
        raise RuntimeError("Exact checks require Python assertions to be enabled.")
    certify_wave()
    test_real_space()
    print("tracking pump: sat=rho")
    run_path("tracking", ("0.394181621174", "0.394181621175"), ("4.920614126154", "4.920614126155"),
             [(Q(1,4), [0,0,2]), (Q(1,2), [0,0,0])])
    print("fixed pump: sat=1-rho")
    run_path("fixed", ("0.618769524604", "0.618769524605"), ("4.919065505166", "4.919065505167"),
             [(Q(1,2), [0,0,0]), (Q(3,4), [0,0,2])])
    phase_results()
    finite_size_witness()
    print("PASS local finite-cylinder certificate")


if __name__ == "__main__":
    run()
