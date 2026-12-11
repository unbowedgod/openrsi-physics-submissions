"""Independent PC-430 Round 2 certificate. Run with python -I -B r2_replay.py.

The lattice Jacobian uses real quadratures at each site, followed by a spatial
Fourier transform. No R1 file is imported. All certificate comparisons are exact.
"""

import os
from functools import lru_cache
from itertools import combinations

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

import sympy as s

Q, i = s.Rational, s.I
x, r, t = s.symbols("x r t", real=True)
width = 4
omega, loss = -Q(9, 4), Q(1, 4)
angle = [i**(-j) for j in range(width)]  # exp(i k0 - i pi*y/2), y=j+1
onsite = [-2 * s.re(c) for c in angle]


def clean(z):
    return s.cancel(z).expand(complex=True)


def wave():
    # Shoot from open boundary a_5=0, a_4=1 towards the edge, then normalize.
    values = [0, 0, 0, 1, 0]
    for j in (3, 2, 1):
        values[j-1] = clean((onsite[j]-omega-i*loss)*values[j] - values[j+1])
    a = s.Matrix([clean(v/values[0]) for v in values[:width]])
    chi = clean(omega+i*loss-onsite[0]+a[1])
    return a, chi


a, chi = wave()
v, b = chi.as_real_imag()
power = [clean(z*s.conjugate(z)) for z in a]
coupling = b-i*v


def put(matrix, row, col, coefficient):
    """Insert complex multiplication before Fourier transformation."""
    re, im = coefficient.as_real_imag()
    matrix[2*row, 2*col] += re
    matrix[2*row+1, 2*col] += im
    matrix[2*row, 2*col+1] -= im
    matrix[2*row+1, 2*col+1] += re


def site_matrices(rho, sat):
    mid, forward, back = (s.zeros(12) for _ in range(3))
    for j, phase in enumerate(angle):
        put(mid, j, j, i*omega-loss+(coupling if j == 0 else 0))
        if j:
            put(mid, j, j-1, i)
            put(mid, j-1, j, i)
        put(forward, j, j, i*phase)
        put(back, j, j, i*s.conjugate(phase))
        # h = delta N/N0 for ALL four rows. Unpumped carriers still force light.
        re, im = (coupling*a[j]).as_real_imag()
        mid[2*j, 8+j], mid[2*j+1, 8+j] = re, im
        mid[8+j, 8+j] = -rho-sat*power[j]
    mid[8, 0] = -2*sat
    return mid, forward, back


def bloch(w, rho, sat, full=False):
    mid, forward, back = site_matrices(rho, sat)
    m = (mid+w*forward+s.conjugate(w)*back).applyfunc(s.expand)
    return m if full else m[:9, :9]


def characteristic(matrix, domain):
    dm = matrix.to_DM().convert_to(domain)
    return s.Poly.from_list([domain.to_sympy(c) for c in dm.charpoly()], x, domain=domain)


def phase_quotient(poly, w):
    if w == 1:
        return poly.exquo(s.Poly(x, x, domain=poly.domain))
    return poly


@lru_cache(None)
def pencil(w, protocol):
    # Parameter dependence is confined to one carrier row in the 9x9 matrix.
    def at(rate):
        sat = rate if protocol == "normalized" else 1-rate
        return phase_quotient(characteristic(bloch(w, rate, sat), s.QQ_I), w)
    zero, one = at(0), at(1)
    return zero, one-zero


def axis_parts(poly, offset=0, rotation=1, radical=None):
    curve = rotation * poly.as_expr().subs(x, offset+i*t)
    real, imag = curve.expand(complex=True).as_real_imag()
    domain = s.QQ if radical is None else s.QQ.algebraic_field(radical)
    return s.Poly(real, t, domain=domain), s.Poly(imag, t, domain=domain)


def rate_resultant(w, protocol):
    base, slope = pencil(w, protocol)
    re0, im0 = axis_parts(base)
    re1, im1 = axis_parts(slope)
    f = s.Poly(re0.as_expr()+r*re1.as_expr(), t)
    g = s.Poly(im0.as_expr()+r*im1.as_expr(), t)
    res = s.Poly(f.resultant(g), r, domain=s.QQ)
    assert not res.is_zero
    return res


def check_site_equations():
    # Differentiate the real and imaginary parts of the actual site equations
    # for independent perturbations in each of three adjacent cells.
    sat = s.symbols("S", real=True)
    local, right, left = [s.symbols(f"{tag}:12", real=True) for tag in "uvw"]
    def field(coords, j):
        return a[j]+coords[2*j]+i*coords[2*j+1]
    rhs = [0]*12
    for j in range(width):
        u = field(local, j)
        n = int(j == 0) + local[8+j]
        flux = i**(-(j+1))
        neighbors = flux*i*field(right, j) + s.conjugate(flux)*(-i)*field(left, j)
        if j: neighbors += field(local, j-1)
        if j+1 < width: neighbors += field(local, j+1)
        vel = (i*omega-loss+coupling*n)*u + i*neighbors
        rhs[2*j:2*j+2] = vel.as_real_imag()
        rhs[8+j] = (r+sat)*int(j == 0) - (r+sat*u*s.conjugate(u))*n
    rhs = s.Matrix(rhs)
    origin = dict.fromkeys(local+right+left, 0)
    assert rhs.xreplace(origin).applyfunc(s.expand) == s.zeros(12, 1)
    for coords, matrix in zip((local, right, left), site_matrices(r, sat)):
        assert (rhs.jacobian(coords).xreplace(origin)-matrix).applyfunc(s.expand) == s.zeros(12)
    print("Site ODE: zero residual for all rho,S; all 12 x 36 real derivative entries agree.")


def check_edge():
    assert a[0] == 1 and chi == (150567+196009*i)/s.Integer(618116)
    assert v/(2*b) == Q(150567,392018) and b == loss*sum(power) and v > 0
    assert 1/sum(power) == Q(154529,196009)
    current = sum(2*s.im(phase)*p for phase,p in zip(angle,power))/sum(power)
    assert current == -Q(75664,196009)
    h = s.diag(*onsite)
    for j in range(3): h[j,j+1] = h[j+1,j] = -1
    p = characteristic(h,s.QQ)
    windows = [("-2.46","-2.45"),("-0.57","-0.56"),("0.26","0.27"),("2.75","2.76")]
    for lo,hi in windows:
        assert p.count_roots(Q(lo),Q(hi)) == 1
    assert v*v+b*b < Q("0.41")**2
    assert max((omega-Q(e))**2 for e in windows[0])+loss**2 < Q("0.41")**2
    assert Q(windows[1][0])-Q(windows[0][1]) > 2*Q("0.41")
    # Independently multiply bulk transfer matrices, with cos(k)=c and sin(k)=d.
    c,d = s.symbols("c d", real=True)
    product = s.eye(2)
    for onsite_k in (-2*d,2*c,2*d,-2*c):
        product = s.Matrix([[onsite_k-x,-1],[1,0]]) * product
    delta = x**4-8*x*x+4
    assert s.rem(product.trace()-delta+2*(8*c**4-8*c*c+1), d*d+c*c-1, d) == 0
    lo, hi = map(Q,windows[0])
    for energy in (lo,hi,omega):
        assert delta.subs(x,energy) < -4
    assert lo**2 < 8 and hi**2 > 4  # Delta is decreasing throughout the first window.
    # Half-plane solution and its residual when truncated to one period.
    en = -s.sqrt(6)
    u = s.Matrix([1,s.sqrt(6)-2,5-2*s.sqrt(6),0])
    tail = -u[2]
    cells = [0]+list(u)+[tail*u[0]]
    for j in range(width):
        assert s.simplify((onsite[j]-en)*cells[j+1]-cells[j]-cells[j+2]) == 0
    assert abs(tail) < 1 and abs(tail) < Q("0.102")
    assert Q(windows[1][0])-en > Q("1.87")
    residual = (h-en*s.eye(4))*u
    assert s.simplify(residual.dot(residual)-tail**2) == 0
    assert Q("0.102")**2/Q("1.87")**2 < Q(3,1000)
    print("Wave a =", list(a), "chi =", chi)
    print("N0 =", 2*b, "g_R =", v/(2*b), "power on edge =", 1/sum(power), "current =", current)
    print("Passive strip polynomial =",p.as_expr(),"; truncated half-plane squared overlap > 0.997")


# All interval endpoints in the crossing calculation are exact rationals.
def add(a,b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[1], -a[0]


def mul(a,b):
    products = [v*w for v in a for w in b]
    return min(products), max(products)


def divide(a,b):
    assert b[0]*b[1] > 0
    return mul(a,(1/b[1],1/b[0]))


def enclose(poly, box):
    result = (0,0)
    for c in poly.all_coeffs():
        result = add(mul(result,box),(c,c))
    return result


def crossing_certificate(protocol, rate_box, frequency_box, speed_box):
    rb = tuple(map(Q,rate_box))
    tb = tuple(map(Q,frequency_box))
    for w in (1,i,-1):
        res = rate_resultant(w,protocol)
        roots = res.intervals(eps=Q(1,10**32))
        admitted = []
        for (lo,hi),mult in roots:
            if hi <= 0 or (protocol == "absolute" and lo >= 1): continue
            assert lo > 0 and (protocol != "absolute" or hi < 1)
            admitted.append((lo,hi))
        print(protocol,"w =",w,"resultant degree",res.degree(),
              "real root multiplicities",[m for _,m in roots],"physical rates",len(admitted))
        if w != -1:
            assert not admitted
            continue
        assert len(admitted) == 1
        tight, = admitted
        assert rb[0] < tight[0] <= tight[1] < rb[1]
        factor, = [f for f,m in res.factor_list()[1] if f.count_roots(*rb)]
        factor = factor.clear_denoms(convert=True)[1].primitive()[1]
        if factor.LC() < 0: factor = -factor
        print("  irreducible rate factor, descending integer coefficients =",factor.all_coeffs())
        # At w=-1, Re(P(it))=E(t^2) and Im(P(it))=t O(t^2). At the
        # isolated rate the last subresultant vanishes, the previous is linear.
        base,slope = pencil(w,protocol)
        # RHP counts alone would also permit two positive REAL roots after
        # a collision. Strict positivity on x>0 excludes that loophole.
        if protocol == "normalized":
            assert all(c >= 0 for c in base.all_coeffs()+slope.all_coeffs())
        else:
            assert all(c > 0 for c in base.all_coeffs()+(base+slope).all_coeffs())
        p = s.Poly(base.as_expr()+r*slope.as_expr(),x)
        y = s.symbols("y", real=True)
        even = s.Poly(sum((-1)**j*p.nth(2*j)*y**j for j in range(5)), y)
        odd = s.Poly(sum((-1)**j*p.nth(2*j+1)*y**j for j in range(5)), y)
        seq = even.subresultants(odd)
        def rate_poly(expr): return s.Poly(expr,r,domain=s.QQ)
        def bounds(expr): return enclose(rate_poly(expr),tight)
        assert rate_poly(seq[-1].as_expr()).rem(factor).is_zero
        for coeff in (even.LC(),odd.LC(),even.nth(0),seq[-2].nth(1)):
            lo,hi = bounds(coeff)
            assert lo*hi > 0
        assert seq[-2].degree() == 1
        ybox = divide(neg(bounds(seq[-2].nth(0))),bounds(seq[-2].nth(1)))
        assert tb[0]**2 < ybox[0] <= ybox[1] < tb[1]**2
        # d(lambda)/d(rho) = -P_r/P_lambda. Enclose its real part on the positive root.
        def parts(poly): return [enclose(c,tb) for c in axis_parts(poly)]
        br,bi = parts(slope)
        ar,ai = parts(base.diff())
        dr,di = parts(slope.diff())
        pr,pi = add(ar,mul(tight,dr)),add(ai,mul(tight,di))
        denominator = add(mul(pr,pr),mul(pi,pi))
        assert denominator[0] > 0
        ds = divide(neg(add(mul(br,pr),mul(bi,pi))),denominator)
        assert Q(speed_box[0]) < ds[0] <= ds[1] < Q(speed_box[1])
        print("  rho in",rate_box,"positive frequency in",frequency_box,
              "d Re(lambda)/d rho in",speed_box)


def sign_real(z, radical):
    z = s.expand(z)
    if z.is_Rational: return int(s.sign(z))
    assert radical is not None
    b = z.coeff(radical)
    a = z-b*radical
    assert a.is_Rational and b.is_Rational
    if a*b >= 0: return int(s.sign(a+b))
    return int(s.sign(a)*s.sign(a*a-b*b*radical**2))


def rhp_count(poly, offset=0, radical=None):
    """Argument principle by the signed Euclidean chain on a vertical line.

    C(t)=i^-n P(offset+it)=A+iB has monic A and deg B<n. Variations
    at -infinity minus those at +infinity give lower minus upper roots of C,
    for a coprime A,B. Lower roots map to the right of the vertical line.
    """
    n = poly.degree()
    aa,bb = axis_parts(poly,offset,i**(-n),radical)
    assert aa.degree() == n and aa.LC() == 1
    sequence = []
    while not aa.is_zero:
        leading_sign = sign_real(aa.LC(),radical)
        sequence.append((aa.degree(),leading_sign))
        if bb.is_zero: break
        aa,bb = bb,-aa.rem(bb)
        if not bb.is_zero:
            bb = bb.monic()*sign_real(bb.LC(),radical)
    assert sequence[-1][0] == 0
    def variations(signs):
        return sum(a*b < 0 for a,b in zip(signs,signs[1:]))
    plus = [k for d,k in sequence]
    minus = [k*(-1)**d for d,k in sequence]
    twice = n+variations(minus)-variations(plus)
    assert twice % 2 == 0 and 0 <= twice <= 2*n
    return twice//2


def check_l4_counts():
    for protocol,rate,expected in (("normalized",Q(1,4),[0,0,2]),
                                   ("normalized",Q(1,2),[0,0,0]),
                                   ("absolute",Q(1,2),[0,0,0]),
                                   ("absolute",Q(3,4),[0,0,2])):
        counts = []
        for w in (1,i,-1):
            base,slope = pencil(w,protocol)
            counts.append(rhp_count(base+rate*slope))
        assert counts == expected
        print(protocol,"rho =",rate,"RHP per q=0,pi/2,pi (one block each)",counts)
    for shift,expected in [(Q("-0.005882"),[0,0,2]),(Q("-0.005881"),[0,0,0])]:
        counts = []
        for w in (1,i,-1):
            base,slope = pencil(w,"normalized")
            counts.append(rhp_count(base+slope*Q(1,2),shift))
        assert counts == expected
        print("common point, counts right of",shift,counts)
    # At the vacuum limit of this branch the optical sector at k0+pi already grows.
    optical = bloch(-1,1,0)[:8,:8]
    p = characteristic(optical,s.QQ)
    n = rhp_count(p)
    assert n >= 2
    print("At N=N0 on the pumped row and S=0, vacuum q=pi optical RHP count =",n)


def check_vacuum_onset():
    # n=N_edge/N0=P/(rho*N0) in the vacuum. There is no field-to-carrier
    # coupling at zero physical field, so use the original four optical sites.
    first = (Q("0.931555278928"),Q("0.931555278929"))
    for w in (1,i,-1,-i):
        def optical(density_ratio):
            h = s.diag(*(i*omega-loss+i*(c*w+s.conjugate(c*w)) for c in angle))
            h[0,0] += coupling*density_ratio
            for j in range(3): h[j,j+1] = h[j+1,j] = i
            return characteristic(h,s.QQ_I)
        base,slope = optical(0),optical(1)-optical(0)
        re0,im0 = axis_parts(base)
        re1,im1 = axis_parts(slope)
        res = s.Poly(s.resultant(re0.as_expr()+r*re1.as_expr(),
                                 im0.as_expr()+r*im1.as_expr(),t),r)
        earlier = []
        for (lo,hi),_ in res.intervals(eps=Q(1,10**22)):
            if hi <= 0 or lo >= 1: continue
            assert 0 < lo <= hi < 1
            earlier.append((lo,hi))
        if w == -1:
            (lo,hi), = earlier
            assert first[0] < lo <= hi < first[1]
        else:
            assert not earlier
        for n in (Q("0.93"),Q("0.94")):
            assert rhp_count(base+n*slope) == int(bool(w == -1 and n > first[1]))
    print("L=4 first vacuum instability at P/(rho*N0) in (0.931555278928, 0.931555278929); k0+pi.")


def substituted_det(matrix, columns):
    work = matrix.copy()
    for j, other in columns:
        work[:,j] = other[:,j]
    return s.QQ_I.to_sympy(work.to_DM().convert_to(s.QQ_I).det())


def first_jet(matrix, linear):
    return sum(substituted_det(matrix,[(j,linear)]) for j in range(matrix.cols))


def second_jet(matrix, linear, quadratic):
    # Coefficient of q^2 in det(matrix + linear*q + quadratic*q^2).
    result = first_jet(matrix,quadratic)
    for j,k in combinations(range(matrix.cols),2):
        result += substituted_det(matrix,[(j,linear),(k,linear)])
    return s.expand(result)


def check_longwave_and_noise():
    # D=det(lambda I-M), analytic in (lambda,q). Every Taylor coefficient at
    # fixed lambda(q) is affine in rho,S: only one row contains either.
    cases = [(0,0),(1,0),(0,1)]
    jets = []
    for rho,sat in cases:
        m = bloch(1,rho,sat)
        _,fwd,back = [k[:9,:9] for k in site_matrices(rho,sat)]
        linear_q = -i*(fwd-back)
        quadratic_q = (fwd+back)/2
        p = characteristic(m,s.QQ)
        assert p.nth(0) == 0
        jets.append((p.nth(1), first_jet(-m,linear_q), -m, linear_q, quadratic_q))
    dx,dq = zip(*(j[:2] for j in jets))
    assert dx[0] == dx[1] == dq[0] == dq[1] == 0 and dx[2] > 0
    velocity = -dq[2]/dx[2]
    assert velocity == Q(11336247440,36328825937)*i
    along = [second_jet(z,z1+velocity*s.eye(9),z2) for _,_,z,z1,z2 in jets]
    assert along[0] == 0
    const,ratio = -along[2]/dx[2],-along[1]/dx[2]
    den = 47946188459511783452809166931953
    assert const == Q(16098335951350187232655900661799,den)
    assert ratio == Q(1105058718802458827193749980160,den)
    print("D_lambda(0,0)/S =",dx[2],"analytic phase root simple for every rho,S>0")
    print("lambda'(0) =",velocity,"; [q^2]lambda =",const,"+",ratio,"*rho/S")
    print("M(-q)=conj M(q) in real quadratures: real part remainder O(q^4) at fixed rho,S.")

    common = Q(1,2)
    full = bloch(1,common,common,True)
    g = s.Matrix([c for z in a for c in (i*z).as_real_imag()]+[0]*4)
    assert full*g == s.zeros(12,1) and full.rank() == 11
    ell, = full.T.nullspace()
    ell /= ell.dot(g)
    assert ell[8] == 0 and all(ell[j] > 0 for j in (9,10,11))
    # The first nine adjoint entries obey the exact parameter-independent
    # reduced left equation. Restore off-edge carrier adjoints analytically.
    sat = s.symbols("S",real=True)
    symbolic = bloch(1,r,sat,True)
    left = ell.copy()
    for j in (1,2,3):
        left[8+j] = ell[:8,:].dot(symbolic[:8,8+j])/(r+sat*power[j])
    assert (left.T*symbolic).applyfunc(s.cancel) == s.zeros(1,12)
    assert left.dot(g) == 1
    c = ell[:8,:].dot(ell[:8,:])
    assert c == Q(1850358049671449802770,1319783593960843927969)
    print("full 12x12 common-point phase covector (interleaved Re,Im; then carriers) =",list(ell))
    print("optical squared norm C =",c,"; D_phi/D = C/(4S) =",c/2,"at L=4,S=1/2")


@lru_cache(None)
def common_poly(w,radical):
    domain = s.QQ_I if radical is None else s.QQ.algebraic_field(radical,i)
    return phase_quotient(characteristic(bloch(w,Q(1,2),Q(1,2)),domain),w)


def box_witness(p, radical):
    # Put a rational square strictly inside the reported disk. On each face
    # prove that the appropriate coordinate of P(z)/P'(center) points outward.
    # A homotopy to z-center on the contour then has winding number one.
    c = (3395983-4579930240*i)/s.Integer(10**9)
    half = Q(1,2*10**8)
    assert 2*half**2 < Q(1,10**8)**2 and s.re(c)>Q(1,10**8)
    shifted = p.shift(c)
    # Multiplication by conjugate derivative avoids field division and has
    # strictly positive real derivative in the local coordinate.
    rot = s.conjugate(shifted.nth(1))
    assert rot != 0
    # Bernstein coefficients on each face (affine face parameter in [0,1]).
    # If all have the requested strict sign the entire face does too.
    for step,side,component in ((1,-1,0),(1,1,0),(i,-1,1),(i,1,1)):
        start = half*(side*step-i*step)
        direction = 2*half*i*step
        h = shifted.shift(start)
        coeff = [(rot*h.nth(j)*direction**j).expand(complex=True).as_real_imag()[component]
                 for j in range(h.degree()+1)]
        for k in range(h.degree()+1):
            bernstein = sum(coeff[j]*s.binomial(k,j)/s.binomial(h.degree(),j) for j in range(k+1))
            assert sign_real(bernstein,radical) == side
    print("L=12 q=5pi/6: four Bernstein face signs; one zero in square, center",c,
          "half-side",half,"; exactly one RHP root in entire sector.")


def check_sizes():
    rt2,rt3 = s.sqrt(2),s.sqrt(3)
    cases = {4:[(1,None),(i,None),(-1,None)],
             8:[(1,None),((1+i)*rt2/2,rt2),(i,None),((-1+i)*rt2/2,rt2),(-1,None)],
             12:[(1,None),((rt3+i)/2,rt3),((1+i*rt3)/2,rt3),(i,None),
                 ((-1+i*rt3)/2,rt3),((-rt3+i)/2,rt3),(-1,None)]}
    for length, sectors in cases.items():
        counts = []
        for w,radical in sectors:
            p = common_poly(w,radical)
            counts.append(rhp_count(p,radical=radical))
        expected = [0]*len(sectors)
        if length == 12: expected[5] = 1
        assert counts == expected
        print("L =",length,"RHP counts at q=2*pi*j/L, j=0..L/2:",counts)
        if length == 12:
            box_witness(common_poly(*sectors[5]),rt3)


def check_common_fundamental():
    # For 0<u=tan(q/2)<=1/5, prove Re[D_lambda/D](i sin(q)/3,q)<0.
    # If every zero were in the closed left half-plane, summing the real
    # parts of 1/(i nu-lambda_j) would give a nonnegative answer.
    mid,fwd,back = [z[:9,:9] for z in site_matrices(Q(1,2),Q(1,2))]
    def numerator(u):
        # B=(1+u^2)(i nu I-M); each matrix entry has degree at most 2 in u.
        matrix = (2*i*u*s.eye(9)/3-(1+u*u)*mid
                  -(1+i*u)**2*fwd-(1-i*u)**2*back).applyfunc(s.expand)
        p = characteristic(-matrix,s.QQ_I)  # det(x I+B)
        return s.re(p.nth(1)*s.conjugate(p.nth(0)))
    # det B and the sum of principal 8-row minors have degrees <=18 and <=16.
    # B(-u)=conj B(u), hence the real numerator is a polynomial in u^2 of
    # degree at most 17. Exact Newton interpolation gives the whole polynomial.
    nodes = [j*j for j in range(18)]
    diffs = [numerator(s.Integer(j)) for j in range(18)]
    pol = s.Poly(0,x,domain=s.QQ)
    basis = s.Poly(1,x,domain=s.QQ)
    for k,node in enumerate(nodes):
        pol += basis*diffs[0]
        diffs = [(diffs[j+1]-diffs[j])/(nodes[j+k+1]-nodes[j])
                 for j in range(len(diffs)-1)]
        basis *= s.Poly(x-node,x,domain=s.QQ)
    assert pol.eval(Q(1,25)) == numerator(Q(1,5))
    assert pol.nth(0) == 0
    reduced = pol.exquo(s.Poly(x,x,domain=s.QQ))
    a = Q(1,25)
    signs = []
    for k in range(reduced.degree()+1):
        value = sum(reduced.nth(j)*a**j*s.binomial(k,j)/s.binomial(reduced.degree(),j)
                    for j in range(k+1))
        signs.append(s.sign(value))
    assert all(k == -1 for k in signs)
    assert Q(17,12)**2 > 2  # tan(2 atan(1/5))=5/12>sqrt(2)-1=tan(pi/8).
    print("Common-point log derivative: numerator/u^2 has degree",reduced.degree(),
          "in u^2; Bernstein signs on [0,1/25] =",signs)
    print("At rho=S=1/2 the fundamental grows for every compatible L>=16; first unstable L=12.")


def main():
    if not __debug__: raise RuntimeError("Enable Python assertions.")
    check_site_equations()
    check_edge()
    crossing_certificate("normalized",("0.394181621174","0.394181621175"),
                         ("4.920614126154","4.920614126155"),("-0.05439","-0.05437"))
    crossing_certificate("absolute",("0.618769524604","0.618769524605"),
                         ("4.919065505166","4.919065505167"),("0.04956","0.04959"))
    check_l4_counts()
    check_vacuum_onset()
    check_longwave_and_noise()
    check_sizes()
    check_common_fundamental()
    print("PASS independent PC-430 R2 local replay")


if __name__ == "__main__":
    main()
