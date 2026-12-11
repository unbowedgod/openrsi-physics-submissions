"""Independent PC-430 Round 3 certificate. Run with python -I -B r3_verify.py.

Construction inputs: site equations, width, flux, carrier coupling convention,
lasing momentum and frequency, photon loss. No earlier round or data file is read.
"""

import os
import sys
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial, isqrt

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"
if os.name == "nt":
    import ctypes
    from ctypes import wintypes
    kernel = ctypes.windll.kernel32
    kernel.GetCurrentProcess.restype = wintypes.HANDLE
    kernel.GetProcessAffinityMask.argtypes = (wintypes.HANDLE, ctypes.POINTER(ctypes.c_size_t),
                                              ctypes.POINTER(ctypes.c_size_t))
    kernel.SetProcessAffinityMask.argtypes = (wintypes.HANDLE, ctypes.c_size_t)
    current, system = ctypes.c_size_t(), ctypes.c_size_t()
    handle = kernel.GetCurrentProcess()
    if not kernel.GetProcessAffinityMask(handle, ctypes.byref(current), ctypes.byref(system)):
        raise OSError("GetProcessAffinityMask failed")
    if not kernel.SetProcessAffinityMask(handle, ctypes.c_size_t(current.value & -current.value)):
        raise OSError("SetProcessAffinityMask failed")
elif hasattr(os, "sched_setaffinity"):
    os.sched_setaffinity(0, {min(os.sched_getaffinity(0))})
if not __debug__:
    raise RuntimeError("Assertions must be enabled")

import sympy as sp

Q, I = sp.Rational, sp.I
z, c, s, t, r = sp.symbols("z c s t r", real=True)
W, width = -Q(9, 4), 4
loss = Q(1, 4)  # photon amplitude loss
H0 = sp.diag(-2, 0, 2, 0)
for j in range(3):
    H0[j+1, j] = H0[j, j+1] = -1
eye4 = sp.eye(4)
edge = eye4[:, 0]
projector = edge * edge.T


def reduced_expr(a):
    return sp.expand_complex(sp.cancel(a)).expand()


green = ((W+I*loss)*eye4-H0).inv() * edge
chi = reduced_expr(1/green[0])
a = (green*chi).applyfunc(reduced_expr)
v, b = chi.as_real_imag()
N0, coupling = 2*b, (-I*chi).expand()
power = [reduced_expr(x*x.conjugate()) for x in a]


def harper(cosq, sinq):
    return H0 + sp.diag(2-2*cosq, -2*sinq, 2*cosq-2, 2*sinq)


def field(cosq, sinq):
    return -I*(harper(cosq, sinq)-W*eye4) - loss*eye4 + coupling*projector


def complex_block(cosq, sinq, rho, sat, *, full=False):
    f = field(cosq, sinq)
    # The sine and cosine in this function are real.
    g = field(cosq, -sinq).conjugate()
    m = sp.diag(f, g, sp.zeros(4))
    for y in range(width):
        m[y, 8+y] = coupling*a[y]
        m[4+y, 8+y] = (coupling*a[y]).conjugate()
        m[8+y, 8+y] = -rho-sat*power[y]
    m[8, 0] = m[8, 4] = -sat
    return m if full else m[:9, :9]


def site_certificate():
    rho, sat, eta = sp.symbols("rho S eta", real=True)
    w = sp.Symbol("w", nonzero=True)
    inputs = sp.Matrix(sp.symbols("u:4 v:4 h:4"))
    u, vc, h = (inputs[i:i+4, :] for i in (0, 4, 8))
    # Linearize physical field, conjugate and carrier independently after
    # complexifying the real tangent space. Both sideband coordinates have
    # Bloch multiplier w in this doubled representation.
    rhs = []
    for conjugated in (False, True):
        sign = -1 if conjugated else 1
        profile, delta = (a.conjugate(), vc) if conjugated else (a, u)
        material = coupling.conjugate() if conjugated else coupling
        for y in range(width):
            cell = profile+eta*delta
            bond = I**(-y*sign)  # exp[+/- i (k0-pi*(y+1)/2)]
            hops = bond*(profile[y]+eta*w*delta[y])
            hops += (profile[y]+eta*delta[y]/w)/bond
            if y:
                hops += cell[y-1]
            if y+1 < width:
                hops += cell[y+1]
            density = edge[y]+eta*h[y]
            rhs.append((sign*I*W-loss+material*density)*cell[y]+sign*I*hops)
    for y in range(width):
        intensity = (a[y]+eta*u[y])*(a[y].conjugate()+eta*vc[y])
        rhs.append((rho+sat)*edge[y]-(rho+sat*intensity)*(edge[y]+eta*h[y]))
    rhs = sp.Matrix(rhs)
    assert rhs.subs(eta, 0).applyfunc(sp.expand) == sp.zeros(12, 1)
    jac = rhs.diff(eta).subs(eta, 0).jacobian(inputs)
    fourier = complex_block(c, s, rho, sat, full=True)
    predicted = fourier.subs({c: (w+1/w)/2, s: (w-1/w)/(2*I)})
    assert (jac-predicted).applyfunc(sp.expand) == sp.zeros(12)
    assert a[0] == 1 and b == loss*sum(power) and v > 0
    current = (-2*power[1]+2*power[3])/sum(power)
    print("Site residual zero; full 12x12 Laurent Jacobian identity at symbolic w, rho, S.")
    print("a =", list(a), "chi =", chi, "N0 =", N0, "g_R =", v/N0)
    print("Pumped-row fraction =", 1/sum(power), "normalized bond current =", current)
    passive = H0.charpoly().as_poly()
    gap = [("-2.46", "-2.45"), ("-0.57", "-0.56"), (".26", ".27"), ("2.75", "2.76")]
    assert all(passive.count_roots(Q(lo), Q(hi)) == 1 for lo, hi in gap)
    assert Q(41, 100)**2 > v*v+b*b
    assert max((W-Q(e))**2+loss**2 for e in gap[0]) < Q(41, 100)**2
    assert Q(gap[1][0])-Q(gap[0][1]) > 2*Q(41, 100)
    # Half-line ancestry of the isolated passive state.
    energy = -sp.sqrt(6)
    profile = sp.Matrix([1, sp.sqrt(6)-2, 5-2*sp.sqrt(6), 0])
    multiplier = -profile[2]
    assert (H0*profile-energy*profile-multiplier*eye4[:,3]).applyfunc(sp.expand) == sp.zeros(4,1)
    assert -Q("0.102") < multiplier < 0 and Q(gap[1][0])-energy > Q("1.87")
    assert Q("0.102")**2/Q("1.87")**2 < Q("0.003")
    transfer = sp.eye(2)
    for onsite in harper(c,s).diagonal():
        transfer = sp.Matrix([[onsite-z,-1],[1,0]])*transfer
    delta = z**4-8*z*z+4
    assert sp.rem(transfer.trace()+2*(8*c**4-8*c*c+1)-delta,s*s+c*c-1,s) == 0
    # Delta decreases on the passive interval (E<-2); even its upper bound
    # is outside the bulk range [-4,4]. The selected active frequency is too.
    assert Q(gap[0][1]) < -2
    assert max(delta.subs(z,Q(gap[0][0])),delta.subs(z,W)) < -4


def polynomial(expr):
    return sp.Poly(expr, z, c, s, domain=sp.QQ_I)


def continuants(diagonal):
    """Full det and edge cofactor for a four-row optical block.

    The two off-diagonals multiply to -1 in each doubled block.
    """
    tail = polynomial(1)
    below = polynomial(0)
    for entry in reversed(diagonal[1:]):
        tail, below = polynomial(entry)*tail+below, tail
    return polynomial(diagonal[0])*tail+below, tail


def cosine_parts(poly):
    """Unique normal form A(z,c)+i*sin(q)*B(z,c) on the unit circle."""
    parts = [defaultdict(int), defaultdict(int)]
    for (j, k, h), value in poly.terms():
        re, im = value.as_real_imag()
        assert (re == 0 if h % 2 else im == 0)
        real_value = im if h % 2 else re
        for n in range(h//2+1):
            parts[h % 2][j, k+2*n] += real_value*comb(h//2, n)*(-1)**n
    return tuple(sp.Poly.from_dict(d, (z, c), domain=sp.QQ) for d in parts)


plus, plus_minor = continuants([z-d for d in field(c, s).diagonal()])
minus, minus_minor = continuants([z-d for d in field(c, -s).conjugate().diagonal()])
optical_product = plus*minus
feedback = coupling*plus_minor*minus + coupling.conjugate()*minus_minor*plus
pieces = [cosine_parts(p) for p in (polynomial(z)*optical_product, optical_product,
                                     optical_product+feedback)]


def dispersion(rho, sat):
    return tuple(parts[0]+rho*parts[1]+sat*parts[2] for parts in zip(*pieces))


def evaluate_sector(parts, cosq, sinq, phase=True):
    aa, bb = (p.eval(c, cosq) for p in parts)
    result = sp.Poly(aa.as_expr()+I*sinq*bb.as_expr(), z, domain=sp.QQ_I)
    if phase and cosq == 1:
        result = result.exquo(sp.Poly(z, z, domain=sp.QQ_I))
    return result


def validate_dispersion():
    # Check equality of the determinant formula and direct 9x9 characteristic
    # polynomial. The analytic derivation is the one-row Schur complement.
    for cosq, sinq in [(1, 0), (Q(3, 5), Q(4, 5)), (-1, 0)]:
        for rho, sat in [(0, 0), (1, 0), (0, 1)]:
            m = complex_block(cosq, sinq, rho, sat)
            dm = m.applyfunc(sp.expand).to_DM().convert_to(sp.QQ_I)
            p = evaluate_sector(dispersion(rho, sat), cosq, sinq, phase=False)
            assert dm.charpoly() == p.rep.to_list()
    print("Dispersion D=A(z,cos q)+i sin(q) B(z,cos q); three affine coefficient checks at three momenta.")


def interpolation(values, variable, start=0):
    """Forward differences at consecutive integer nodes, Newton to monomial."""
    coeff = []
    while values:
        coeff.append(Q(values[0], factorial(len(coeff))))
        values = [b-a for a, b in zip(values, values[1:])]
    p = sp.Poly(0, variable, domain=sp.QQ)
    for j in reversed(range(len(coeff))):
        p = p*sp.Poly(variable-start-j, variable, domain=sp.QQ)+coeff[j]
    return p


def disk_count(poly):
    """Count Re(z)>0, certifying no axis roots by strict Schur transforms."""
    dom = sp.QQ_I
    def conj(x):
        return dom(x.x, -x.y)
    def norm(x):
        return x.x*x.x+x.y*x.y
    def inside(f):
        n = len(f)-1
        if n == 0:
            assert f[0]
            return 0
        diff = norm(f[-1])-norm(f[0])
        if not diff:
            raise ZeroDivisionError("degenerate Schur step")
        flip = diff < 0
        if flip:
            f = [conj(a) for a in reversed(f)]
        h = [conj(f[-1])*f[j]-f[0]*conj(f[n-j]) for j in range(1, n+1)]
        m = 1+inside([a/h[-1] for a in h])
        return n-m if flip else m
    for scale in (1, 2, 3, 5):
        f = poly.transform(sp.Poly(scale*(1+z), z, domain=dom),
                           sp.Poly(1-z, z, domain=dom))
        if f.degree() == poly.degree():
            try:
                return inside(list(reversed(f.rep.to_list())))
            except ZeroDivisionError:
                pass
    raise ArithmeticError("No strict disk transform at this witness")


def orlando(p):
    # p(0) times the penultimate Hurwitz determinant of a monic real p.
    n = p.degree()
    coeff = p.all_coeffs()
    h = sp.Matrix(n-1, n-1, lambda i, j: coeff[2*j-i+1] if 0 <= 2*j-i+1 <= n else 0)
    return p.TC()*h.det(method="domain-ge")


def real_family_gate(base, slope, paired):
    # Whether to double is decided for the FAMILY. Even at an incidental
    # real specialization the same degree must be retained.
    def at(x):
        q = base+x*slope
        if paired:
            q *= sp.Poly.from_list([a.conjugate() for a in q.all_coeffs()], z, domain=sp.QQ_I)
        return q.set_domain(sp.QQ)
    p = at(0)
    bound = (2 if paired else 1)*p.degree()
    result = interpolation([orlando(at(k)) for k in range(bound+1)], r)
    assert result.eval(-2) == orlando(at(-2)) and not result.is_zero
    return result.clear_denoms(convert=True)[1].primitive()[1]


def roots_in(poly, lo, hi=None, digits=32):
    result = []
    for (left, right), mult in poly.intervals(eps=Q(1, 10**digits)):
        if right <= lo or (hi is not None and left >= hi):
            continue
        assert left > lo and (hi is None or right < hi)
        result.append(((left, right), mult))
    return result


def decimals(lo, hi, places):
    scale = 10**places
    def fmt(v):
        return ("-" if v < 0 else "")+str(abs(v)//scale)+"."+str(abs(v)%scale).zfill(places)
    return "["+fmt(int(sp.floor(lo*scale)))+", "+fmt(int(sp.ceiling(hi*scale)))+"]"


def axis_parts(poly):
    parts = [[], []]
    for k in range(poly.degree()+1):
        cv = (poly.nth(k)*I**k).expand().as_real_imag()
        for j in (0, 1):
            parts[j].append(cv[j])
    return tuple(sp.Poly.from_list(list(reversed(vals)), t, domain=sp.QQ) for vals in parts)


class RI:
    """Closed interval with endpoints represented by integer multiples of 2^-220."""
    unit = 1 << 220

    def __init__(self, lo=0, hi=None):
        low = Fraction(lo)*self.unit
        high = Fraction(lo if hi is None else hi)*self.unit
        self.lo = low.numerator//low.denominator
        self.hi = -((-high.numerator)//high.denominator)
        assert self.lo <= self.hi

    @classmethod
    def raw(cls, a, b):
        obj = cls.__new__(cls)
        obj.lo, obj.hi = a, b
        return obj

    @staticmethod
    def get(a):
        return a if isinstance(a, RI) else RI(a)

    def __add__(self, other):
        b = self.get(other)
        return RI.raw(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return RI.raw(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+-self.get(other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        b = self.get(other)
        ends = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return RI.raw(min(ends)//self.unit, -((-max(ends))//self.unit))

    __rmul__ = __mul__

    def reciprocal(self):
        assert self.lo*self.hi > 0, "interval denominator includes zero"
        return RI.raw(self.unit**2//self.hi, -((-self.unit**2)//self.lo))

    def __truediv__(self, other):
        return self*self.get(other).reciprocal()

    def bounds(self):
        return Q(self.lo, self.unit), Q(self.hi, self.unit)

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2,self.hi**2)
        high = max(self.lo**2,self.hi**2)
        return RI.raw(low//self.unit, -((-high)//self.unit))

    def display(self, places):
        return decimals(*self.bounds(), places)


class CI:
    """Complex enclosure as two outward real intervals."""

    def __init__(self, real=0, imag=0):
        self.re, self.im = RI.get(real), RI.get(imag)

    @staticmethod
    def get(v):
        if isinstance(v, CI):
            return v
        if isinstance(v, RI):
            return CI(v)
        return CI(*sp.sympify(v).as_real_imag())

    def __add__(self, other):
        b = self.get(other)
        return CI(self.re+b.re, self.im+b.im)

    __radd__ = __add__

    def __neg__(self):
        return CI(-self.re,-self.im)

    def __sub__(self, other):
        return self+-self.get(other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        b = self.get(other)
        return CI(self.re*b.re-self.im*b.im, self.re*b.im+self.im*b.re)

    __rmul__ = __mul__

    def conj(self):
        return CI(self.re,-self.im)

    def norm2(self):
        return self.re.square()+self.im.square()

    def __truediv__(self, other):
        b = self.get(other)
        inv_norm = b.norm2().reciprocal()
        return self*CI(b.re*inv_norm,-b.im*inv_norm)

    def includes_zero(self):
        return self.re.lo <= 0 <= self.re.hi and self.im.lo <= 0 <= self.im.hi


def dot(a, b):
    return sum((x*y for x,y in zip(a,b,strict=True)), CI())


def interval_solve(matrix, rhs):
    """Gaussian elimination. Every selected pivot excludes zero throughout its box."""
    n = len(rhs)
    aug = [list(row)+[y] for row,y in zip(matrix,rhs,strict=True)]
    for j in range(n):
        pivot = max(range(j,n),key=lambda k:aug[k][j].norm2().lo)
        aug[j], aug[pivot] = aug[pivot], aug[j]
        assert aug[j][j].norm2().lo > 0
        for k in range(j+1,n):
            factor = aug[k][j]/aug[j][j]
            for col in range(j+1,n+1):
                aug[k][col] = aug[k][col]-factor*aug[j][col]
    sol = [CI() for _ in rhs]
    for k in reversed(range(n)):
        sol[k] = (aug[k][-1]-dot(aug[k][k+1:n],sol[k+1:]))/aug[k][k]
    assert all((dot(row,sol)-y).includes_zero() for row,y in zip(matrix,rhs))
    return sol


def horner(poly, interval):
    result = RI()
    for coefficient in poly.all_coeffs():
        result = result*interval+coefficient
    return result


def locate_oscillation(base, slope, ratebox, domain_hi):
    ar, ai = axis_parts(base)
    br, bi = axis_parts(slope)
    cross = ar*bi-ai*br
    den = br*br+bi*bi
    assert sp.gcd(sp.gcd(ar, ai), sp.gcd(br, bi)).degree() == 0
    dots = -(ar*br+ai*bi)
    matches = []
    for ti, mult in roots_in(cross, 0, digits=55):
        ib = RI(*ti)
        if ti[0] == ti[1] and den.eval(ti[0]) == 0:
            continue  # numerator and slope cannot vanish together
        n = horner(dots, ib)/horner(den, ib)
        lo, hi = n.bounds()
        if hi <= 0 or (domain_hi is not None and lo >= domain_hi):
            continue
        assert mult == 1 and max(lo, ratebox[0]) <= min(hi, ratebox[1])
        dr, di = (horner(p, ib) for p in axis_parts(base.diff()))
        sr, si = (horner(p, ib) for p in axis_parts(slope.diff()))
        dr, di = dr+n*sr, di+n*si
        speed = -(horner(br, ib)*dr+horner(bi, ib)*di)/(dr*dr+di*di)
        matches.append((ib, n, speed))
    assert len(matches) == 1 and (base.TC() != 0 or slope.TC() != 0)
    return matches[0]


def controls():
    critical = {}
    for name, intercept, gradient, upper, tests in (
        ("normalized", 0, 1, None, (Q(1,4), Q(1,2))),
        ("absolute", 1, -1, 1, (Q(1,2), Q(3,4)))):
        for cosq, sinq in ((1, 0), (0, 1), (-1, 0)):
            base = evaluate_sector(dispersion(0, intercept), cosq, sinq)
            slope = evaluate_sector(dispersion(1, intercept+gradient), cosq, sinq)-base
            gate = real_family_gate(base, slope, bool(sinq))
            admitted = roots_in(gate, 0, upper, digits=49)
            counts = [disk_count(base+rate*slope) for rate in tests]
            required = ([2, 0] if name == "normalized" else [0, 2]) if cosq == -1 else [0, 0]
            assert counts == required
            print(name, "cos q =", cosq, "Orlando gate degree", gate.degree(),
                  "interior real roots", len(admitted), "Schur counts", counts, "at", tests)
            if cosq != -1:
                assert not admitted
                continue
            [(rb, multiplicity)] = admitted
            assert multiplicity == 1
            freq, rate, speed = locate_oscillation(base, slope, rb, upper)
            assert (speed.hi < 0 if name == "normalized" else speed.lo > 0)
            assert (RI(base.TC())+rate*slope.TC()).lo > 0
            edge_polynomials = (base, slope) if name == "normalized" else (base, base+slope)
            assert all(x >= 0 for p in edge_polynomials for x in p.all_coeffs())
            print("  rho_c", decimals(*rb, 12), "|Im lambda|", freq.display(12),
                  "d Re(lambda)/d rho", speed.display(6))
            critical[name] = (RI(*rb), freq)
    return critical


def vacuum():
    onset = None
    waves = []
    for cosq, sinq in ((1,0), (0,1), (-1,0), (0,-1)):
        def characteristic(n):
            optical = (field(cosq, sinq)+(n-1)*coupling*projector).applyfunc(sp.expand)
            dom = sp.QQ_I
            return sp.Poly.from_list([dom.to_sympy(k) for k in optical.to_DM().convert_to(dom).charpoly()],
                                     z, domain=dom)
        p0 = characteristic(0)
        p1 = characteristic(1)-p0
        gate = real_family_gate(p0, p1, True)
        roots = roots_in(gate, 0, 1)
        counts = [disk_count(p0+val*p1) for val in (Q(".93"), Q(".94"))]
        assert counts == [0, int(cosq == -1)]
        assert len(roots) == int(cosq == -1)
        if roots:
            (onset, mult), = roots
            assert mult == 1 and disk_count(p0+p1) == 1
        # Enumerate all simple-k plane waves with clamped ratio <= 2,
        # including the other possible waves at our comparison pumps.
        gates = roots_in(gate,0,Q("2.001"),digits=53)
        assert len(gates) == 1
        rb = gates[0][0]
        fa, ga = axis_parts(p0)
        fb, gb = axis_parts(p1)
        den = fb*fb+gb*gb
        assert sp.gcd(sp.gcd(fa,ga),sp.gcd(fb,gb)).degree() == 0
        good = []
        for tb,mult in (fa*gb-ga*fb).intervals(eps=Q(1,10**55)):
            if tb[0] == tb[1] and den.eval(tb[0]) == 0:
                continue
            freq = RI(*tb)
            n = horner(-(fa*fb+ga*gb),freq)/horner(den,freq)
            lo,hi = n.bounds()
            if hi < rb[0] or rb[1] < lo:
                continue
            assert mult == 1
            good.append((RI(*rb), freq))
        assert len(good) == 1
        n, freq = good[0]
        assert disk_count(p0+2*p1) == 1
        waves.append((cosq,sinq,n,freq))
        print("vacuum (cos q,sin q) =", (cosq,sinq), "candidates in (0,1)", len(roots),
              "optical counts at .93,.94", counts, "clamp",n.display(12),
              "rotating-frame frequency",freq.display(12))
    print("First vacuum transition n=P/(rho*N0)", decimals(*onset,12), "at k=-pi/2.")
    return waves


def angular_equations(parts):
    # z=i sin(q)*t. Split D into E(t,c)+i sin(q)*O(t,c).
    out = [defaultdict(int), defaultdict(int)]
    for offset, part in enumerate(parts):
        for (j, k), coeff in part.terms():
            power_s = j+offset
            n = power_s//2
            for m in range(n+1):
                out[power_s % 2][j,k+2*m] += coeff*(-1)**(n+m)*comb(n,m)
    return [sp.Poly.from_dict(d, (t,c), domain=sp.QQ).clear_denoms(convert=True)[1]
            for d in out]


def angular_certificate():
    parts = dispersion(Q(1,2), Q(1,2))
    e, o = angular_equations(parts)
    leading = sp.Poly(sum(k*c**h for (j,h),k in o.terms() if j == o.degree(t)),c)
    assert leading.degree() == 8 and leading == sp.Poly((1-c*c)**4*leading.eval(0),c)
    bound = int(e.degree(t)*o.degree(c)+o.degree(t)*e.degree(c))
    def result_at(k):
        ek, ok = e.eval(c, k), o.eval(c, k)
        assert (ek.degree(), ok.degree()) == (e.degree(t), o.degree(t))
        return ek.resultant(ok)
    gate = interpolation([result_at(k) for k in range(2, bound+3)], c, start=2)
    assert gate.eval(-3) == result_at(-3)
    gate = gate.clear_denoms(convert=True)[1].primitive()[1]
    endpoints = []
    for sign in (-1,1):
        factor = sp.Poly(c-sign, c, domain=sp.ZZ)
        n = 0
        while gate.eval(sign) == 0:
            gate = gate.exquo(factor)
            n += 1
        endpoints.append(n)
    if gate.LC() < 0:
        gate = -gate
    digest = sha256(",".join(str(n) for n in gate.all_coeffs()).encode("ascii")).hexdigest()
    roots = roots_in(gate, -1, 1, digits=19)
    print("Angular resultant: interpolation degree bound", bound, "endpoint multiplicities", endpoints,
          "remaining degree", gate.degree(), "interior cos(q) candidates",
          [(decimals(*box,12),m) for box,m in roots])
    print("  primitive interior polynomial SHA256 (descending comma-delimited integers) =",digest)
    cuts = [(-1,-1)]+[box for box,m in roots]+[(1,1)]
    strip_counts = []
    assert len(roots) == 3 and all(m == 1 for _,m in roots)
    for left, right, u in zip(cuts[:-1], cuts[1:], map(Q, (16,4,1,"1/5")), strict=True):
        lo, hi = left[1], right[0]
        witness = ((1-u*u)/(1+u*u), 2*u/(1+u*u))
        assert lo < witness[0] < hi
        count = disk_count(evaluate_sector(parts, *witness))
        strip_counts.append(count)
        print("  rational circle witness", witness, "RHP roots", count)
    assert strip_counts == [0,1,0,1]
    def count_for(cosq):
        if cosq == -1 or cosq == 1:
            return disk_count(evaluate_sector(parts,cosq,0))
        return next(k for k,left,right in zip(strip_counts,cuts,cuts[1:])
                    if left[1] < cosq < right[0])
    for length in (4,8,12):
        counts = [count_for(sp.cos(2*sp.pi*j/length)) for j in range(1+length//2)]
        required = [0]*len(counts)
        if length == 12:
            required[5] = 1
        assert counts == required
        print("L =", length, "counts in sectors j=0..L/2 (phase removed):", counts)
    assert strip_counts[-1] > 0 and cuts[-2][1] < sp.sqrt(2+sp.sqrt(2))/2
    print("For every 4|L >= 16, cos(2*pi/L) lies in the growing interval adjacent to 1.")
    return roots, strip_counts


def poly_sum(*polys):
    return [sum((p[j] for p in polys if j < len(p)),CI())
            for j in range(max(map(len,polys)))]


def convolution(p,q):
    result = [CI() for _ in range(len(p)+len(q)-1)]
    for j,x in enumerate(p):
        for k,y in enumerate(q):
            result[j+k] += x*y
    return result


def interval_dispersion(c0,s0,cq,sq,clamp,vac_freq,rho,sat):
    """Generic single-k wave: clamped edge density N0*clamp, frequency W-vac_freq."""
    opt_w = CI(W)-vac_freq
    material = CI.get(coupling)*clamp
    def minors(sign):
        # (c0,s0) describes the lasing momentum relative to the designated
        # k0. Rotate by +/- the disturbance momentum before conjugation.
        co = CI.get(cq)*c0-CI.get(sq)*(s0*sign)
        sn = CI.get(cq)*s0+CI.get(sq)*(c0*sign)
        onsites = [-2*co,-2*sn,2*co,2*sn]
        tail, extra = [CI(1)], [CI()]
        for y in (3,2,1,0):
            diagonal = CI(loss)+CI(0,sign)*(onsites[y]-opt_w)
            if y == 0:
                diagonal -= material if sign == 1 else material.conj()
            new = poly_sum(convolution([diagonal,CI(1)],tail),extra)
            extra, tail = tail, new
        return tail, extra
    pp, mp = minors(1)
    pm, mm = minors(-1)
    return poly_sum(convolution([CI(rho+sat),CI(1)],convolution(pp,pm)),
                    [x*material*sat for x in convolution(mp,pm)],
                    [x*material.conj()*sat for x in convolution(pp,mm)])


def shift_coeffs(p, center):
    """Ascending coefficients of p(center+z)."""
    result = [p[-1]]
    for a0 in reversed(p[:-1]):
        result = poly_sum([a0],convolution(result,[center,CI(1)]))
    return result


def interval_disk_count(p, offset=0):
    p = shift_coeffs(p,CI(offset))
    def inside(f):
        n = len(f)-1
        if n == 0:
            assert f[0].norm2().lo > 0
            return 0
        diff = f[-1].norm2()-f[0].norm2()
        if diff.lo <= 0 <= diff.hi:
            raise ArithmeticError("undecided Schur pivot")
        flip = diff.hi < 0
        if flip:
            f = [x.conj() for x in reversed(f)]
        h = [f[-1].conj()*f[j]-f[0]*f[n-j].conj() for j in range(1,n+1)]
        if h[-1].norm2().lo <= 0:
            raise ArithmeticError("undecided Schur leading term")
        m = 1+inside([x/h[-1] for x in h[:-1]]+[CI(1)])
        return n-m if flip else m
    n = len(p)-1
    for scale in (1,2,3,5):
        f = [CI() for _ in p]
        for j,a0 in enumerate(p):
            # scale^j * (1+z)^j (1-z)^(n-j)
            for k in range(n+1):
                weight = sum(comb(j,h)*comb(n-j,k-h)*(-1)**(k-h)
                             for h in range(max(0,k+j-n),min(j,k)+1))
                f[k] += a0*(scale**j*weight)
        if f[-1].norm2().lo > 0:
            try:
                return inside(f)
            except ArithmeticError:
                pass
    raise ArithmeticError("all interval Schur choices inconclusive")


def finite_root_boxes():
    root3_floor = isqrt(3*RI.unit**2)
    root3 = RI.raw(root3_floor,root3_floor+1)
    common = RI(Q(1,2))
    for cc in (root3/2,-root3/2):
        p = interval_dispersion(1,0,cc,common,RI(1),RI(),common,common)
        if cc.lo > 0:
            left,right = Q("-.007707918"),Q("-.007707917")
            assert [interval_disk_count(p,x) for x in (left,right)] == [1,0]
            print("L=12 fundamental spectral abscissa in",decimals(left,right,9))
        else:
            center = CI(Q(".003395983"),Q("-4.579930240"))
            radius = Q(1,10**9)
            j = shift_coeffs(p,center)
            def upper_abs(x):
                l,h = x.bounds()
                return max(abs(l),abs(h))
            def lower_abs(x):
                l,h = x.bounds()
                return max(l,-h,0)
            remainder = sum((upper_abs(a.re)+upper_abs(a.im))*radius**k
                            for k,a in enumerate(j) if k != 1)
            linear = max(lower_abs(j[1].re),lower_abs(j[1].im))*radius
            assert 0 < remainder < linear
            print("L=12 q=5pi/6: one root |lambda-(.003395983-4.579930240i)| < 1e-9;",
                  "Rouche remainder/linear bound",decimals(remainder/linear,remainder/linear,5))


def validate_interval_polynomial():
    # An off-design rational example checks the momentum addition, carrier
    # normalization and conjugation used for all other clamped plane waves.
    clamp, vf, rate, sat = Q(6,5), Q(-7,3), Q(4,9), Q(5,11)
    cc,ss,cq,sq = 0,-1,Q(3,5),Q(4,5)
    p = interval_dispersion(cc,ss,cq,sq,*map(RI,(clamp,vf,rate,sat)))
    def optical(sign):
        hh = harper(cc*cq-sign*ss*sq,ss*cq+sign*cc*sq)
        return -I*(hh-(W-vf)*eye4)-loss*eye4+clamp*coupling*projector
    mat = sp.diag(optical(1),optical(-1).conjugate(),-(rate+sat))
    mat[0,8],mat[4,8] = clamp*coupling,clamp*coupling.conjugate()
    mat[8,0] = mat[8,4] = -sat
    exact = mat.applyfunc(sp.expand).to_DM().convert_to(sp.QQ_I).charpoly()
    coefs = [sp.QQ_I.to_sympy(k) for k in exact]
    assert all((x-y).includes_zero() for x,y in zip(reversed(p),coefs,strict=True))
    assert interval_disk_count(p) == disk_count(sp.Poly.from_list(coefs,z,domain=sp.QQ_I))


def alternative_waves(waves,critical):
    cases = [("common", RI(Q(1,2)), RI(1))]
    for name,(rate,_) in critical.items():
        pump_ratio = rate*2 if name == "normalized" else RI(1)
        cases.append((name+" crossing",rate,pump_ratio))
    for name,rate,pump_ratio in cases:
        for cc,ss,clamp,vac_freq in waves:
            if cc == 1:
                continue  # the designated wave was separately certified at marginality
            sat = pump_ratio/clamp-rate
            if sat.hi < 0:
                assert name == "absolute crossing" and ss == -1
                print(name,"competitor",(cc,ss),"below its clamped onset")
                continue
            assert sat.lo > 0
            counts = []
            for cq,sq in ((1,0),(0,1),(-1,0)):
                p = interval_dispersion(cc,ss,cq,sq,clamp,vac_freq,rate,sat)
                if cq == 1:
                    # Exact phase zero follows from the complete wave
                    # construction. Drop it BEFORE counting this sector.
                    assert p[0].includes_zero()
                    p = p[1:]
                counts.append(interval_disk_count(p))
            assert counts == ({(0,1):[0,1,0],(-1,0):[0,0,0],(0,-1):[0,2,2]}[cc,ss])
            print(name,"competitor",(cc,ss),"positive S",sat.display(6),
                  "RHP counts at disturbance q=0,pi/2,pi",counts)


def phase_jet():
    # The complete two-jet needs only values and first derivatives of A,B at
    # c=1. Write z=k1*q+k2*q^2 and use c=1-q^2/2, s=q+O(q^3).
    rho, sat = sp.symbols("rho S", positive=True)
    def at_zero(p):
        return p.eval({z:0,c:1})
    def jet(component, dz=0, dc=0):
        coeff = [at_zero(part[component].diff((z,dz),(c,dc))) for part in pieces]
        return coeff[0]+rho*coeff[1]+sat*coeff[2]
    assert jet(0) == 0
    dz = jet(0,1)
    assert (dz/sat).is_positive and (dz/sat).is_Rational
    k1 = sp.cancel(-I*jet(1)/dz)
    k2 = sp.factor(-(jet(0,2)*k1**2/2-jet(0,dc=1)/2+I*jet(1,1)*k1)/dz)
    assert sp.re(k1) == 0 and k2.is_positive
    print("D_z(0,0)/S =",dz/sat,"; lambda'(0) =",k1,"; [q^2] lambda =",sp.expand(k2))


def adjoint_noise():
    # The bilinear left solution follows from the complex SYMMETRY of F(0).
    # Fix its scale on the real phase tangent; optical coordinates are real
    # and imaginary parts of the field divided by sqrt(S).
    rho, sat = sp.symbols("rho S", positive=True)
    alpha = I/coupling
    scale = 2*sp.re(I*alpha*(a.T*a)[0]).expand(complex=True)
    alpha = reduced_expr(alpha/scale)
    left_opt = (alpha*a).applyfunc(reduced_expr)
    h = [2*sp.re(alpha*coupling*x*x).expand(complex=True)/(rho+sat*p) for x,p in zip(a,power)]
    left = sp.Matrix(list(left_opt)+list(left_opt.conjugate())+h)
    tangent = sp.Matrix(list(I*a)+list(-I*a.conjugate())+[0]*4)
    m = complex_block(1,0,rho,sat,full=True)
    assert (m*tangent).applyfunc(sp.expand) == sp.zeros(12,1)
    assert (left.T*m).applyfunc(sp.cancel) == sp.zeros(1,12)
    assert sp.expand(left.dot(tangent)) == 1
    covector = [part for x in left_opt for part in (2*sp.re(x),-2*sp.im(x))]
    coeff = sum(x*x for x in covector)
    assert h[0] == 0 and all(sp.cancel(entry).is_positive for entry in h[1:])
    print("Real optical phase covector =",covector)
    print("Carrier covector at rho=S=1/2 =", [sp.cancel(x.subs({rho:Q(1,2),sat:Q(1,2)})) for x in h])
    print("C =", coeff, "D_phi/D at L=4, S=1/2 =", coeff/2)
    # Return in block real order X_1..4, Y_1..4, h.
    return covector[::2]+covector[1::2]+[0]


def hopf_certificate(critical, phase_left):
    # Work on the invariant two-cell (mean + alternating) subspace with
    # dark-row carriers zero. Both quadratic products of critical modes have
    # uniform spatial parity. All excluded directions were checked spectrally.
    transform = sp.eye(9)
    transform[:8,:8] = sp.Matrix.vstack(eye4.row_join(I*eye4),eye4.row_join(-I*eye4))
    inverse = transform.inv()
    phase = sp.Matrix([-sp.im(x) for x in a]+[sp.re(x) for x in a]+[0])
    ell = sp.Matrix(phase_left)
    assert ell.dot(phase) == 1
    def real_generator(cc,rr,ss):
        return (inverse*complex_block(cc,0,rr,ss)*transform).applyfunc(sp.expand)
    rr,ss = sp.symbols("rate sat", real=True)
    even,odd = (real_generator(k,rr,ss) for k in (1,-1))
    assert (ell.T*even).applyfunc(sp.expand) == sp.zeros(1,9)
    assert (even*phase).applyfunc(sp.expand) == sp.zeros(9,1)
    G = [CI(x) for x in phase]
    def jrot(x):
        return [-v for v in x[4:8]]+list(x[:4])+[CI()]
    def enclosure(m,rate,sat):
        return [[CI(val.subs({rr:0,ss:0}))+CI(val.diff(rr))*rate+CI(val.diff(ss))*sat
                 for val in row] for row in m.tolist()]
    def bilinear(x,y,S):
        out = [0]*9
        ax,ay = x[8]*y[0]+y[8]*x[0],x[8]*y[4]+y[8]*x[4]
        out[0],out[4] = ax*b+ay*v, ay*b-ax*v
        out[8] = (x[0]*y[0]+x[4]*y[4]+x[8]*y[0]+y[8]*x[0])*(-2*S)
        return out
    def trilinear(x,y,w,S):
        term = sum(i[8]*(j[0]*k[0]+j[4]*k[4]) for i,j,k in ((x,y,w),(y,w,x),(w,x,y)))
        return [0]*8+[term*(-2*S)]
    # Verify polarization and factorial conventions against the ORIGINAL
    # nonlinear site terms at arbitrary X,Y,h. Hopping is linear.
    X,Y,h = sp.symbols("X Y h", real=True)
    xx = [X,0,0,0,Y,0,0,0,h]
    bb,ccc = bilinear(xx,xx,ss),trilinear(xx,xx,xx,ss)
    nonlinear = [sp.expand(sp.sympify(bval)/2+sp.sympify(cval)/6) for bval,cval in zip(bb,ccc)]
    opt_nl = ((1+h)*coupling*(1+X+I*Y)-coupling*(1+X+I*Y+h)).expand()
    res_nl = ((rr+ss)-(rr+ss*((1+X)**2+Y**2))*(1+h)+(rr+ss)*h+2*ss*X).expand()
    assert nonlinear == [sp.re(opt_nl),0,0,0,sp.im(opt_nl),0,0,0,res_nl]
    for name,(rate,frequency) in critical.items():
        sat = rate if name == "normalized" else 1-rate
        A0,Api = (enclosure(m,rate,sat) for m in (even,odd))
        mu = CI(0,frequency)
        mat = [[(mu if i == j else CI())-Api[i][j] for j in range(8)] for i in range(8)]
        # Optical resolvent exists at the true algebraic critical point.
        # Fix reservoir component of the RIGHT vector equal to one; use a
        # bilinear left row (complex conjugation is already in that row).
        q = interval_solve(mat,[row[-1] for row in Api[:8]])+[CI(1)]
        p = interval_solve(list(zip(*mat)),Api[-1][:8])+[CI(1)]
        norm = dot(p,q)
        p = [x/norm for x in p]
        assert (dot(p,q)-1).includes_zero()
        assert all((dot(row,q)-mu*x).includes_zero() for row,x in zip(Api,q))
        assert all((dot(row,p)-mu*x).includes_zero() for row,x in zip(zip(*Api),p))
        qc = [x.conj() for x in q]
        b20 = list(map(CI.get,bilinear(q,q,CI(sat))))
        b11 = list(map(CI.get,bilinear(q,qc,CI(sat))))
        estimates = []
        for section in (phase_left, [0,0,0,0,1,0,0,0,0]):
            # Two phase sections. In the adjoint section L*A0=0. The
            # pumped-row imaginary section has a linear reconstruction drift.
            L = [CI(x) for x in section]
            assert sp.Matrix(section).dot(phase) == 1
            LA = [dot(L,col) for col in zip(*A0)]
            def project(x):
                loc = dot(L,x)
                return [u-g*loc for u,g in zip(x,G)]
            # Projected uniform linearization: (Id-G*L)*A0.
            neg_A = [[-A0[i][j]+G[i]*LA[j] for j in range(9)] for i in range(9)]
            m11 = [[neg_A[i][j]+G[i]*L[j] for j in range(9)] for i in range(9)]
            m20 = [[neg_A[i][j]+(2*mu if i == j else CI()) for j in range(9)] for i in range(9)]
            h11 = interval_solve(m11,project(b11))
            h20 = interval_solve(m20,project(b20))
            assert dot(L,h11).includes_zero() and dot(L,h20).includes_zero()
            c21 = list(map(CI.get,trilinear(q,q,qc,CI(sat))))
            # The pure-odd cubic and mixed quadratic derivatives both
            # include phase reconstruction from -theta_dot*J*odd.
            drift20,drift11 = dot(L,b20)+dot(LA,h20),dot(L,b11)+dot(LA,h11)
            correction = [drift20*u+2*drift11*w for u,w in zip(jrot(qc),jrot(q))]
            g21 = [ci-di+2*bi+bj for ci,di,bi,bj in zip(c21,correction,
                   bilinear(q,h11,CI(sat)),bilinear(qc,h20,CI(sat)))]
            l1 = dot(p,g21).re/(2*frequency)
            assert l1.lo > 0
            estimates.append(l1)
        assert max(x.lo for x in estimates) <= min(x.hi for x in estimates)
        assert all(x.bounds()[1]-x.bounds()[0] < Q(1,10**24) for x in estimates)
        print(name,"two phase sections, right critical carrier component = 1: l1",
              [x.display(8) for x in estimates],"subcritical")


def main():
    print("Python",sys.version.split()[0],"SymPy",sp.__version__,"exact integer/rational and outward dyadic arithmetic")
    site_certificate()
    validate_dispersion()
    critical = controls()
    waves = vacuum()
    validate_interval_polynomial()
    alternative_waves(waves,critical)
    angular_certificate()
    finite_root_boxes()
    phase_jet()
    ell = adjoint_noise()
    hopf_certificate(critical,ell)
    print("PASS independent PC-430 Round 3 local certificate")


if __name__ == "__main__":
    main()
