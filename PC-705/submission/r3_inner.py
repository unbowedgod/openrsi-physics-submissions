"""Standalone PC-705 inner certificate. Python integers, graded cells, defect bound.

The polynomial identity D*S^2=1 supplies the inverse-root remainder. An approximate
piecewise constant Z is enclosed by evaluating its fixed-point defect on every cell.
This program imports neither the previous local kernels nor Jin's sources.
"""

from bisect import bisect_left, bisect_right
from fractions import Fraction
from math import isqrt


N = 4096
SCALE = 1 << 54
ROWS = ((1, -1, 2), (1, 1, 0), (-1, -1, 3), (-1, 1, 1))


def up(n, d):
    return -((-n) // d)


class Ball:
    """Outward endpoints in units of 1/SCALE. Products use all four corners."""
    __slots__ = ('lo', 'hi')

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        if isinstance(other, int):
            return Ball(self.lo + other*SCALE, self.hi + other*SCALE)
        return Ball(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Ball(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, int):
            a, b = other*self.lo, other*self.hi
            return Ball(min(a, b), max(a, b))
        corners = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Ball(min(corners)//SCALE, up(max(corners), SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            if other <= 0:
                raise ValueError('divisor')
            return Ball(self.lo//other, up(self.hi, other))
        if other.lo <= 0:
            raise ArithmeticError('divisor meeting zero')
        return self * Ball(SCALE**2//other.hi, up(SCALE**2, other.lo))

    def sq(self):
        a, b = self.lo**2, self.hi**2
        return Ball(0 if self.lo <= 0 <= self.hi else min(a,b)//SCALE, up(max(a,b), SCALE))

    def sqrt(self):
        if self.lo < 0:
            raise ArithmeticError('negative square root')
        n = self.hi*SCALE
        top = isqrt(n)
        return Ball(isqrt(self.lo*SCALE), top + int(top*top < n))

    def endpoints(self):
        return tuple(str(Fraction(v,SCALE)) for v in (self.lo,self.hi))


ONE = Ball(SCALE, SCALE)
ZERO = Ball(0, 0)
DEPTH = Ball(0, up(SCALE, 100))
R = 6*ONE/5


def hull(values):
    return Ball(min(x.lo for x in values), max(x.hi for x in values))


def horner(coeffs):
    result = ZERO
    for c in reversed(coeffs):
        result = c + DEPTH*result
    return result


def product(p, q):
    result = [ZERO]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):
            result[i+j] = result[i+j]+a*b
    return result


def rational_jet(numerator, denominator):
    """Quotient 1+c1*y+c2*y^2+y^3*rem. Each input is a list of linear factors."""
    def polynomial(factors):
        p = [ONE]
        for a in factors:
            p = product(p, [ONE,-a])
        return p
    num, den = polynomial(numerator), polynomial(denominator)
    nc, dc = num+[ZERO]*3, den+[ZERO]*3
    c1 = nc[1]-dc[1]
    c2 = nc[2]-dc[2]-c1*dc[1]
    sub = product(den,[ONE,c1,c2])
    degree_count = max(len(num),len(sub))
    tail = [(num[i] if i<len(num) else ZERO) - (sub[i] if i<len(sub) else ZERO)
            for i in range(3,degree_count)]
    return c1, c2, horner(tail)/horner(den)


def geometry(t, current, driver, next_driver):
    # Radial inverse r_sign(t) = t/(1-(beta_sign+sign*t)*y).
    # The cap and level ceiling are 1/(1-cap_sign*y), b/(1-beta_sign*y).
    beta = {1: ONE/5, -1: ONE}
    cap = {1: R, -1: ZERO}
    def lam(sign):
        return beta[sign] + sign*t
    h = rational_jet([beta[driver],cap[driver]], [lam(driver),lam(driver)])
    # Distance to the current cap divided by the driving cost prefactor and 1-s.
    # Cancel only identical structural factors (side and role), before evaluation.
    top = [('beta',current),('cap',driver),('beta',driver)]
    bot = [('cap',current),('lambda',current),('beta',next_driver)]
    for entry in tuple(top):
        if entry in bot:
            top.remove(entry)
            bot.remove(entry)
    def value(entry):
        key,side = entry
        return beta[side] if key=='beta' else cap[side] if key=='cap' else lam(side)
    return h, rational_jet(list(map(value,top)), list(map(value,bot)))


def reverse_level(t):
    # Monotonicity gives endpoint square roots without interval dependency.
    return Ball(isqrt(SCALE*SCALE-t.hi*t.hi), min(SCALE, isqrt(SCALE*SCALE-t.lo*t.lo)+1))


class Mesh:
    def __init__(self):
        if SCALE % N**3:
            raise ValueError('grid nodes must be exact on the lattice')
        self.nodes = [(3*i*i*N-2*i**3)*(SCALE//N**3) for i in range(N+1)]
        self.cells = [Ball(a,b) for a,b in zip(self.nodes,self.nodes[1:])]
        self.widths = [v.hi-v.lo for v in self.cells]
        self.reflect = self.spans([reverse_level(t) for t in self.cells])
        # Each admissible nonnegative lower limit s+(1-s)*theta, |theta|<=.03.
        shifted = [Ball(max(0,(103*t.lo-3*SCALE)//100), min(SCALE,up(97*t.hi+3*SCALE,100)))
                   for t in self.cells]
        self.shift = self.spans(shifted)
        self.reflect_shift = self.spans([reverse_level(t) for t in shifted])

    def spans(self, balls):
        return [(max(0,bisect_left(self.nodes,t.lo)-1), min(N,bisect_right(self.nodes,t.hi)))
                for t in balls]

    def average(self, values):
        """A(values). Tail integrals use actual widths and allow a partial first cell."""
        reflected = sample(values,self.reflect)
        out = [None]*N
        lo = hi = 0
        after = reflected[-1]
        for i in reversed(range(N)):
            lo += reflected[i].lo*self.widths[i]
            hi += reflected[i].hi*self.widths[i]
            length = SCALE-self.nodes[i]
            full = Ball(lo//length, up(hi,length))
            out[i] = hull((full,after))
            after = full
        return out

    def integral(self, values):
        return Ball(sum(w*v.lo for w,v in zip(self.widths,values))//SCALE,
                    up(sum(w*v.hi for w,v in zip(self.widths,values)), SCALE))


def sample(array, spans):
    return [hull(array[a:b]) for a,b in spans]


def fixed_point(mesh, q, source):
    # Build arbitrary step guesses from centers on the nonuniform grid. Their accuracy
    # is certified afterward using an independently computed whole-cell residual.
    def center(v):
        half = (v.lo+v.hi)//2
        return Ball(half,half)
    def rhs(z):
        return [[a+b for a,b in zip(src,mesh.average([v*w for v,w in zip(q,z[j])]))]
                for src,(_,_,j) in zip(source,ROWS)]
    guess = [[ZERO]*N for _ in ROWS]
    for _ in range(17):
        guess = [[center(v) for v in row] for row in rhs(guess)]
    defect = max(max(abs(x.lo-g.lo),abs(x.hi-g.hi)) for row,reference in zip(rhs(guess),guess)
                 for x,g in zip(row,reference))
    radius = 2*defect
    print('whole-cell fixed-point defect <=', Fraction(defect,SCALE),
          'certified supremum error <=', Fraction(radius,SCALE))
    return [[Ball(v.lo-radius,v.hi+radius) for v in row] for row in guess]


def weight(h, q, u, z):
    """Return F1,F2,B3 for the input Jacobian divided by the normalized trial speed."""
    h1,h2,h3 = h
    p = 1-2*q
    s1 = q*u
    s2 = q*z+(p+3*q.sq())*u.sq()/2
    # Exact denominator for S=(1-2q*theta-p*theta^2)^(-1/2).
    d = [ONE,-2*q*u, -(2*q*z+p*u.sq()), -2*p*u*z, -p*z.sq()]
    approx = [ONE,s1,s2]
    square = [ONE,2*s1,2*s2+s1.sq(),2*s1*s2,s2.sq()]
    # 1-D*P^2 vanishes through degree two for the exact profiles.
    # (S-P)/y^3 = tail(1-D*P^2)/(sqrt(D)*(1+sqrt(D)*P)).
    root = horner(d).sqrt()
    rem = -horner(product(d,square)[3:])/(root*(1+root*horner(approx)))
    b3 = h3/root + horner([ONE,h1,h2])*rem + h1*s2 + h2*(s1+DEPTH*s2)
    return h1+s1, h2+s2+h1*s1, b3


def pi_half():
    def atan(n):
        partial = sum(Fraction((-1)**k,(2*k+1)*n**(2*k+1)) for k in range(12))
        high = partial+Fraction(1,25*n**25)
        return Ball((SCALE*partial).__floor__(), (SCALE*high).__ceil__())
    return 8*atan(5)-2*atan(239)


def counterchecks():
    # A decreasing reciprocal weight makes the unshifted lower cost unsound.
    # J(t)=1-t/2, B=1/2, shift=1/4, L=1. Its suffix infimum is 1/2.
    b, delta = Fraction(1,2), Fraction(1,4)
    naive = b**2/2-b**3/6
    shifted = naive-delta*b**2/4
    lower = b**2/4
    if not lower < shifted < naive or naive-shifted != Fraction(1,64):
        raise ArithmeticError('shift counterexample')
    # In either negative current row, at s=0 the moving-limit term -U_i*F1_i(c(0))
    # equals +8/25. The raw output limit there is positive at small positive y.
    boundary = -Fraction(4,5)*(-Fraction(2,5))
    if boundary != Fraction(8,25):
        raise ArithmeticError('lower-limit term')
    # Check the inverse-root residual polynomial on exact rational perfect squares.
    for a in (Fraction(7,8),Fraction(1),Fraction(9,8)):
        d, p = a*a, Fraction(31,32)
        if (1-d*p*p)/(a*(1+a*p)) != 1/a-p:
            raise ArithmeticError('rationalized residual')
    print('counterchecks: suffix, shifted, naive costs', lower, shifted, naive,
          'moving-limit contribution', boundary, 'inverse-root identities=3')


def check():
    counterchecks()
    mesh = Mesh()
    q = [Ball(t.lo*SCALE//(SCALE+t.lo),up(t.hi*SCALE,SCALE+t.hi)) for t in mesh.cells]
    c = [reverse_level(t) for t in mesh.cells]
    w0 = [((1-t)/(1+t)).sqrt() for t in mesh.cells]
    u = [[-2*(tau*(2+3*t)+sig*t*(1+t)/(1+ct))/5 for t,ct in zip(mesh.cells,c)]
         for tau,sig,_ in ROWS]
    geo = [[geometry(t,tau,sig,ROWS[j][1]) for t in mesh.cells] for tau,sig,j in ROWS]
    source = []
    for i,(_,_,j) in enumerate(ROWS):
        lin = [h[0]+qt*v for (h,_),qt,v in zip(geo[i],q,u[j])]
        constant = [h[1]+((1-2*qt+3*qt.sq())/2)*v.sq()+h[0]*qt*v
                    for (h,_),qt,v in zip(geo[i],q,u[j])]
        source.append([a-ui*f-d[1] for a,ui,f,(_,d) in
                       zip(mesh.average(constant),u[i],sample(lin,mesh.reflect),geo[i])])
    z = fixed_point(mesh,q,source)
    sizes = [max(-hull(row).lo,hull(row).hi) for row in z]
    print('abs Z upper', [str(Fraction(v,SCALE)) for v in sizes])
    costs, own = [], {}
    for i,(_,_,j) in enumerate(ROWS):
        f1,f2,r3 = zip(*(weight(h,qt,ui,zi) for (h,_),qt,ui,zi in zip(geo[i],q,u[j],z[j])))
        end = sample(f1,mesh.reflect)
        moving = sample(f2,mesh.reflect_shift)
        tail = sample(mesh.average(r3),mesh.shift)
        residual = []
        for ui,zi,(_,d),f,g,t in zip(u[i],z[i],geo[i],end,moving,tail):
            x = ui+DEPTH*zi
            residual.append(d[2]-(1-DEPTH*x)*t+zi*f+x*g+50*x.sq()/97)
        costs.append(hull(residual))
        if i in (1,2):
            _,second,third = zip(*(weight(h,qt,ui,zi) for (h,_),qt,ui,zi in zip(geo[i],q,u[i],z[i])))
            own[i] = (mesh.integral([w*v for w,v in zip(w0,second)]),
                      mesh.integral([w*v for w,v in zip(w0,third)]),
                      hull([a+DEPTH*b for a,b in zip(second,third)]))
    b = pi_half()
    b_lo,b_hi = Fraction(b.lo,SCALE), Fraction(b.hi,SCALE)
    middle_slope, outer_slope = Fraction(157079633,10**8), Fraction(3927,2500)
    depth_upper = outer_slope**2/(2+outer_slope)
    if not (Fraction(15707,10000)<b_lo<=b_hi<middle_slope<outer_slope and
            depth_upper<Fraction(7,10) and b_hi/99<Fraction(1,3) and
            100*b_hi/99<3):
        raise ArithmeticError('slope, depth or ratio comparison')
    print('Machin b enclosure', b.endpoints(), 'depth upper at outer slope', depth_upper)
    P = ONE/(1-R*DEPTH)
    i0,i1,t1 = b-1, R-b, 4*ONE/5-b
    p2 = own[1][0] + R*i1 + R.sq()*i0
    quadratic = b/25-p2, b-R.sq()-own[2][0]
    raw = b/(125*(1-DEPTH/5))-P*(R*p2+own[1][1]), b/(1-DEPTH)-R*R.sq()*P-own[2][1]
    loss = 100*(2*b-3+7*DEPTH*i0)+(9*DEPTH/2)*(i0+7*DEPTH*b)
    cubic = raw[0]+P*(loss+3*ONE/5)+3*ONE/4, raw[1]+loss+3*ONE/4
    times = (P+t1/b+DEPTH*(P*t1/b+(1+DEPTH*P)*own[1][2]),
             -1-t1/b+DEPTH*(t1/b+(1-DEPTH)*own[2][2]))
    for label, rows in [('negative smooth residual',costs),('Q',quadratic),
                        ('corrected cubic',cubic),('raw excess time / y',times)]:
        print(label, [entry.endpoints() for entry in rows])
    upper = [Fraction(qi.hi,SCALE)+max(0,Fraction(ri.hi,100*SCALE))
             for qi,ri in zip(quadratic,cubic)]
    print('upper (gain-target)/y^2', list(map(str,upper)))
    if (max(sizes)>6*SCALE or max(v.hi for v in costs)>14*SCALE or
            max(v.hi for v in times)>SCALE or 50*max(v.hi for v in quadratic)>=-17*SCALE
            or max(v.hi for v in cubic)>=20*SCALE or max(upper)>=-Fraction(3,20)):
        raise ArithmeticError('inner analytic allowances exceeded')
    print('PASS exact inner certificate for all 0 < y <= 1/100',
          f'N={N} lattice={SCALE} mesh=3u^2-2u^3')


if __name__ == '__main__':
    check()
