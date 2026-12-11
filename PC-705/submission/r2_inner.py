"""Independent scalar interval check of Jin's small-depth bounds. Python stdlib only."""

from fractions import Fraction as F
from math import isqrt
import time

from r2_replay import one_cpu, peak_bytes


DEN = 1 << 39
N = 4111
STEPS = 30


class I:
    """Closed dyadic interval. All internal endpoints are unbounded Python integers."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.lo + DEN*b, self.hi + DEN*b)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            x, y = self.lo*b, self.hi*b
            return I(min(x, y), max(x, y))
        products = self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi
        return I(min(products)//DEN, -(-max(products)//DEN))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int) and b > 0:
            return I(self.lo//b, -(-self.hi//b))
        if b.lo <= 0:
            raise ValueError("nonpositive divisor")
        return self * I(DEN**2//b.hi, -(-DEN**2//b.lo))

    def square(self):
        val = self.lo**2, self.hi**2
        lower = 0 if self.lo <= 0 <= self.hi else min(val)
        return I(lower//DEN, -(-max(val)//DEN))

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("negative radicand")
        return I(isqrt(self.lo*DEN), isqrt(self.hi*DEN) + 1)

    def record(self):
        return [str(F(self.lo, DEN)), str(F(self.hi, DEN))]


ONE = I(DEN, DEN)
TWO_FIFTHS = 2*ONE/5
Y = I(0, (DEN+99)//100)
TAU, SIG, SOURCE = (1, 1, -1, -1), (-1, 1, -1, 1), (2, 0, 3, 1)


def hull(values):
    return I(min(v.lo for v in values), max(v.hi for v in values))


def atan_interval(n):
    approx = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(15))
    error = F(1, 31*n**31)
    return I((DEN*(approx-error)).__floor__(), (DEN*approx).__ceil__())


def rational_model(top, bottom):
    """Recover the jet and cubic remainder by equating denominator coefficients."""
    def polynomial(factors):
        return factors[0]+factors[1], factors[0]*factors[1]
    n1, n2 = polynomial(top)
    d1, d2 = polynomial(bottom)
    a = n1-d1
    b = n2-d2-d1*a
    denom = (1+Y*bottom[0])*(1+Y*bottom[1])
    r = -(d1*b+d2*(a+Y*b))/denom
    return a, b, r


def geometry(i, x):
    zero, fifth, sixth = 0*ONE, -ONE/5, -6*ONE/5
    pos, neg = fifth-x, x-1
    if SIG[i] == 1:
        h = rational_model((fifth, sixth), (pos, pos))
    else:
        h = rational_model((-ONE, zero), (neg, neg))
    num, den = (
        ((fifth, zero), (sixth, pos)),
        ((fifth, fifth), (-ONE, pos)),
        ((-ONE, -ONE), (fifth, neg)),
        ((sixth, -ONE), (neg, zero)),
    )[i]
    return h, rational_model(num, den)


def circle(x):
    # Intersect with the mathematical domain before taking the square root.
    z = 1-x.square()
    return I(max(0, z.lo), max(0, z.hi)).sqrt()


def indices(x):
    # Include both touching cells at an exact boundary; clip at 0 and 1.
    return max(0, (x.lo*N-1)//DEN), min(N-1, x.hi*N//DEN)


def evaluate(array, spans):
    return [hull(array[lo:hi+1]) for lo, hi in spans]


def average(array, circles):
    values = evaluate(array, circles)
    result = [None]*N
    lo = hi = 0
    right = values[-1]
    for k in range(N-1, -1, -1):
        lo += values[k].lo
        hi += values[k].hi
        left = I(lo, hi)/(N-k)
        # Partial first-cell length varies. Each endpoint of its enclosure
        # is a ratio of affine functions with denominator of constant sign.
        result[k] = hull((left, right))
        right = left
    return result


def weight(h, q, u, z):
    """Expand (1-w)^(-1/2) in w rather than differentiating in theta."""
    h1, h2, hr = h
    p = 1-2*q
    x = u+Y*z
    w1, w2 = 2*q*u, 2*q*z+p*u.square()
    w3 = p*z*(2*u+Y*z)
    v = 2*q*x+Y*p*x.square()       # w/y
    w = Y*v
    pivot = 1-hull((0*ONE, w))
    lagrange = (5*ONE/16)/(pivot.square()*pivot*pivot.sqrt())
    s1 = w1/2
    s2 = w2/2+3*w1.square()/8
    sr = w3/2+3*(v+w1)*(w2+Y*w3)/8+v*v.square()*lagrange
    exact_s = ONE/(1-w).sqrt()
    remainder = hr*exact_s+(1+Y*(h1+Y*h2))*sr+h1*s2+h2*(s1+Y*s2)
    return h1+s1, h2+s2+h1*s1, remainder


def certificate():
    radius = [I(k*DEN//N, -(-((k+1)*DEN)//N)) for k in range(N)]
    c = [circle(t) for t in radius]
    circles = list(map(indices, c))
    windows = []
    for t in radius:
        # m=s+(1-s)*theta, |theta|<=.03; monotone endpoints in s.
        lo = t.lo*103-3*DEN
        hi = t.hi*97+3*DEN
        windows.append(I(max(0, lo//100), min(DEN, -(-hi//100))))
    near = list(map(indices, windows))
    near_circle = [indices(circle(t)) for t in windows]
    q = [I(k*DEN//(N+k), -(-((k+1)*DEN)//(N+k+1))) for k in range(N)]
    kappa = [(1-2*x+3*x.square())/2 for x in q]
    w0 = [((1-t)/(1+t)).sqrt() for t in radius]
    u = [[-TWO_FIFTHS*(tau*(2+3*t)+sig*t*(1+t)/(1+ct)) for t, ct in zip(radius,c)]
         for tau, sig in zip(TAU,SIG)]
    gh, gd, source = [], [], []
    for i, j in enumerate(SOURCE):
        h, d = zip(*(geometry(i,t) for t in radius))
        gh.append(h)
        gd.append(d)
        base = [hh[1]+k*z.square()+hh[0]*qq*z for hh, k, z, qq in zip(h,kappa,u[j],q)]
        first = [hh[0]+qq*z for hh, qq, z in zip(h,q,u[j])]
        source.append([ab-ui*fc-dd[1] for ab,ui,fc,dd in
                       zip(average(base,circles),u[i],evaluate(first,circles),d)])
    bound = 2*max(abs(v) for row in source for t in row for v in (t.lo,t.hi))
    z = [[I(-bound,bound)]*N for _ in range(4)]
    for _ in range(STEPS):
        z = [[s+b for s,b in zip(row,average([p*t for p,t in zip(q,z[j])],circles))]
             for row,j in zip(source,SOURCE)]

    residuals, own = [], {}
    for i,j in enumerate(SOURCE):
        f1, f2, f3 = zip(*(weight(h,qq,a,b) for h,qq,a,b in zip(gh[i],q,u[j],z[j])))
        endpoint = evaluate(f1,circles)
        moving = evaluate(f2,near_circle)
        tail = evaluate(average(f3,circles),near)
        err = []
        for a,b,d,f,e,r in zip(u[i],z[i],gd[i],endpoint,moving,tail):
            x = a+Y*b
            err.append(-(1-Y*x)*r+b*f+x*e+d[2]+50*x.square()/97)
        residuals.append(hull(err))
        if i in (1,2):
            _, second, third = zip(*(weight(h,qq,a,b) for h,qq,a,b in zip(gh[i],q,u[i],z[i])))
            def integral(values):
                return sum((w*v for w,v in zip(w0,values)),0*ONE)/N
            own[i] = integral(second),integral(third),hull([a+Y*b for a,b in zip(second,third)])

    b = 8*atan_interval(5)-2*atan_interval(239)
    r = 6*ONE/5
    ratio = ONE/(1-r*Y)
    i0, i1, t1 = b-1, r-b, 4*ONE/5-b
    p2 = own[1][0]+r*i1+r.square()*i0
    quadratic = b/25-p2, b-r.square()-own[2][0]
    raw = (b/125/(1-Y/5)-ratio*(r*p2+own[1][1]),
           b/(1-Y)-r*r.square()*ratio-own[2][1])
    correction = 100*(2*b-3+7*Y*i0)+(9*Y/2)*(i0+7*Y*b)
    cubic = raw[0]+ratio*(correction+3*ONE/5)+3*ONE/4, raw[1]+correction+3*ONE/4
    # (C/beta)*int(B/c); (1-y/5)/(1-6y/5) = 1+y*ratio.
    times = ((4*ONE/5)/b+Y*(r*ratio+ratio*t1/b+(1+Y*ratio)*own[1][2]),
             -(4*ONE/5)/b+Y*(t1/b+(1-Y)*own[2][2]))
    sizes = [max(-hull(row).lo,hull(row).hi) for row in z]
    print(f"grid={N} dyadic_bits={DEN.bit_length()-1} iterations={STEPS} y=[0,1/100]")
    print("Z_abs_upper",[str(F(v,DEN)) for v in sizes])
    for name, values in [("negative_cost_residual",residuals),("gain_quadratic",quadratic),
                         ("gain_cubic_upper_bound",cubic),("time_excess_per_depth",times)]:
        print(name,[v.record() for v in values])
    if (max(sizes)>6*DEN or max(v.hi for v in residuals)>14*DEN
            or any(50*v.hi >= -17*DEN for v in quadratic)
            or max(v.hi for v in cubic)>=20*DEN or max(v.hi for v in times)>=DEN):
        raise ArithmeticError("inner bounds do not certify the analytic allowances")
    coefficients = [F(q.hi,DEN)+max(0,F(r.hi,100*DEN)) for q,r in zip(quadratic,cubic)]
    if max(coefficients) >= -F(3,20):
        raise ArithmeticError("pairwise margin")
    print("gain_minus_target_over_y_squared_upper",list(map(str,coefficients)))
    print("PASS both gain differences < -(3/20)*y^2 for 0<y<=1/100, using analytic transfer")


if __name__ == "__main__":
    cpu = one_cpu()
    begin, clock = time.perf_counter(), time.process_time()
    certificate()
    print(f"logical_cpu={cpu} wall_s={time.perf_counter()-begin:.3f} "
          f"cpu_s={time.process_time()-clock:.3f} peak_working_set_bytes={peak_bytes()}")
