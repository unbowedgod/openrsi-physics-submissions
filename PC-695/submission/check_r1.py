"""Exact algebra for the PC-695 Round 1 analytic partial, using SymPy."""

import sympy as sp


def equal(left, right):
    if sp.cancel(left - right) != 0:
        raise ArithmeticError(f"identity failed: {left} != {right}")


def check_transfer():
    x, y, b, c, k, lam, mu = sp.symbols("x y b c k lambda mu", real=True)
    a2 = x**2 + y**2
    b2 = b**2 + c**2
    total = a2 + b2
    g = -(c * (x**2 - y**2) - 2 * b * x * y) / total
    variables = (x, y, b, c)
    gradient = [sp.diff(g, v) for v in variables]

    def directional(vector):
        return sum(d * v for d, v in zip(gradient, vector))

    equal(directional((lam*x, lam*y, -mu*b, -mu*c)),
          (-mu + 2*(mu+lam)*b2/total)*g)
    triad = (k*(x*c-y*b), -k*(x*b+y*c), 2*k*x*y, -k*(x**2-y**2))
    equal(directional(triad), k*a2*(a2-2*b2)/total)
    # Joint rotation puts a on the real axis without changing gradient norms.
    ax, ay, bx, by = [entry.subs(y, 0) for entry in gradient]
    denom = x**2 + b2
    equal(4*x**2*b2/denom**2 - ax**2 - ay**2,
          4*x**2*c**2*(denom**2-b2**2)/denom**4)
    equal(x**4/denom**2 - bx**2 - by**2, 4*x**6*c**2/denom**4)
    # Tail slack with z=H3/H2 and R=mu3/mu2 >= 1.
    z, ratio = sp.symbols("z R", positive=True)
    slack = (1+1/(4*ratio))*(1+(ratio-1)*z**2) - (1+z-z**2)
    equal(slack, (2*ratio*z-1)**2/(4*ratio)+(ratio-1)*z**2/(4*ratio))
    print("complex triad, linear derivative, gradient and tail identities: PASS")


def check_interval():
    x, z, h = sp.symbols("x z h")
    r2 = (x-1)/(4*(4-x))
    r3 = (x-1)/(9*(9-x))
    m = 3*r2 + 3*r3/4
    d = (1-m)**2 - 4*r3
    bound = sp.factor(2*(1+r2)*4*(4-x)*(x-1)/(x**3*d))
    end = sp.Rational(31, 20)**2
    if not (r2.subs(x,end) < 1 and m.subs(x,end) < 1 and d.subs(x,end) > 0):
        raise ArithmeticError("parameter interval failed")
    # For rational functions nonzero denominators already follow from d>0.
    # The numerator of U' is positive on [1,end] by x=(1+end*z)/(1+z).
    num, den = sp.fraction(sp.cancel(sp.diff(bound, x)))
    lift = sp.Poly(sp.cancel((1+z)**sp.degree(num,x)*
                             num.subs(x,(1+end*z)/(1+z))), z)
    if den.subs(x,1) <= 0 or not all(t > 0 for t in lift.all_coeffs()):
        raise ArithmeticError("monotonicity certificate failed")
    equal(bound.subs(x, sp.Rational(9,4)), sp.Rational(211680,13931))
    equal(sp.series(bound.subs(x,(1+h)**2), h, 0, 3).removeO(),
          48*h-sp.Rational(698,3)*h**2)
    print("continuous interval [1,31/20]: PASS; U increasing; exact endpoint D =",
          sp.factor(d.subs(x,end)))
    for length in map(sp.Rational, ["1", "101/100", "5/4", "7/5", "3/2", "31/20"]):
        print(f"L={length}: U={bound.subs(x,length**2)}")


def check_steady_branch():
    # Independently substitute the reported coefficients in the sine residual
    # of v*v_y + v_yy + epsilon*v_yyyy. Higher harmonics start at their
    # harmonic order and cannot contribute to these five coefficient tests.
    t, delta, h = sp.symbols("t delta h")
    b = -sp.Rational(1,24)
    c = sp.Rational(1,1152)
    b4 = -sp.Rational(5,4608)
    e2, e4 = -sp.Rational(1,48), -sp.Rational(31,55296)
    epsilon = 1+e2*t**2+e4*t**4
    modes = {1:t, 2:b*t**2+b4*t**4, 3:c*t**3}
    for mode, order in [(2,2),(1,3),(3,3),(2,4),(1,5)]:
        residual = (epsilon*mode**4-mode**2)*modes[mode]
        for i, vi in modes.items():
            for j, vj in modes.items():
                weight = int(i+j == mode) + int(i-j == mode) - int(j-i == mode)
                residual += sp.Rational(weight*j,2)*vi*vj
        equal(sp.expand(residual).coeff(t,order), 0)
    t2 = -delta/e2 - e4*delta**2/e2**3
    energy = sp.series((1-delta)*(t2+b**2*t2**2)/2, delta,0,3).removeO()
    equal(energy, 24*delta-53*delta**2)
    equal(sp.series(energy.subs(delta,1-(1+h)**-2),h,0,3).removeO(),
          48*h-284*h**2)
    print("five steady Fourier coefficients: PASS; branch energy = 48*h-284*h^2+O(h^3)")


def check_heat_constant():
    # Use 8/3 < e < 11/4 in the analytic heat estimate.
    if not (6*324*sp.Rational(11,4)**2 < sp.Rational(49,2)**3
            and sp.Rational(8,3)**2 > 7 and 7*sp.Rational(49,2)**2 < 4202):
        raise ArithmeticError("heat constant rounding failed")
    print("all-period high-pass coefficient < 4202: PASS")


def check_steady_witness():
    """Newton contraction on real sine coefficients in infinite-dimensional l1."""
    length = sp.Rational(59733427, 50000000)
    eps = length**-2
    numerators = [
        2967298071177988367, -587833961363351835, 54405052205071970,
        -4081698789334245, 266671506259475, -16058248621844, 913582695968,
        -49867917344, 2637341344, -136047746, 6878072, -341995, 16769, -813,
    ]
    nhead = len(numerators)
    center = [sp.Rational(v, 10**18) for v in numerators]

    def coeff(n):
        return center[n-1] if 1 <= n <= nhead else sp.S.Zero

    def diagonal(n):
        return eps*n**3-n

    def dq(n, j):
        # Derivative of the quadratic convolution at the center, output n,
        # input unit vector j. Values of coeff outside [1,nhead] are zero.
        return (coeff(n-j) - coeff(n+j) - coeff(j-n))/2

    def jacobian(n, j):
        return dq(n,j) + (diagonal(n) if n == j else 0)

    head = sp.Matrix(nhead, nhead, lambda i,j: jacobian(i+1,j+1))
    head_inverse = head.inv()
    identity = sp.eye(nhead)
    if head_inverse*head != identity:
        raise ArithmeticError("head inverse failed")
    tail_inverse = 1/diagonal(nhead+1)
    inverse_norm = max([tail_inverse] +
                       [sum(abs(v) for v in head_inverse.col(j)) for j in range(nhead)])

    def preconditioned_norm(values):
        low = head_inverse*sp.Matrix(values[:nhead])
        return (sum(abs(v) for v in low) +
                sum(abs(v)/diagonal(n) for n,v in enumerate(values[nhead:],nhead+1)))

    residual = []
    for n in range(1,2*nhead+1):
        sums = sum(coeff(j)*coeff(n-j) for j in range(1,n))
        differences = sum(coeff(j)*coeff(n+j) for j in range(1,nhead+1))
        quadratic = (sums-2*differences)*sp.Rational(1,4)
        equal(quadratic, sum(dq(n,j)*coeff(j) for j in range(1,nhead+1))/2)
        residual.append(diagonal(n)*coeff(n)+quadratic)
    defect = preconditioned_norm(residual)
    # j>2*nhead only couples to tail rows, where the diagonal cancels.
    slope = sum(abs(v) for v in center)*tail_inverse
    for j in range(1,2*nhead+1):
        low = -head_inverse*sp.Matrix([jacobian(n,j) for n in range(1,nhead+1)])
        if j <= nhead:
            low[j-1] += 1
        high_sum = sum(abs(dq(n,j))/diagonal(n) for n in range(nhead+1,j+nhead+1))
        slope = max(slope, sum(abs(v) for v in low)+high_sum)
    radius = sp.Rational(1,10**16)
    lip = slope+inverse_norm*radius
    if not (defect < radius/2 and lip < sp.Rational(1,10) and defect+lip*radius < radius):
        raise ArithmeticError(f"contraction failed Y={defect.evalf()}, q={lip.evalf()}")
    energy = eps*sum(v**2 for v in center)/2
    error = eps*(max(abs(v) for v in center)*radius+radius**2/2)
    lower = sp.Rational("3.206688662879450")
    upper = sp.Rational("3.206688662879452")
    if not (lower < energy-error <= energy+error < upper):
        raise ArithmeticError("energy enclosure failed")
    print("steady witness: Y < 5e-17, derivative norm < 1/10, l1 radius = 1e-16")
    print("3.206688662879450 < steady mean energy < 3.206688662879452: PASS")


if __name__ == "__main__":
    check_transfer()
    check_interval()
    check_steady_branch()
    check_heat_constant()
    check_steady_witness()
    print("PASS (local exact algebra and steady-wave certificate; no official Lean verdict)")
