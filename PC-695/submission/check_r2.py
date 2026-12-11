"""Independent, single-threaded PC-695 Round 2 checks. Python standard library."""

from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction as F
from math import comb, isqrt


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def upper_sqrt(value, scale=10**9):
    """Strict rational upper bound, including for an exact square."""
    floor_square = (value.numerator * scale**2) // value.denominator
    return F(isqrt(floor_square) + 1, scale)


def rate_ratio(x, j):
    return (x - 1) / (j*j * (j*j - x))


def derivative_ratio(x, j):
    return F(j*j-1, j*j) / (j*j-x)**2


def old_m(x):
    return 3 * rate_ratio(x, 2) + F(3, 4) * rate_ratio(x, 3)


def old_d(x):
    return (1-old_m(x))**2 - 4*rate_ratio(x, 3)


def prefactor(x):
    return 6*(5-x)*(x-1)/x**3


def check_old_bound():
    end = F(31, 20)**2
    require(old_m(end) < 1 and rate_ratio(end, 2) < 1, "R1 rate conditions")
    require(old_d(end) == F(4376480419, 421285705932), "R1 denominator")
    require(prefactor(F(9, 4))/old_d(F(9, 4)) == F(211680, 13931), "R1 cap")
    # Certify the sign of the quotient derivative on closed intervals.
    for i in range(128):
        lo = 1 + (end-1)*F(i, 128)
        hi = 1 + (end-1)*F(i+1, 128)
        first = hi**2 - 12*hi + 15
        first *= old_d(lo) if first < 0 else old_d(hi)
        md = 3*derivative_ratio(lo, 2) + F(3, 4)*derivative_ratio(lo, 3)
        minus_dd = 2*(1-old_m(hi))*md + 4*derivative_ratio(lo, 3)
        require(first + lo*(5-hi)*(lo-1)*minus_dd > 0, "R1 monotonicity")
    print("R1 monotonicity: 128 closed rational cells; endpoint D and 3/2 cap exact")


def check_finite_periods():
    # For lo <= x=L^2 <= hi both error terms grow with x before tangency.
    ranges = [(F(3, 2), F(15, 2)), (F(31, 20), F(10)), (F(8, 5), F(33, 2)),
              (F(5, 3), F(93)), (F(169, 100), F(860))]
    left = F(1)
    for right, cap in ranges:
        ncells = 256
        for i in range(ncells):
            lo = (left + (right-left)*F(i, ncells))**2
            hi = (left + (right-left)*F(i+1, ncells))**2
            r, s, v = (rate_ratio(hi, j) for j in (2, 3, 4))
            p_upper = 6*(5-lo)*(hi-1)/lo**3
            d = upper_sqrt(p_upper/cap)
            a = (1-2*r)/(1+r)
            b = 3*r/(1+r)**2
            c_upper = 2*upper_sqrt(s+r*v) + upper_sqrt(r*s)
            require(r < 1 and a > d and 4*(a-d)*(b+d/2) > c_upper**2,
                    f"new interval bound at L^2 in [{lo}, {hi}]")
        print(f"all data, 1 <= L <= {right}: M(L) < {cap} ({ncells} added cells)")
        left = right


def plus_minus_convolution(left, right):
    """Polarized sine residual from cos(i-j)x - cos(i+j)x in 2 sin(ix)sin(jx)."""
    out = defaultdict(int)
    for i, a in left.items():
        for j, b in right.items():
            term = a*b/4
            out[i+j] += term
            if i != j:
                out[abs(i-j)] -= term
    return out


def branch_series():
    # w_yyyy+(1+delta)w_yy+w*w_y=0; w_1=t, delta=L^2-1.
    modes = {1: {1: F(1)}}
    delta = {0: F(0)}
    for deg in range(2, 8):
        quad = defaultdict(F)
        for j in range(1, deg):
            term = plus_minus_convolution(modes[j], modes[deg-j])
            for n, value in term.items():
                quad[n] += value
        delta[deg-1] = quad[1]
        modes[deg] = {}
        for n in range(2, deg+1):
            shift = sum(delta[j] * modes[deg-j].get(n, 0) for j in range(1, deg))
            val = (n*shift-quad[n])/(n**3-n)
            if val:
                modes[deg][n] = val
    require(all(delta[j] == 0 for j in (1, 3, 5)), "branch parity")
    # Revert delta(z) at delta=2h+h^2, z=t^2, up to h^3.
    d1, d2, d3 = (delta[j] for j in (2, 4, 6))
    z1 = 2/d1
    z2 = (1-d2*z1**2)/d1
    z3 = -(2*d2*z1*z2 + d3*z1**3)/d1
    def energy_coef(deg):
        return sum(a*modes[deg-j].get(n, 0) for j in range(1, deg)
                   for n, a in modes[j].items())/2
    e1, e2, e3 = (energy_coef(j) for j in (2, 4, 6))
    torus = [0, e1*z1, e1*z2+e2*z1**2, e1*z3+2*e2*z1*z2+e3*z1**3]
    physical = [sum((-1)**j*comb(5+j,5)*torus[i-j] for j in range(i+1))
                for i in (1,2,3)]
    require(physical == [48, -284, F(14434, 15)], "physical onset coefficients")
    print("delta coefficients at t^2,t^4,t^6:", d1, d2, d3)
    print("physical M(1+h) coefficients:", *physical)


def block_inverse(matrix):
    """Exact Gauss-Jordan for the verifier, decimal arithmetic only in seed discovery."""
    n = len(matrix)
    rows = [list(row) + [int(i == j) for j in range(n)] for i, row in enumerate(matrix)]
    for j in range(n):
        pivot = max(range(j, n), key=lambda i: abs(rows[i][j]))
        rows[j], rows[pivot] = rows[pivot], rows[j]
        divisor = rows[j][j]
        require(bool(divisor), "singular head")
        rows[j] = [v/divisor for v in rows[j]]
        for i in range(n):
            if i != j:
                multiple = rows[i][j]
                rows[i] = [v-multiple*w for v, w in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def residual_column(center, eps, j):
    unit = {j: type(eps)(1)}
    column = {n: 2*w for n, w in plus_minus_convolution(center, unit).items()}
    column[j] = column.get(j, 0) + eps*j**3-j
    return column


def residual(center, eps):
    out = plus_minus_convolution(center, center)
    for j, v in center.items():
        out[j] += (eps*j**3-j)*v
    return out


def head_matrix(center, eps, size):
    columns = [residual_column(center, eps, j) for j in range(1, size+1)]
    return [[col.get(i, 0) for col in columns] for i in range(1, size+1)]


def new_center(eps):
    # This numerical discovery can safely return any rational candidate.
    # Every conclusion below tests the resulting rational residual and infinite tail.
    with localcontext() as ctx:
        ctx.prec = 58
        dec = Decimal(eps.numerator)/Decimal(eps.denominator)
        size = 26
        center = {n: Decimal(0) for n in range(1, size+1)}
        center[1] = Decimal(3)
        center[2] = Decimal('-0.6')
        for _ in range(8):
            inv = block_inverse(head_matrix(center, dec, size))
            err = residual(center, dec)
            for n, row in enumerate(inv, 1):
                center[n] -= sum(entry*err[j] for j, entry in enumerate(row, 1))
        return {n: F(round(v*10**36), 10**36) for n, v in center.items()}


def rational_enclosure(center, eps, head):
    # Independently precondition the full equations with a smaller dense head.
    width = max(center)
    inv = block_inverse(head_matrix(center, eps, head))
    require(all(isinstance(v, F) for row in inv for v in row), "inexact preconditioner")
    def apply(vec):
        out = {i: sum(entry*vec.get(j, 0) for j, entry in enumerate(row, 1))
               for i, row in enumerate(inv, 1)}
        out.update({i: v/(eps*i**3-i) for i, v in vec.items() if i > head})
        return out
    def norm(vec):
        return sum(abs(v) for v in vec.values())
    tail = head+1
    inv_norm = max(max(sum(abs(row[j]) for row in inv) for j in range(head)),
                   1/(eps*tail**3-tail))
    parameter_norm = max(max((j+1)**3*sum(abs(row[j]) for row in inv) for j in range(head)),
                         1/(eps-F(1,tail**2)))
    defect = norm(apply(residual(center, eps)))
    last = width+head
    tail_slack = norm(center)/(eps*tail**3-tail)
    slopes = []
    for j in range(1, last+1):
        column = apply(residual_column(center, eps, j))
        column[j] -= 1
        slopes.append(norm(column))
    slope = max(*slopes, tail_slack)
    motion = norm(apply({n: n**3*v for n, v in center.items()}))
    return defect, slope, inv_norm, parameter_norm, motion


def digits(value, places, upper=False):
    scale = 10**places
    n = (value*scale)//1 + int(upper)
    return f"{n//scale}.{n%scale:0{places}d}"


def energy_box(c, eps, rad):
    ec = eps*sum(a*a for a in c.values())/2
    err = eps*(max(abs(a) for a in c.values())*rad+rad**2/2)
    return ec-err, ec+err


def check_wave():
    period = F(59733427, 50000000)
    eps = 1/period**2
    old_numbers = [2967298071177988367, -587833961363351835, 54405052205071970,
                   -4081698789334245, 266671506259475, -16058248621844, 913582695968,
                   -49867917344, 2637341344, -136047746, 6878072, -341995, 16769, -813]
    old = {j: F(v, 10**18) for j, v in enumerate(old_numbers, 1)}
    center = new_center(eps)
    head = 5
    for name, c, radius in (("R1", old, F(1,10**16)), ("R2", center, F(1,10**32))):
        defect, slope, bnorm, knorm, motion = rational_enclosure(c, eps, head)
        q = slope + bnorm*radius
        require(q < 1 and defect+q*radius < radius, name+" ball")
        elo, ehi = energy_box(c, eps, radius)
        require(F("3.206688662879450") < elo and ehi < F("3.206688662879452"),
                name+" strict decimal")
        print(f"{name} radius {radius}; Y < {digits(defect,34,True)}, q < {digits(q,6,True)}")
        print(f"{name} energy: [{digits(elo,27)}, {digits(ehi,27,True)}]")
        if name == "R1":
            require(residual(c, eps)[28] == c[14]**2/4 > 0, "outer residual row")
            require(defect > F(1,10**17), "smaller R1 radius should fail")
        else:
            require(ehi < F("3.206688662879451"), "rounding at the R1 length")
    print("negative controls: R1 tail row 28 nonzero; R1 radius 1e-17 fails; E0 < 3.206688662879451")
    separation = sum(abs(v-old.get(n, 0)) for n, v in center.items())
    require(separation + radius < F(1,10**16), "the two certificates must label the same wave")
    print("R2 ball inside R1 ball; center distance <", digits(separation,20,True))
    # Fixed preconditioner B at eps, with norm K for B diag(n^3). Uniform tube.
    spread, rad = F(1, 400), F(1, 20)
    lip = slope + bnorm*rad + knorm*spread
    require(lip < 1 and defect+motion*spread+lip*rad < rad, "continuation tube")
    mass = sum(abs(v) for v in center.values()) + rad
    deriv1 = (motion + knorm*rad)/(1-lip)
    deriv2 = (bnorm*deriv1**2 + 2*knorm*deriv1)/(1-lip)
    maxeps = eps+spread
    energy_d1 = mass**2/2 + maxeps*mass*deriv1
    energy_d2 = 2*mass*deriv1 + maxeps*(deriv1**2 + mass*deriv2)
    curvature = 2*energy_d1 + 4*maxeps*energy_d2
    deriv3 = 3*(bnorm*deriv1+knorm)*deriv2/(1-lip)
    energy_d3 = 3*(deriv1**2+mass*deriv2) + maxeps*(3*deriv1*deriv2+mass*deriv3)
    require(maxeps < 1, "tube bound |k| < 1")
    third = 12*energy_d2 + 8*energy_d3
    print("tube B, K, motion, q upper:", *(digits(v,6,True) for v in (bnorm,knorm,motion,lip)))
    print("tube e'(eps), e''(eps), (e(k^2))'' upper abs:",
          *(digits(v,4,True) for v in (energy_d1,energy_d2,curvature)))
    require(2/(period*1000)+F(1,1000**2) < spread, "floor and ceiling in tube")
    print("all real L >= 1000: M(L) >= E0 -", (curvature/8).__ceil__(), "/ L^2")
    # Bracket an actual local maximum by three independent verified waves.
    # The center was discovered numerically; only these exact tests use it.
    k_mid = F("0.8370522605834079152")
    half = F(1,10**14)
    boxes = []
    for k in (k_mid-half, k_mid, k_mid+half):
        sample_eps = k*k
        require(abs(sample_eps-eps) < spread, "peak sample outside tube")
        sample = new_center(sample_eps)
        y, z, b, _, _ = rational_enclosure(sample, sample_eps, head)
        require(y+(z+b*radius)*radius < radius and z+b*radius < 1, "peak sample ball")
        distance = sum(abs(v-center[j]) for j,v in sample.items())
        require(distance+radius < rad, "sample branch identification")
        boxes.append(energy_box(sample, sample_eps, radius))
    left, mid, right = boxes
    require(mid[0] > max(left[1],right[1]), "strict interior maximum")
    # Second divided difference equals half f'' at an interior point.
    ddlo = (left[0]-2*mid[1]+right[0])/half**2
    ddhi = (left[1]-2*mid[0]+right[1])/half**2
    require(-153 < ddlo-2*half*third <= ddhi+2*half*third < -152, "local curvature")
    # Interpolation between the two endpoint energies now encloses the maximum.
    top = max(left[1],right[1]) + F(153,2)*half**2
    print("tube |(e(k^2))'''| <", third.__ceil__(), "; peak bracket curvature in (-153,-152)")
    print("unique peak in |k -", digits(k_mid,19),"| < 1e-14")
    peak_lo, peak_hi = F("3.206688662879451057613969578"), F("3.206688662879451057613969579")
    require(peak_lo < mid[0] <= top < peak_hi, "local peak decimal enclosure")
    print("local peak energy:", digits(mid[0],27), "< E* <", digits(top,27,True))
    # Prior rigorous periodic orbit: Kokubu-Wilczak-Zgliczynski, Lemma 9,
    # Newton image on p. 19. Integrating its ODE over one period gives E=2*c^2.
    prior_lo = 2*F("1.2662323370671162")**2
    prior_hi = 2*F("1.2662323370712558")**2
    require(prior_lo == F("3.20668866286890194911524676860488")
            and prior_hi == F("3.20668866288986873064537317806728"), "prior energy conversion")
    require(prior_lo < peak_lo < peak_hi < prior_hi, "position inside the prior numerical interval")
    print("2007 Newton image, E=2*c^2:", digits(prior_lo,32), "to", digits(prior_hi,32))
    # Nearest integer to k_peak*L is an allowed period count for all these L.
    k_lo, k_hi = k_mid-half-F(1,800), k_mid+half+F(1,800)
    require(k_lo > 0 and eps-spread < k_lo**2 < k_hi**2 < eps+spread, "nearest copy tube")
    large_cap = F(153,8) + third/(48*400)
    require(large_cap < 32, "large-period lower constant")
    print("all real L >= 400: M(L) >= E* - 32 / L^2")


def check_heat():
    # A Taylor upper bound with geometric tail and a strict lower partial sum.
    term = F(1)
    lo = term
    for j in range(1, 15):
        term /= j
        lo += term
    hi = lo + (term/15)/(1-F(1,16))
    for factor, cap in [(6, 4202), (4, 1830)]:
        xmax = (3*factor*hi)**2
        require(6**3*(factor*xmax)**2 < (cap*(1-1/lo**2))**3, "heat constant")
        print(f"heat extraction, cubic coefficient {factor}: cutoff constant < {cap}")


if __name__ == "__main__":
    check_old_bound()
    check_finite_periods()
    branch_series()
    check_heat()
    check_wave()
    print("PASS - independent local inequalities and steady certificate")
