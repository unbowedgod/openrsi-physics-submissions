"""Exact population fixtures for the PC-485 model-conditional result.

Run as a script with assertions enabled. The supplied inputs are small exact
examples, constructed from the model; the general arguments are in proof.md.
"""
import itertools
import math
import os
from collections import Counter
from fractions import Fraction
from functools import cache, cmp_to_key
from importlib.metadata import version

if not __debug__:
    raise RuntimeError("This verifier requires enabled assertions.")
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"

import psutil

process = psutil.Process()
process.cpu_affinity([min(process.cpu_affinity())])
if len(process.cpu_affinity()) != 1:
    raise RuntimeError("Could not restrict this run to one logical CPU.")

import sympy as sp

Q = sp.Rational
X, Y, T = sp.symbols("X Y T")


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def endpoint_table(sources, offset):
    """Marginalize a product transition matrix after mapping states to readouts."""
    states = list(itertools.product((0, 1), repeat=len(sources)))
    levels = {}
    initial = {}
    transitions = []
    for _, p, z in sources:
        transitions.append(((1-p+p*z, p*(1-z)), ((1-p)*(1-z), p+(1-p)*z)))
    for state in states:
        levels[state] = tuple(b + sum(s * d[j] for s, (d, _, _) in zip(state, sources))
                              for j, b in enumerate(offset))
        initial[state] = sp.prod(p if s else 1-p for s, (_, p, _) in zip(state, sources))
    table = Counter()
    for old, new in itertools.product(states, repeat=2):
        weight = initial[old] * sp.prod(matrix[i][j] for matrix, i, j in zip(transitions, old, new))
        table[levels[old], levels[new]] += weight
    table = {point: sp.expand(w) for point, w in table.items()}
    assert sp.expand(sum(table.values())) == 1
    return table


def increasing_labels(points):
    """Only use the order and the additions that stay in the centered finite support."""
    labels_at = {s: i for i, s in enumerate(points)}
    gaps = len(points) - 1
    rows = set()
    for i, j in itertools.combinations_with_replacement(range(1, len(points)), 2):
        k = labels_at.get(add(points[i], points[j]))
        if k is not None:
            # A label is the partial sum of its successive gaps.
            rows.add(tuple(int(l < i) + int(l < j) - int(l < k) for l in range(gaps)))
    matrix = sp.Matrix(sorted(rows)) if rows else sp.zeros(0, gaps)
    basis = matrix.nullspace()
    if not gaps:
        return [0]
    # Free coordinates in an integral solution are positive integer gaps. Rational
    # feasibility follows from the real order; enumerate an increasing box.
    kernel = sp.Matrix.hstack(*basis)
    for radius in itertools.count(1):
        for free in itertools.product(range(1, radius+1), repeat=len(basis)):
            if max(free) != radius:
                continue
            solution = list(kernel * sp.Matrix(free))
            if all(g > 0 for g in solution):
                denominator = math.lcm(*(int(g.q) for g in solution))
                return [0, *itertools.accumulate(int(g * denominator) for g in solution)]


def convolve_recovered(factors, base):
    table = {(base, base): sp.S.One}
    for jump, p, z in factors:
        off = p * (1-p) * (1-z)
        new = Counter()
        for (s, t), mass in table.items():
            sj, tj = add(s, jump), add(t, jump)
            new[s, t] += mass * (1-p-off)
            new[sj, t] += mass * off
            new[s, tj] += mass * off
            new[sj, tj] += mass * (p-off)
        table = new
    return table


def recover_table(table, order_key):
    left, right = (sorted({key[j] for key in table}, key=order_key) for j in range(2))
    if left != right:
        raise ValueError("endpoint supports or offsets differ")
    base = left[0]
    centered = [sub(s, base) for s in left]
    labels = increasing_labels(centered)
    encode = dict(zip(left, labels))
    lift = dict(zip(labels, centered))
    polynomial = sp.Poly.from_dict({(encode[s], encode[t]): w for (s, t), w in table.items()},
                                   (X, Y), domain=sp.QQ)
    _, irreducibles = polynomial.factor_list()
    found = []
    for factor, copies in irreducibles:
        k = factor.degree(X)
        cells = factor.as_dict()
        corners = ((0, 0), (k, 0), (0, k), (k, k))
        if k <= 0 or k not in lift or set(cells) != set(corners):
            raise ValueError("invalid corner support")
        scale = sum(cells.values())
        a, b, c, d = (cells[t] / scale for t in corners)
        p = b+d
        if b != c or min(a, b, c, d) <= 0:
            raise ValueError("invalid stationary probabilities")
        z = (a*d-b*c)/(p*(1-p))
        if not 0 < z < 1:
            raise ValueError("invalid persistence")
        found.extend([(lift[k], p, z)] * copies)
    if convolve_recovered(found, base) != table:
        raise ValueError("common-offset recomposition failed")
    return base, sorted(found), labels


def compare_sqrt5(a, b):
    u, v = sub(a, b)  # The scalar difference is u + v sqrt(5).
    if u * v < 0:
        return ((u > 0) - (u < 0)) * ((u*u > 5*v*v) - (u*u < 5*v*v))
    return (u+v > 0) - (u+v < 0)


def real_jump_fixture():
    theta = (-2, 1)
    sources = [(theta, Q(1, 4), Q(2, 5)), ((2, -1), Q(3, 4), Q(2, 5)),
               ((-6, 3), Q(2, 3), Q(2, 5)), ((3, -1), Q(2, 5), Q(1, 3)),
               ((-1, 0), Q(1, 5), Q(3, 4)), (theta, Q(1, 4), Q(3, 4))]
    raw_offset = (2, -1)
    table = endpoint_table(sources, raw_offset)
    base, factors, labels = recover_table(table, cmp_to_key(compare_sqrt5))
    expected = [(theta, Q(1, 4), Q(2, 5))] * 2 + [
        ((-6, 3), Q(2, 3), Q(2, 5)), ((3, -1), Q(2, 5), Q(1, 3)),
        ((1, 0), Q(4, 5), Q(3, 4)), (theta, Q(1, 4), Q(3, 4))]
    assert base == (3, -2) and factors == sorted(expected)
    assert (len(table), len(labels), 4**len(sources)) == (484, 22, 4096)
    print(f"real support (a+b*sqrt(5)) base={base} labels={labels}")
    print(f"real collisions latent={4**len(sources)} atoms={len(table)} recovered={factors}")
    shifted = {(s, add(t, (1, 0))): w for (s, t), w in table.items()}
    two_copies = endpoint_table([((1,), Q(1, 3), Q(1, 2))]*2, (0,))
    locations = [(0,), (1,), (3,)]
    relabeled = {(locations[s[0]], locations[t[0]]): w for (s, t), w in two_copies.items()}
    for invalid, message in [(shifted, "endpoint supports or offsets differ"),
                             (relabeled, "common-offset recomposition failed"),
                             (endpoint_table([((1,), Q(1, 2), -Q(1, 3))], (0,)), "invalid persistence"),
                             (endpoint_table([((1,), Q(1, 2), 0)], (0,)), "invalid corner support")]:
        try:
            recover_table(invalid, cmp_to_key(compare_sqrt5) if invalid is shifted else tuple)
        except ValueError as error:
            assert str(error) == message
        else:
            raise AssertionError(message)
    assert recover_table({((2,), (2,)): sp.S.One}, tuple)[:2] == ((2,), [])
    print("rejected shifted endpoint, artificial integer addition after relabeling, negative persistence, independent endpoints; empty count recovered")


def fixture_frame():
    early = sp.Matrix([[1, 0, 0], [0, 1, 0], [1, 1, 0]])
    rotation = sp.Matrix([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
    assert rotation * rotation.T == sp.eye(3) and rotation.det() == 1
    return early, rotation


def valuation(n):
    def integer_value(u):
        return (u & -u).bit_length() - 1
    value = Fraction(n)
    assert value != 0
    return integer_value(abs(value.numerator)) - integer_value(value.denominator)


def integer_log2(n):
    k = valuation(n)
    assert sp.S(2)**k == n
    return k


def gaussian_fixture():
    # Only this finite exact MGF decoder assumes integral levels, a denominator
    # bound and an integral covariance in units 2/log(2).
    sources = [((1, -1, 0), Q(1, 3), Q(1, 2))] * 2 + [((3, 0, 1), Q(2, 3), Q(1, 3))]
    offset = (-2, 3, -1)
    hidden = endpoint_table(sources, offset)
    assert math.lcm(*(int(w.q) for w in hidden.values())) < 2**32
    early, rotation = fixture_frame()
    frame = early.col_join(early * rotation)
    gram = frame * frame.T

    @cache
    def observed(v):
        column = sp.Matrix(v)
        quadratic = (column.T * gram * column)[0]
        return sp.S(2)**quadratic * sum(w * sp.S(2)**dot(v, a+b) for (a, b), w in hidden.items())

    dim = 6
    axes = [tuple(int(i == j) for j in range(dim)) for i in range(dim)]
    def quadratic(v):
        values = [valuation(observed(tuple(k*x for x in v))) for k in (33, 34, 35)]
        return Q(values[2]-2*values[1]+values[0], 2)
    diagonal = [quadratic(e) for e in axes]
    decoded = sp.diag(*diagonal)
    for i, j in itertools.combinations(range(dim), 2):
        decoded[i, j] = decoded[j, i] = (quadratic(add(axes[i], axes[j]))-diagonal[i]-diagonal[j])/2
    assert decoded == gram and decoded.rank() == 3
    v, c = decoded[:3, :3], decoded[:3, 3:]
    assert decoded.is_positive_semidefinite and v == decoded[3:, 3:] and v.rank() == 2 and c != c.T
    bad_covariance = sp.eye(2)
    bad_covariance[1, 1] = 2
    assert bad_covariance.is_positive_semidefinite and bad_covariance[0, 0] != bad_covariance[1, 1]
    assert not sp.Matrix([[1, 2], [2, 1]]).is_positive_semidefinite
    # A reflection on a one-dimensional row space has a proper-rotation extension.
    flip = -sp.eye(2)
    assert flip.det() == 1 and (sp.Matrix([[1, 0]]) * flip)[0] == -1

    @cache
    def corrected(v):
        column = sp.Matrix(v)
        return observed(v) / sp.S(2)**((column.T * decoded * column)[0])
    @cache
    def entry(i, j):
        return corrected((i, 0, 0, j, 0, 0))
    for size in itertools.count(1):
        hankel = sp.Matrix(size+1, size+1, lambda i, j: entry(i+j, 0))
        null = hankel.nullspace()
        if null:
            break
    relation, = null
    roots = sp.polys.polytools.real_roots(sum(w*T**i for i, w in enumerate(relation)))
    vand = sp.Matrix([[x**i for x in roots] for i in range(size)])
    inverse = vand.inv()
    masses = inverse * sp.Matrix([entry(i, 0) for i in range(size)])
    support = [[integer_log2(x)] for x in roots]
    for j in (1, 2):
        mixed = [corrected(add((i, 0, 0, 0, 0, 0), axes[j])) for i in range(size)]
        for pos, w, moment in zip(support, masses, inverse * sp.Matrix(mixed)):
            pos.append(integer_log2(moment/w))
    joint = inverse * sp.Matrix(size, size, entry) * inverse.T
    restored = {(tuple(s), tuple(t)): joint[i, j] for i, s in enumerate(support)
                for j, t in enumerate(support)}
    assert restored == hidden
    base, factors, _ = recover_table(restored, tuple)
    assert base == offset and factors == sorted(sources)
    print(f"Gaussian Sigma in units 2/log(2) V={v.tolist()} C={c.tolist()} ranks(V,Sigma)=2,3")
    print(f"Gaussian exact MGF decoder nodes={roots} support={support} joint_atoms={len(restored)} factors={factors}")
    print("Gaussian compatibility rejected unequal PSD blocks and equal indefinite blocks; reflection dilation passed")


def algebra_checks():
    a, b, c, d = sp.symbols("a b c d", nonzero=True)
    for k in range(1, 10):
        f, g = a+b*X**k, c+d*X**k
        assert sp.gcd(f, sp.diff(f, X), X) == 1
        assert sp.factor(sp.resultant(f, g, X) - (b*c-a*d)**k) == 0
    p, z = sp.symbols("p z")
    w = p*(1-p)
    off = w*(1-z)
    cells = [(0, 0, 1-p-off), (1, 0, off), (0, 1, off), (1, 1, p-off)]
    def central(i, j):
        return sum(prob*(x-p)**i*(y-p)**j for x, y, prob in cells)
    covariance = central(1, 1)
    third, two_one = central(3, 0), central(2, 1)
    fourth = central(4, 0)-3*w*w
    three_one = central(3, 1)-3*w*covariance
    two_two = central(2, 2)-w*w-2*covariance**2
    identities = [(1-p-off)*(p-off)-off**2-w*z, third-w*(1-2*p),
                  fourth-w*(1-6*w), two_one-z*third, three_one-z*fourth,
                  two_two-three_one-2*w*w*z*(1-z)]
    assert all(sp.expand(expr) == 0 for expr in identities)
    print("symbolic four-cell determinant, K3, K4, K21, K31 and Titov gap: six polynomial identities")
    print("Eisenstein constant squarefree and coefficient resultant (bc-ad)^k for k=1..9")


def noisy_cumulants(table, covariance):
    """Oracle exposing cumulants through four, calculated from Gaussian-mixture raw moments."""
    @cache
    def observed(projection):
        u = sp.Matrix(projection)
        var = (u.T * covariance * u)[0]
        raw = [sp.S.Zero] * 5
        for (s, t), weight in table.items():
            mu = dot(projection, s+t)
            moments = [1, mu]
            for k in range(1, 4):
                moments.append(mu*moments[-1]+k*var*moments[-2])
            for k, value in enumerate(moments):
                raw[k] += value * weight
        _, m1, m2, m3, m4 = map(sp.expand, raw)
        return tuple(map(sp.expand, (m1, m2-m1**2, m3-3*m1*m2+2*m1**3,
                                     m4-4*m1*m3-3*m2**2+12*m1**2*m2-6*m1**4)))
    return observed


def projected_entries(observed, u):
    nodes = (-2, -1, 0, 1, 2)
    samples = [observed(tuple(u) + tuple(g*x for x in u)) for g in nodes]
    cubic, quartic = [sp.Poly(sp.interpolate(list(zip(nodes, (row[k-1] for row in samples))), T), T)
                      for k in (3, 4)]
    return cubic.nth(0), cubic.nth(1)/3, quartic.nth(0), quartic.nth(1)/4, quartic.nth(2)/6


def normalized_line(linear):
    a, b = linear.coeff(X), linear.coeff(Y)
    if a != 0:
        return (sp.S.One, b/a)
    return (sp.S.Zero, sp.S.One)


def inverse_two(observed):
    data = []
    for t in (0, 1, -1, 3, -2):
        _, _, _, k31, k22 = projected_entries(observed, (1, t))
        data.append((t, (k22-k31)/2))
    section = sp.Poly(sp.interpolate(data, T), T)
    quartic = sum(section.nth(i)*X**(4-i)*Y**i for i in range(5))
    determinant = sp.factor(sp.hessian(quartic, (X, Y)).det())
    _, linear_factors = sp.factor_list(determinant, X, Y)
    assert len(linear_factors) == 2 and all(n == 2 for _, n in linear_factors)
    lines = sorted(normalized_line(f) for f, _ in linear_factors)
    dual = sp.Matrix(lines).T.inv()
    recovered = []
    for line, u in zip(lines, dual.tolist()):
        k3, k21, k4, k31, k22 = projected_entries(observed, u)
        z = sp.simplify(k21/k3 if k3 != 0 else k31/k4)
        v = sp.sqrt(sp.simplify((k22-k31)/(2*z*(1-z))))
        skew = sp.simplify(k3/v)
        length = sp.sqrt(sp.simplify(skew**2+4*v))
        p = sp.simplify((1-skew/length)/2)
        recovered.append((tuple(length*x for x in line), p, z))
        print(f"two-line projection={u} K3={k3} K21={k21} K4={k4} K31={k31} K22={k22} inverse={recovered[-1]}")
    print(f"quartic Hessian determinant={determinant}")
    return recovered


def two_rate_fixture():
    sources = [((2, -2), (3+sp.sqrt(3))/6, Q(3, 5)), ((0, 3), Q(1, 2), Q(1, 4))]
    offset = (-2, 1)
    frame, rotation = fixture_frame()
    early = frame[:2, :]
    def pair_covariance(lag):
        stacked = early.col_join(early*rotation**lag)
        return stacked * stacked.T
    cov = pair_covariance(1)
    data = noisy_cumulants(endpoint_table(sources, offset), cov)
    found = inverse_two(data)
    assert sorted(found) == sorted((d, sp.expand(p), z) for d, p, z in sources)
    # Use a positive known lag in explicit time units. Confirm the recovered rates
    # regenerate the stationary occupancies and the eigenvalues of the pair kernel.
    h = Q(7, 3)
    for _, p, z in found:
        alpha = -p*sp.log(z)/h
        beta = -(1-p)*sp.log(z)/h
        total_rate = sp.simplify(alpha + beta)
        assert sp.simplify(alpha / total_rate - p) == 0
        assert sp.simplify(sp.exp(-h*total_rate) - z) == 0
    print("directed rates checked at h=7/3 for both recovered occupancies and persistences")
    reconstructed_means = []
    axes = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    for j, axis in enumerate(axes):
        reconstructed_means.append(sp.simplify(data(axis)[0] - sum(p*d[j%2] for d, p, _ in found)))
    assert tuple(reconstructed_means) == offset+offset
    total = sp.Matrix(4, 4, lambda i, j: (data(add(axes[i], axes[j]))[1]
                                          - data(axes[i])[1] - data(axes[j])[1])/2)
    signal = sp.Matrix(4, 4, lambda i, j: sum(d[i%2]*d[j%2]*p*(1-p)*(1 if i//2 == j//2 else z)
                                               for d, p, z in found))
    assert (total-signal-cov).applyfunc(sp.simplify) == sp.zeros(4)
    validation = noisy_cumulants(endpoint_table([(d, p, z**2) for d, p, z in sources], offset),
                                 pair_covariance(2))
    u = (2, -3)
    _, _, _, k31, k22 = projected_entries(validation, u)
    forecast = sum((p*(1-p)*dot(u, jump)**2)**2*z**2*(1-z**2) for jump, p, z in found)
    assert sp.simplify(forecast) == Q(360559, 4096)
    assert sp.simplify((k22-k31)/2-forecast) == 0
    print(f"recovered offset={reconstructed_means[:2]} and all 10 pair covariance entries; held-out D_2h(2,-3)={sp.simplify(forecast)}")


def channel_witness():
    families = [[(3, 1), (1, 2)], [(3, 2), (1, -1)]]
    z = Q(3, 7)
    scalar = []
    cumulants = []
    for family in families:
        sources = [(tuple(2*x for x in d), Q(1, 2), z) for d in family]
        offset = tuple(-sum(col) for col in zip(*family))
        table = endpoint_table(sources, offset)
        marginal = [Counter(), Counter()]
        for (s, t), w in table.items():
            for i in range(2):
                marginal[i][s[i], t[i]] += w
        scalar.append(marginal)
        observed = noisy_cumulants(table, sp.zeros(4))
        def at_direction(t):
            return observed((1, t, 0, 0))[3]
        k = sp.Poly(sp.interpolate([(t, at_direction(t)) for t in range(5)], T), T)
        cumulants.append(k.nth(1)/4)
        assert sp.Matrix(family).T * sp.Matrix(family) == sp.Matrix([[10, 5], [5, 5]])
    assert scalar[0] == scalar[1] and cumulants == [-58, -106]
    print(f"matched scalar pair laws and Gram [[10,5],[5,5]]; polarization Kxxxy={cumulants}")

    # Keep rates strictly unequal in each model. Give Gaussian axes the
    # complementary OU rates, making the entire observed covariance identical.
    z, other = Q(2, 5), Q(3, 4)
    low, late4 = [], []
    for zx, zy in [(z, other), (other, z)]:
        sources = [((2, 0), Q(1, 2), zx), ((0, 2), Q(1, 2), zy)]
        cross = sp.diag(zy, zx)
        covariance = sp.eye(2).row_join(cross).col_join(cross.row_join(sp.eye(2)))
        observed = noisy_cumulants(endpoint_table(sources, (-1, -1)), covariance)
        # Four coordinates; interpolation on this grid separates forms through degree three.
        low.append([observed(v)[:3] for v in itertools.product((-1, 0, 1, 2), repeat=4)])
        late4.append(projected_entries(observed, (1, 0))[3])
    assert low[0] == low[1] and late4 == [-2*z, -2*other]
    print(f"strictly unequal rate swap: all orders 1..3 agree on pair, one-late Kxxxx={late4}")


def symmetric_powers(columns, k):
    return sp.Poly(sum((a*X+b*Y)**(2*k) for a, b in columns), X, Y)


def projective_kernel(top, m):
    moments = [top.coeff_monomial(X**(2*m-i)*Y**i) / math.comb(2*m, i) for i in range(2*m+1)]
    hankel = sp.Matrix(m+1, m+1, lambda i, j: moments[i+j])
    kernel = [sum(c*X**(m-j)*Y**j for j, c in enumerate(v)) for v in hankel.nullspace()]
    common = sp.gcd_list(kernel)
    _, factors = sp.factor_list(common, X, Y)
    lines = []
    for factor, count in factors:
        assert sp.total_degree(factor) == count == 1
        # The factor vanishes at the line; rotate its normal to get a direction.
        lines.append(normalized_line(factor.coeff(Y)*X-factor.coeff(X)*Y))
    assert hankel.rank() == len(lines)
    return sorted(lines), sp.factor(common)


def missing_first(known):
    """Recover L nonnegative roots from p_2,...,p_(L+1), including padded zeros."""
    length = len(known)
    sums = [None, T, *known]
    elementary = [sp.S.One]
    for j in range(1, length+2):
        value = sum((-1)**(i-1)*sums[i]*elementary[j-i] for i in range(1, j+1)) / j
        elementary.append(sp.expand(value))
    possible = set(sp.real_roots(elementary[-1]))
    first, = [p for p in possible if all(e.subs(T, p) >= 0 for e in elementary[:-1])]
    poly = sum((-1)**i * e.subs(T, first)*X**(length-i) for i, e in enumerate(elementary[:-1]))
    roots = sp.real_roots(poly)
    assert len(roots) == length and min(roots) >= 0
    return roots


def spanning_fixture():
    base = [(0, 1), (1, -1), (2, 1)]
    for m, extra in [(3, []), (5, [(0, 2)]), (5, [(0, 1), (0, 2)])]:
        columns = base + extra
        top = symmetric_powers(columns, m)
        lines, common = projective_kernel(top, m)
        length = m-len(lines)+1
        found = []
        for line in lines:
            separated = []
            for k in range(2, 2+length):
                expr = symmetric_powers(columns, k).as_expr()
                scale = sp.S.One
                degree = 2*k
                for other in lines:
                    if other == line:
                        continue
                    a, b = other
                    expr = a*sp.diff(expr, Y)-b*sp.diff(expr, X)
                    scale *= degree*(a*line[1]-b*line[0])
                    degree -= 1
                probe = (1, 0) if line[0] else (0, 1)
                separated.append(sp.simplify(expr.subs({X: probe[0], Y: probe[1]})/scale))
            found.extend((line, x) for x in missing_first(separated) if x)
        expected = [(normalized_line(a*X+b*Y), (a or b)**2) for a, b in columns]
        assert sorted(found) == sorted(expected) and 1+length <= m
        print(f"spanning cap={m} gcd={common} positive line/squared length={sorted(found)}")
    assert missing_first([32, 128, 512]) == [0, 4, 4]
    assert missing_first([81]) == [9]
    print("collinear zero-padding and duplicates recovered from powers 2..m+1 at caps 1 and 3")


def sign_time_cumulant(order):
    # Independent sign increments have means r_i on arbitrary successive gaps.
    gaps = sp.symbols(f"r0:{order-1}")
    def moment(indices):
        if len(indices) % 2:
            return 0
        return sp.prod(sp.prod(gaps[a:b]) for a, b in zip(indices[::2], indices[1::2]))
    @cache
    def cumulant(indices):
        result = moment(indices)
        for size in range(1, len(indices)):
            for tail in itertools.combinations(indices[1:], size-1):
                block = (indices[0], *tail)
                others = tuple(i for i in indices if i not in block)
                result -= cumulant(block) * moment(others)
        return sp.expand(result)
    return sp.factor(cumulant(tuple(range(order)))), gaps


def lower_bounds():
    direction = sp.symbols("c")
    separations = []
    for m in range(1, 11):
        chebyshev = sp.chebyshevt(m, 2*X-1)
        plus, minus = chebyshev-direction, chebyshev+direction
        numerator = sp.Poly(sp.diff(plus, X)*minus - sp.diff(minus, X)*plus, X)
        denominator = sp.Poly(plus*minus, X)
        # Logarithmic derivatives generate all projected power sums at infinity.
        assert denominator.degree()-numerator.degree() == m+1
        leading = sp.cancel(numerator.LC()/denominator.LC())
        assert leading == direction*Q(4*m, 4**m)
        separations.append(leading.subs(direction, 1))
    print(f"planar symbolic angle c=cos(2*m*phi) first axial power gaps m=1..10 {separations}")

    for m in range(1, 8):
        initial = list(range(1, 2*m, 2))
        delta = Q(1, 10**6)
        old = sp.Poly(sp.prod(1-x*T for x in initial), T)
        exponential = sp.Poly(sum((-delta*T)**j/math.factorial(j) for j in range(m+1)), T)
        new = (old*exponential).rem(sp.Poly(T**(m+1), T))
        monic = sp.Poly(sum(new.nth(j)*X**(m-j) for j in range(m+1)), X)
        assert all(monic.eval(x-Q(1, 4))*monic.eval(x+Q(1, 4)) < 0 for x in initial)
        # The power sums are the coefficients of -t*P'/P in the reciprocal polynomial.
        division = sp.series(-T*new.diff().as_expr()/new.as_expr(), T, 0, m+2).removeO().expand()
        difference = [division.coeff(T, j)-sum(x**j for x in initial) for j in range(1, m+2)]
        assert difference[0] == delta and all(v == 0 for v in difference[1:m])
        assert (-1)**(m+1)*difference[-1] > 0
        # Replacing ds_1 with ds_(m+1) gives the derivative on the positive-root curve.
        def jacobian(powers):
            return sp.Matrix([[j*x**(j-1) for x in initial] for j in powers]).det()
        derivative = jacobian([m+1, *range(2, m+1)])/jacobian(range(1, m+1))
        assert derivative == (-1)**(m+1)*(m+1)*math.prod(initial)
        print(f"collinear m={m} disjoint positive root brackets={m} fixed s2..sm, ds_(m+1)/ds1={derivative}")

    temporal4, gaps = sign_time_cumulant(4)
    assert temporal4 == -2*gaps[0]*gaps[1]**2*gaps[2]
    temporal6, gaps6 = sign_time_cumulant(6)
    assert temporal6.subs(dict.fromkeys(gaps6, 1)) == 16
    assert sign_time_cumulant(5)[0] == 0
    cases = [([1, 8], 3), ([4, 7], 1)]
    equal_time = []
    for squared, noise in cases:
        variance = sum(squared)+noise
        four = temporal4*sum(x**2 for x in squared)
        assert four == 65*temporal4 and variance == 12
        equal_time.append(16*sum(x**3 for x in squared))
    assert equal_time == [8208, 6512]
    print(f"arbitrary gaps sign K4={temporal4} K6={temporal6}; collinear witnesses K2=12 K4=-130 K6={equal_time}")


def physical_limits():
    n, alpha, beta = 4, Q(3, 7), Q(2, 5)
    p = alpha/(alpha+beta)
    q = sp.Matrix([[-alpha, alpha], [beta, -beta]])
    states = list(itertools.product((0, 1), repeat=n))
    count_map = sp.Matrix([[int(sum(s) == k) for k in range(n+1)] for s in states])
    individual = sp.zeros(2**n)
    for j in range(n):
        individual += sp.kronecker_product(*(q if k == j else sp.eye(2) for k in range(n)))
    lump = sp.zeros(n+1)
    for k in range(n+1):
        if k < n:
            lump[k, k+1] = (n-k)*alpha
        if k > 0:
            lump[k, k-1] = k*beta
        lump[k, k] = -sum(lump.row(k))
    assert individual * count_map == count_map * lump
    prior = sp.Matrix([[p**sum(s)*(1-p)**(n-sum(s)) for s in states]])
    counts = sp.Matrix([[sp.binomial(n, k)*p**k*(1-p)**(n-k) for k in range(n+1)]])
    assert prior*count_map == counts and counts*lump == sp.zeros(1, n+1)
    print(f"multilevel mimic Qbits*H=H*Qcount (16x5); Binomial(4,{p}) stationary; up/down={[(str((n-k)*alpha), str(k*beta)) for k in range(n+1)]}")

    # A uniform phase in a period-12h square wave. On this grid, integration
    # over phase reduces exactly to equal-duration phase intervals.
    signs = [1]*6+[-1]*6
    def phase_pair(lag):
        return Counter((s, signs[(j+lag) % len(signs)]) for j, s in enumerate(signs))
    markov = endpoint_table([((2,), Q(1, 2), Q(2, 3))], (-1,))
    assert {(a[0], b[0]): w for (a, b), w in markov.items()} == {
        key: Q(n, 12) for key, n in phase_pair(1).items()}
    second = sum(Q(k*a*b, 12) for (a, b), k in phase_pair(2).items())
    assert second == Q(1, 3) != Q(2, 3)**2
    z, other, pairs = Q(1, 10**6), Q(1, 10**12), 10000
    a, b = [endpoint_table([((2,), Q(1, 2), value)], (-1,)) for value in (z, other)]
    tv = sum(abs(a[pt]-b[pt]) for pt in a)/2
    chi = sum((a[pt]-b[pt])**2/b[pt] for pt in a)
    assert chi == (z-other)**2/(1-other**2)
    old_bound = (1-pairs*tv)/2
    assert old_bound == Q(199000001, 400000000)
    assert 0 < pairs*chi < 1 and pairs*chi/(1-pairs*chi) < Q(1, 10**8)
    print(f"one-lag square wave matches Markov; corr(2h)={second} vs 4/9")
    print(f"10000 iid pairs: one-pair TV={tv}, chi2={chi}, TV-union error bound={old_bound}, chi2-product error > 19999/40000")


if __name__ == "__main__":
    versions = {pkg: version(pkg) for pkg in ("sympy", "mpmath", "psutil")}
    if versions != {"sympy": "1.14.0", "mpmath": "1.3.0", "psutil": "7.2.2"}:
        raise RuntimeError(f"Install the versions in requirements.txt. Found {versions}")
    print("PC-485 | local exact fixture replay | one logical CPU")
    print("sympy 1.14.0 | mpmath 1.3.0 | psutil 7.2.2")
    algebra_checks()
    real_jump_fixture()
    gaussian_fixture()
    two_rate_fixture()
    channel_witness()
    spanning_fixture()
    lower_bounds()
    physical_limits()
    print("PASS | PC-485 exact fixtures | model-conditional partial result | expert review pending")
