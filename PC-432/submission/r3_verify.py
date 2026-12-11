"""PC-432 R3. Offline exact certificate, using only the Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, gcd, prod
import platform


def det(rows):
    """Integer Laplace expansion; all minors in this certificate are small."""
    if len(rows) == 0:
        return 1
    return sum((-1)**j * entry * det([row[:j] + row[j+1:] for row in rows[1:]])
               for j, entry in enumerate(rows[0]) if entry)


def order_sign(labels):
    return (-1)**sum(x > y for x, y in combinations(labels, 2))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def exterior_count():
    modes = range(7)
    for n in range(4):
        counts = Counter()
        for sea_size in range(8 - n):
            for sea in combinations(modes, sea_size):
                for occ in combinations(modes, sea_size + n):
                    outside = sum(q not in sea for q in occ)
                    holes = sum(q not in occ for q in sea)
                    projector = prod(int(q in occ) for q in sea)
                    assert outside == n + holes and projector == (outside == n)
                    counts[holes] += 1
        print(f"count n={n} sea/config pairs={sum(counts.values())} "
              f"counts by holes={sorted(counts.items())}")


ORIGIN = (0, 0, 0)
MODES = tuple(sorted([(*xy, 0) for xy in product((-1, 0, 1), repeat=2)]
                     + [(0, 0, z) for z in (-1, 1)]))


def vecsum(vectors):
    return tuple(map(sum, zip(ORIGIN, *vectors)))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def quarter(q):
    return -q[1], q[0], q[2]


def trial_component(extra, axis):
    if len(extra) == 2:
        return det([[q[axis], 1] for q in extra])
    return det([[1, q[(axis+1) % 3], q[(axis+2) % 3]] for q in extra])


class Contact:
    """Recoil at fixed K=0. Exterior power of a one-body rank-one update."""

    def __init__(self, n_bath):
        self.occ = list(combinations(MODES, n_bath))
        self.rows = []
        self.kinetic = []
        self.rotation = []
        index = {c: i for i, c in enumerate(self.occ)}
        sets = list(map(frozenset, self.occ))
        for i, c in enumerate(self.occ):
            momentum = vecsum(c)
            kinetic = sum(dot(q, q) for q in c) + 10 * dot(momentum, momentum)
            self.kinetic.append(kinetic)
            rotated = tuple(map(quarter, c))
            self.rotation.append((index[tuple(sorted(rotated))], order_sign(rotated)))
            row = {}
            for j, e in enumerate(self.occ):
                if len(sets[i] - sets[j]) > 1:
                    continue  # two identical all-one rows in the minor
                minor = det([[1 + int(q == k) for k in e] for q in c])
                hij = (kinetic + 2) * int(i == j) - 2 * minor
                if hij:
                    row[j] = hij
            self.rows.append(row)
        for i, row in enumerate(self.rows):
            image, sign = self.rotation[i]
            assert row.get(i, 0) == self.kinetic[i] - 2 * n_bath
            rotated_row = {}
            for j, hij in row.items():
                assert self.rows[j][i] == hij
                target, s = self.rotation[j]
                rotated_row[target] = sign * s * hij
            assert self.rows[image] == rotated_row
            target, sign = i, 1
            for _ in range(4):
                target, s = self.rotation[target]
                sign *= s
            assert (target, sign) == (i, 1)
        assert any(i != j for i, row in enumerate(self.rows) for j in row)

    def act(self, vector):
        return [sum(h * vector[j] for j, h in row.items()) for row in self.rows]

    def rotate(self, vector):
        result = [0] * len(vector)
        for value, (target, sign) in zip(vector, self.rotation, strict=True):
            result[target] = sign * value
        return result

    def trial(self, sea):
        parts = [[], []]
        for c in self.occ:
            extra = tuple(q for q in c if q not in sea)
            for axis, part in enumerate(parts):
                part.append(order_sign(extra + sea) * trial_component(extra, axis)
                            if all(q in c for q in sea) else 0)
        u, v = parts
        assert self.rotate(u) == v and self.rotate(v) == [-a for a in u]
        assert dot(u, u) == dot(v, v) > 0 and dot(u, v) == 0
        return u, v


def vacuum(n):
    model = Contact(n)
    u, v = model.trial(())
    hu, hv = model.act(u), model.act(v)
    for i, t in enumerate(model.kinetic):
        assert (hu[i], hv[i]) == ((t-22)*u[i], (t-22)*v[i])
    norm = dot(u, u) + dot(v, v)
    first = dot(u, hu) + dot(v, hv)
    assert dot(u, hv) == dot(v, hu)
    second = dot(hu, hu) + dot(hv, hv)
    gram = norm * second - first**2
    var = F(gram, norm**2)
    assert var == F({2: 242816, 3: 244976}[n], 1089) > 0
    ratios = sorted({t-22 for t, a, b in zip(model.kinetic, u, v) if a or b})
    assert len(ratios) > 1
    print(f"vacuum n={n} dim={len(u)} norm2={norm} first={first} second={second} "
          f"Gram={gram} variance={var} extremal Hf/f={ratios[0]},{ratios[-1]}")
    return norm


def minimal_polynomial(model, u):
    """First dependence among u,Hu,... by primitive integer elimination.

    Keep the polynomial producing each echelon row. Entries before its pivot
    vanish, so no external linear algebra or numerical rank decision is needed.
    """
    basis = []
    power = u
    for degree in range(len(u) + 1):
        vector = power.copy()
        coeff = [0] * degree + [1]  # polynomials in ascending order
        for pivot, row, poly in basis:
            if vector[pivot] == 0:
                continue
            divisor = gcd(row[pivot], vector[pivot])
            a, b = row[pivot] // divisor, vector[pivot] // divisor
            vector = [a*x - b*y for x, y in zip(vector, row)]
            coeff = [a*x for x in coeff]
            for i, y in enumerate(poly):
                coeff[i] -= b*y
            content = gcd(*vector, *coeff)
            vector = [x // content for x in vector]
            coeff = [x // content for x in coeff]
        pivot = next((i for i, x in enumerate(vector) if x), None)
        if pivot is None:
            assert all(c % coeff[-1] == 0 for c in coeff)
            return [c // coeff[-1] for c in coeff]
        basis.append((pivot, vector, coeff))
        power = model.act(power)
    raise AssertionError("the finite Krylov sequence has a dependence")


def poly_at_scaled(poly, x, scale):
    """scale**degree times p(x/scale)."""
    value, denominator = poly[-1], 1
    for c in reversed(poly[:-1]):
        denominator *= scale
        value = value*x + c*denominator
    return value


def interval_horner(poly, lo, hi, scale):
    """Integer bounds for scale**degree times p([lo,hi]/scale)."""
    low = high = poly[-1]
    denominator = 1
    for c in reversed(poly[:-1]):
        terms = (low*lo, low*hi, high*lo, high*hi)
        denominator *= scale
        low, high = min(terms) + c*denominator, max(terms) + c*denominator
    return low, high


def refine(poly, left, right, scale):
    if left == right:
        return left, right, scale
    sign = poly_at_scaled(poly, left, scale)
    assert sign * poly_at_scaled(poly, right, scale) < 0
    for _ in range(210):
        mid = left + right
        left, right, scale = 2*left, 2*right, 2*scale
        value = poly_at_scaled(poly, mid, scale)
        if value == 0:
            return mid, mid, scale
        if value * sign > 0:
            left = mid
        else:
            right = mid
    return left, right, scale


def source_atoms(poly, model, columns, u):
    """Isolate all roots independently, then enclose every normalized line area."""
    scale = 10
    cells = []
    prev = None
    for j in range((min(model.kinetic)-23)*scale, (max(model.kinetic)+1)*scale + 1):
        value = poly_at_scaled(poly, j, scale)
        if value == 0:
            cells.append((j, j, scale))
        if prev is not None and value*prev < 0:
            cells.append((j-1, j, scale))
        prev = value
    # Disjoint root interiors / exact singleton roots exhaust the polynomial degree.
    assert len(cells) == len(poly)-1
    derivative = [j * poly[j] for j in range(1, len(poly))]
    numerator = [dot(u, col) for col in reversed(columns)]
    norm = dot(u, u)
    atoms = []
    for cell in cells:
        bounds = refine(poly, *cell)
        num = interval_horner(numerator, *bounds)
        den = interval_horner(derivative, *bounds)
        assert den[0]*den[1] > 0
        candidates = [F(x, norm*y) for x in num for y in den]
        alo, ahi = min(candidates), max(candidates)
        assert 0 < alo <= ahi <= 1
        atoms.append((alo, ahi, bounds))
    assert sum(a[0] for a in atoms) <= 1 <= sum(a[1] for a in atoms)
    atoms.sort(reverse=True)
    assert atoms[0][0] > max(a[1] for a in atoms[1:])
    return atoms


def multiplicity(model, poly):
    """Prove rank p(H) >= dimension-2*degree over Q by exhibiting it modulo 1009."""
    prime = 1009
    assert all(prime % d for d in range(2, 32))
    size = len(model.occ)
    needed = size - 2*(len(poly)-1)
    basis = {}
    for seed in range(size):
        v = [0]*size
        v[seed] = 1
        for c in reversed(poly[:-1]):
            v = [x % prime for x in model.act(v)]
            v[seed] = (v[seed] + c) % prime
        # p(H)e_seed and its H-powers all lie in the image.
        while len(basis) < needed:
            rem = v.copy()
            for i in range(size):
                factor = rem[i]
                if factor == 0:
                    continue
                if i not in basis:
                    inv = pow(factor, -1, prime)
                    basis[i] = [x*inv % prime for x in rem[i:]]
                    break
                rem[i:] = [(x - factor*y) % prime for x, y in zip(rem[i:], basis[i])]
            else:
                break
            v = [x % prime for x in model.act(v)]
        if len(basis) == needed:
            return needed
    raise AssertionError("insufficient modular image rank")


def square_bounds(bounds):
    low, high = bounds
    return (0 if low <= 0 <= high else min(low*low, high*high),
            max(low*low, high*high))


def decimal_cell(low, high, digits=11):
    """Outward decimal enclosure; never converts an endpoint to float."""
    assert low <= high
    unit = 10**digits
    a, b = (low*unit).__floor__(), (high*unit).__ceil__()
    assert b-a <= 1
    def fmt(k):
        whole, tail = divmod(abs(k), unit)
        return ('-' if k < 0 else '') + f"{whole}.{tail:0{digits}d}"
    return f"[{fmt(a)},{fmt(b)}]"


def spectral_atom(n, vacuum_norm):
    model = Contact(n + 1)
    u, v = model.trial((ORIGIN,))
    good = [ORIGIN in c for c in model.occ]
    assert all((a == b == 0) or keep for a, b, keep in zip(u, v, good))
    poly = minimal_polynomial(model, u)
    # V(e) = ((p(t)-p(e))/(t-e))(H)u. These columns descend in powers of e.
    vector = u
    columns = [u]
    for c in reversed(poly[1:-1]):
        vector = [x + c*y for x, y in zip(model.act(vector), u)]
        columns.append(vector)
    assert all(x + poly[0]*y == 0 for x, y in zip(model.act(vector), u))
    for col in columns:
        rot = model.rotate(col)
        assert model.rotate(rot) == [-a for a in col]
        assert dot(u, col) == dot(v, rot) and dot(u, rot) == dot(v, col) == 0
    # R commutes with H and carries u to v, so the same identity holds for v.
    atoms = source_atoms(poly, model, columns, u)
    alo, ahi, (lo, hi, scale) = atoms[0]
    # Each of the distinct roots has two chiral partners. The kernel dimension
    # bound excludes any extra multiplicity at any source-visible root.
    rank = multiplicity(model, poly)
    # All evaluated components (both parts) carry the same omitted denominator.
    real = [interval_horner(coords[::-1], lo, hi, scale) for coords in zip(*columns)]
    imag = [None] * len(u)
    for bounds, (j, s) in zip(real, model.rotation):
        imag[j] = bounds if s == 1 else (-bounds[1], -bounds[0])
    masses = []
    overlap_low = overlap_high = 0
    for a, b, re, im in zip(u, v, real, imag):
        l1, h1 = square_bounds(re)
        l2, h2 = square_bounds(im)
        masses.append((l1+l2, h1+h2))
        overlap_low += min(a*re[0], a*re[1]) + min(b*im[0], b*im[1])
        overlap_high += max(a*re[0], a*re[1]) + max(b*im[0], b*im[1])
    # <f,V(e)> is real because the divided-difference polynomial is real.
    total_lo, total_hi = map(sum, zip(*masses))
    assert total_lo > 0
    blocked_norm = dot(u, u) + dot(v, v)
    sqlo, sqhi = square_bounds((overlap_low, overlap_high))
    zlo, zhi = F(sqlo, blocked_norm*total_hi), F(sqhi, blocked_norm*total_lo)
    g_lo, g_hi = map(sum, zip(*(mass for mass, keep in zip(masses, good) if keep)))
    wlo, whi = F(g_lo, total_hi), F(g_hi, total_lo)
    assert 0 < zlo <= zhi < wlo <= whi < 1 and max(alo,zlo) <= min(ahi,zhi)
    print(f"medium n={n} dim={len(u)} support={sum(bool(a or b) for a,b in zip(u,v))} "
          f"D_phi={F(blocked_norm,vacuum_norm)} cyclic_degree={len(poly)-1} "
          f"R(u+iv)=-i(u+iv) p(H)u=0")
    print(f"  E={decimal_cell(F(lo,scale),F(hi,scale))} "
          f"Z_plus={decimal_cell(zlo,zhi)} Z_conjugate=0 W_both={decimal_cell(wlo,whi)}")
    print(f"  all {len(atoms)} source lines isolated; largest area strictly separated; "
          f"runner_up={decimal_cell(atoms[1][0],max(a[1] for a in atoms[1:]))} "
          f"rank_p(H)_mod1009>={rank} full multiplicity=2")


def avoid(forbidden, size):
    """Complete a partial injection of index sets, then cycle its targets."""
    free = iter(j for j in range(size) if j not in forbidden.values())
    complete = [forbidden[i] if i in forbidden else next(free) for i in range(size)]
    return complete[1:] + complete[:1]


def repair(a, b):
    assert len(a) == len(b) <= 3
    assert len(set(a)) == len(set(b)) == len(a) and set(a).isdisjoint(b)
    delta = sub(vecsum(b), vecsum(a))
    if len(a) != 3 or delta == ORIGIN:
        return b
    forbidden = {i: j for i, u in enumerate(a) for j, v in enumerate(b)
                 if sub(v, u) == delta}
    assert len(set(forbidden.values())) == len(forbidden)
    return tuple(b[j] for j in avoid(forbidden, 3))


def vectors_and_hybrids(a, b):
    kicks = [sub(v, u) for u, v in zip(a, b, strict=True)]
    total = vecsum(kicks)
    if total != ORIGIN:
        kicks.append(sub(ORIGIN, total))
    sums = [ORIGIN]
    for kick in kicks:
        assert kick != ORIGIN
        sums += [vecsum((s, kick)) for s in sums]
    assert sums[-1] == ORIGIN
    return kicks, sums


def symbolic_matching():
    """Formal coefficients on arbitrary bath kicks, without assigning coordinates."""
    assert repair((), ()) == () and vectors_and_hybrids((), ()) == ([], [ORIGIN])
    print("symbolic r=0 identical endpoints, diagonal occupation only")
    for r in (1, 2, 3):
        units = [tuple(int(i == j) for j in range(r)) for i in range(r)]
        total = (1,) * r
        proper = 0
        for active in (False, True):
            if r == 1 and not active:
                continue  # one disjoint nonzero bath kick cannot have zero total
            kicks = units + ([(-1,) * r] if active else [])
            allowed = set(units)
            if active:
                allowed.add(total)
                if r == 3:
                    allowed.update(sub(total, u) for u in units)
            allowed |= {tuple(-x for x in p) for p in allowed}
            for size in range(1, len(kicks)):
                for subset in combinations(kicks, size):
                    coeff = tuple(map(sum, zip(*subset)))
                    # With no impurity rotation, total=0 is the defining relation.
                    representatives = {coeff} if active else {coeff, sub(coeff, total)}
                    assert representatives & allowed
                    proper += 1
        print(f"symbolic r={r} proper labelled subsets certified={proper}")
    count = 0
    for size in range(4):
        for domain in combinations(range(3), size):
            for image in permutations(range(3), size):
                forbid = dict(zip(domain, image))
                choice = avoid(forbid, 3)
                assert sorted(choice) == [0, 1, 2]
                assert all(choice[i] != j for i, j in forbid.items())
                # Check the argument for EVERY possible completion of this pattern.
                for perm in permutations(range(3)):
                    if all(perm[i] == j for i, j in forbid.items()):
                        assert all(perm[(i+1) % 3] != j for i, j in forbid.items())
                count += 1
    assert count == 34
    print("forbidden-edge patterns on 3 x 3 verified=34 (all partial injections)")


def grid_match(name, modes):
    for r in (1, 2, 3):
        total = same = repeated = bad = 0
        for a in combinations(modes, r):
            available = [q for q in modes if q not in a]
            for b in permutations(available, r):
                kicks, sums = vectors_and_hybrids(a, b)
                active = len(kicks) > r
                has_interior = ORIGIN in sums[1:-1]
                assert has_interior == (r == 3 and active and vecsum(kicks[:r]) in kicks[:r])
                fixed = repair(a, b)
                assert sorted(fixed) == sorted(b)
                assert ORIGIN not in vectors_and_hybrids(a, fixed)[1][1:-1]
                total += 1
                same += not active
                repeated += len(set(kicks)) < len(kicks)
                bad += has_interior
        assert total == comb(len(modes), r)*prod(range(len(modes)-2*r+1, len(modes)-r+1))
        print(f"grid={name} r={r} oriented matchings={total} coincident_impurity={same} "
              f"repeated_kicks={repeated} unsafe_before={bad} unsafe_after=0")


def momentum_state(bath, K=0):
    return K - sum(bath), tuple(sorted(bath))


def line(q):
    return q, 0, 0


class Ports:
    """Exact one-body orbital minors on an integer line embedded in the 3D box.

    Column order is the canonical bath determinant at endpoint A. The two
    species have separate one-particle spaces. M contains the port coefficients
    at phase zero, omitting the common normalizer 2**(-d/2).
    """
    def __init__(self, a, b, targets=None):
        pa, ca = a
        pb, cb = b
        assert pa + sum(ca) == pb + sum(cb)
        sources = sorted(set(ca) - set(cb))
        choices = sorted(set(cb) - set(ca))
        assert 1 <= len(sources) == len(choices) <= 3
        if targets is None:
            repaired = repair(tuple(map(line, sources)), tuple(map(line, choices)))
            targets = [k[0] for k in repaired]
        assert sorted(targets) == choices
        index = {k: j for j, k in enumerate(sources)}
        r = len(sources)
        self.d = r + (pa != pb)
        self.size = 1 << self.d
        self.states, self.signs, self.M = [], [], []
        for mask in range(self.size):
            ordered = [targets[index[k]] if k in index and mask & (1 << index[k]) else k
                       for k in ca]
            p = pb if mask & (1 << r) else pa
            self.states.append((p, tuple(sorted(ordered))))
            self.signs.append(order_sign(ordered))
        assert (self.states[0], self.states[-1]) == (a, b)
        assert len(set(self.states)) == self.size
        self.K = [p + sum(c) for p, c in self.states]
        self.s = self.signs[0] * self.signs[-1]
        # Columns are constructed before computing any minor or applying K selection.
        for minus in range(self.size):
            orbitals = []
            for k in ca:
                col = {k: 1}
                if k in index:
                    j = index[k]
                    col[targets[j]] = -1 if minus & (1 << j) else 1
                orbitals.append(col)
            impurity = {pa: 1}
            if pa != pb:
                impurity[pb] = -1 if minus & (1 << r) else 1

            def minor(state):
                p, occ = state
                return impurity.get(p, 0) * det([[col.get(k, 0) for col in orbitals] for k in occ])

            row = [minor(state) for state in self.states]
            self.M.append(row)
            for x, value in enumerate(row):
                assert value == self.signs[x] * (-1)**((minus & x).bit_count())
            if minus == 0:
                # Extra bath/impurity modes test rejection of other occupations.
                # Modes outside the orbital support have identically zero rows.
                bath_modes = sorted(set(ca + cb) | {max(ca + cb) + 1})
                impurity_modes = sorted({pa, pb, max(pa, pb) + 1})
                support = {(p, c) for c in combinations(bath_modes, len(ca))
                           for p in impurity_modes if minor((p, c))}
                assert support == set(self.states)

    def operator_check(self):
        size, d = self.size, self.d
        nonzero = fixed = blocks = 0
        for x, y in product(range(size), repeat=2):
            # This multiplies actual Slater minors for every port. A term at
            # equal link phase z carries the formal monomial z**(pop(y)-pop(x)).
            scaled = sum((-1)**t.bit_count() * row[x] * row[y] for t, row in enumerate(self.M))
            complement = x ^ y == size-1
            expected = size * self.signs[x] * self.signs[y] if complement else 0
            assert scaled == expected
            nonzero += bool(scaled)
            fixed += bool(scaled and self.K[x] == self.K[y] == self.K[0])
            blocks += bool(scaled and self.K[x] == self.K[y])
            h = y.bit_count() - x.bit_count()
            # Exact Fourier projectors, by root-of-unity character orthogonality.
            assert ((h-d) % (2*d+1) == 0) == (x == 0 and y == size-1)
            if scaled:
                assert (h-d) % 2 == 0
                assert ((h-d) % (2*(d+1)) == 0) == (x == 0 and y == size-1)
                assert ((h-d) % (2*d) == 0) == ({x, y} == {0, size-1})
        assert nonzero == size and fixed == blocks
        return fixed

    def read(self, factors, phase):
        """Absolute parity and all port probabilities of FF^dagger/trace.

        Apply a phase (cr+i*ci)/den to link zero, leaving the other links at
        phase one. Its phase sum agrees with equal link phases at the endpoints.
        Factors are sparse columns of Gaussian integers, including rejected shots.
        """
        cr, ci, den = phase
        assert den > 0 and cr*cr + ci*ci == den*den
        trace = trace_of(factors)
        probabilities = []
        for row in self.M:
            mass = 0
            for column in factors:
                real = imag = 0
                for x, state in enumerate(self.states):
                    u, v = column.get(state, (0, 0))
                    re, im = (cr*u+ci*v, cr*v-ci*u) if x & 1 else (den*u, den*v)
                    real += row[x]*re
                    imag += row[x]*im
                mass += real*real + imag*imag
            probabilities.append(F(mass, self.size * den*den * trace))
        assert 0 <= sum(probabilities) <= 1
        return sum((-1)**t.bit_count()*p for t, p in enumerate(probabilities)), probabilities

    def common_phase_polynomial(self, factors):
        """Expand every squared Slater amplitude at one common symbolic z=exp(i theta)."""
        coeff = {h: [0, 0] for h in range(-self.d, self.d+1)}
        for mask, row in enumerate(self.M):
            sign = (-1)**mask.bit_count()
            for col in factors:
                grouped = [[0, 0] for _ in range(self.d+1)]
                for x, c in enumerate(self.states):
                    re, im = col.get(c, (0, 0))
                    grouped[x.bit_count()][0] += row[x]*re
                    grouped[x.bit_count()][1] += row[x]*im
                for j, (re, im) in enumerate(grouped):
                    for k, (u, v) in enumerate(grouped):
                        coeff[k-j][0] += sign*(re*u + im*v)
                        coeff[k-j][1] += sign*(im*u - re*v)
        norm = self.size*trace_of(factors)
        return {h: (F(re,norm), F(im,norm)) for h, (re,im) in coeff.items() if re or im}


def trace_of(factors):
    return sum(x*x + y*y for col in factors for x, y in col.values())


def coherence(factors, a, b):
    real = imag = 0
    for col in factors:
        x, y = col.get(a, (0, 0))
        u, v = col.get(b, (0, 0))
        real += x*u + y*v
        imag += y*u - x*v
    trace = trace_of(factors)
    return F(real, trace), F(imag, trace)


def two_readouts(ports, factors):
    polynomial = ports.common_phase_polynomial(factors)
    assert set(polynomial) <= {-ports.d, ports.d}
    plus = polynomial.get(ports.d, (0, 0))
    assert polynomial.get(-ports.d, (0, 0)) == (plus[0], -plus[1])
    # Exact evaluations at z**d=1,i agree with moving the entire phase to one link.
    real = ports.read(factors, (1, 0, 1))[0]
    imag = ports.read(factors, (0, 1, 1))[0]
    assert real == 2*plus[0] and imag == -2*plus[1]
    return ports.s*real/2, -ports.s*imag/2


def examine_ports():
    fixtures = [
        ("species_overlap", (1,), (3,), (-2, 2), 2),
        ("same_p_r2", (1, 4), (3, 2), (0,), 0),
        ("repeated_bath", (1, 3), (2, 4), (0, 5), 1),
        ("same_p_r3_repeated", (1, 4, 8), (2, 5, 6), (0, 3), -1),
        ("all_bath_kicks_equal", (1, 4, 7), (2, 5, 8), (0, 3), 0),
        ("unsafe", (1, 2, 7), (3, 4, 5), (0,), 0),
        ("safe", (1, 2, 7), (4, 3, 5), (0,), 0),
    ]
    endpoint_signs = set()
    for label, source, target, common, k in fixtures:
        a = momentum_state(source + common, k)
        b = momentum_state(target + common, k)
        ports = Ports(a, b, target)
        endpoint_signs.add(ports.s)
        kept = ports.operator_check()
        assert (kept > 2) == (label == 'unsafe')
        coherent = [{state: (j+2, 1-j*j) for j, state in enumerate(ports.states)}]
        polynomial = ports.common_phase_polynomial(coherent)
        assert polynomial[ports.d] == tuple(ports.s*x for x in coherence(coherent, a, b))
        assert any(abs(h) < ports.d for h in polynomial)
        if kept == 2:
            # Arbitrary coherences within each K block, with an outside event in K.
            factors = [{a: (2, 3), b: (1, -1), momentum_state((77,) + a[1][1:], k): (1, 2)},
                       {a: (1, -1), b: (0, 2)}]
            for other_k in sorted(set(ports.K) - {k}):
                factors.append({c: (j+1, 1-j) for j, c in enumerate(ports.states)
                                if ports.K[j] == other_k})
            expected = coherence(factors, a, b)
            assert all(expected) and two_readouts(ports, factors) == expected
            # An all-positive port baseline valid at fixed K fails on an interior alone.
            one = [{ports.states[1]: (1, 0)}]
            parity, probs = ports.read(one, (1, 0, 1))
            assert parity == 0 and probs[0] == F(1, ports.size)
            # At a single phase, opposite imaginary endpoint coherences are invisible.
            i_states = [[{a: (1, 0), b: (0, s)}] for s in (-1, 1)]
            assert ports.read(i_states[0], (1, 0, 1)) == ports.read(i_states[1], (1, 0, 1))
            assert coherence(i_states[0], a, b) != coherence(i_states[1], a, b)
        print(f"minors {label} d={ports.d} s={ports.s:+d} "
              f"full/fixed_K/block_diagonal oriented parity terms={ports.size}/{kept}/{kept}")
    assert endpoint_signs == {-1, 1}


def selected_weight(n):
    common = (0, 6)
    extras = {2: [(1, 4), (2, 3), (1, 7)], 3: [(1, 2, 7), (3, 4, 5), (-4, 1, 9)]}[n]
    states = [momentum_state(common + extra) for extra in extras]
    hole = momentum_state((40, 6) + extras[0])
    # The last column occupies only a hole state. Absolute probabilities must
    # retain its preparation weight when the selected port pattern rejects it.
    factors = [
        dict(zip(states + [hole], [(2, 1), (1, -1), (-1, 3), (1, 1)])),
        dict(zip(states + [hole], [(1, -2), (2, 1), (1, 0), (0, 2)])),
        {hole: (3, -1)}
    ]
    reference = [(1, 0), (0, 2), (3, 4)]
    lengths = [1, 2, 5]
    norm = dot(lengths, lengths)
    diagonal = sum(F(t*t, norm) * coherence(factors, c, c)[0] for t, c in zip(lengths, states))
    answer = diagonal
    terms = []
    for i, j in combinations(range(3), 2):
        a, b = states[i], states[j]
        ports = Ports(a, b)
        assert ports.operator_check() == 2
        ab = coherence(factors, a, b)
        assert two_readouts(ports, factors) == ab
        x, y = reference[i]
        u, v = reference[j]
        wr, wi, mag = x*u+y*v, x*v-y*u, lengths[i]*lengths[j]
        parity, probabilities = ports.read(factors, (wr, wi, mag))
        pr, pi = ports.common_phase_polynomial(factors).get(ports.d, (0, 0))
        assert parity == 2*(wr*pr-wi*pi)/mag  # equal angles with z**d=w/|w|
        assert sum(probabilities) == coherence(factors, a, a)[0] + coherence(factors, b, b)[0]
        term = ports.s * F(mag, norm) * parity
        assert term == 2*(wr*ab[0]-wi*ab[1])/norm
        answer += term
        terms.append(str(term))
    # Ground truth obtained before the orbital rotations: ||f^dagger F||^2.
    strength = 0
    for factor in factors:
        real = imag = 0
        for (x, y), c in zip(reference, states):
            u, v = factor.get(c, (0, 0))
            real += x*u + y*v
            imag += x*v - y*u
        strength += real*real + imag*imag
    assert answer == F(strength, norm * trace_of(factors))
    print(f"selected n={n} fixed_K mixed state diagonal={diagonal} "
          f"one-setting pair terms={','.join(terms)} reconstructed=direct={answer}")


def controls():
    a, b = momentum_state((0, 1, 2, 7)), momentum_state((0, 3, 4, 5))
    naive = Ports(a, b, (3, 4, 5))
    repaired = Ports(a, b)
    x = next(i for i in range(1, naive.size-1) if naive.K[i] == naive.K[0])
    y = naive.size-1-x
    state = [{naive.states[x]: (1, 0), naive.states[y]: (1, 0)}]
    assert naive.K[y] == naive.K[x] and coherence(state, a, b) == (0, 0)
    wrong, correct = (p.read(state, (1, 0, 1))[0] for p in (naive, repaired))
    assert abs(wrong) == 1 and correct == 0
    print(f"unsafe tetramer fixed_K interior masks={x},{y} rho_ab=0 "
          f"Q_naive={wrong} Q_repaired={correct}")

    # Free momenta carry ordinary addition. The same two interior states give
    # a separate counterexample if someone replaces it by addition modulo four.
    a, b = momentum_state((0,)), momentum_state((2,))
    ports = Ports(a, b)
    one, two = ports.states[1:3]
    assert ports.K == [0, 2, -2, 0]
    pure = [{one: (1, 0), two: (1, 0)}]
    mixed = [{one: (1, 0)}, {two: (1, 0)}]
    assert coherence(pure, a, b) == coherence(mixed, a, b) == (0, 0)
    qp, qm = (ports.read(s, (1, 0, 1))[0] for s in (pure, mixed))
    assert qp == 1 and qm == 0 and ports.K[1] % 4 == ports.K[2] % 4
    print(f"mixed momentum control interior K=+2,-2 rho_ab=0 Q_coherent={qp} "
          f"Q_K_dephased={qm} Q_dephased_mod4={qp}")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(f"{platform.python_implementation()} {platform.python_version()} | "
          "stdlib exact integer/rational certificate | single compute thread")
    exterior_count()
    for n in (2, 3):
        spectral_atom(n, vacuum(n))
    symbolic_matching()
    grid_match("line", tuple(map(line, range(-4, 5))))
    grid_match("3D", (ORIGIN, (1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, 0, 0),
                      (0, -1, 0), (0, 0, -1), (1, 1, 0), (-1, -1, 0)))
    examine_ports()
    for n in (2, 3):
        selected_weight(n)
    controls()
    print("PASS | PC-432 Round 3 local exact certificate")
