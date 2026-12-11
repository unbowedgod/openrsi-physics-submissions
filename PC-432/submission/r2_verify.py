"""Independent PC-432 audit. Run python -B r2_verify.py; no network or file writes."""

import os

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, prod
import platform

import numpy as np


ZERO = (0, 0, 0)
MODES = sorted([(x, y, 0) for x, y in product((-1, 0, 1), repeat=2)]
               + [(0, 0, -1), (0, 0, 1)])


def add(vectors):
    return tuple(map(sum, zip(ZERO, *vectors)))


def diff(b, a):
    return tuple(y - x for y, x in zip(b, a))


def norm2(k):
    return sum(t * t for t in k)


def exterior_count_tests(n):
    sea = {k for k in product((-1, 0, 1), repeat=3) if norm2(k) <= 1}
    # Two disjoint, individually momentum- and kinetic-energy-preserving rectangles.
    swaps = [((0, 0, 0), (2, 2, 0), (2, 0, 0), (0, 2, 0)),
             ((0, 0, 1), (-2, -2, 1), (-2, 0, 1), (0, -2, 1))]
    initial = sea | {s[1] for s in swaps}
    if n == 3:
        initial.add((0, 0, -2))
    families = [[], []]
    labels = set()
    for bits in product((0, 1), repeat=2):
        config = initial.copy()
        for bit, (u, a, c, d) in zip(bits, swaps):
            if bit:
                config = (config - {u, a}) | {c, d}
        p = diff(ZERO, add(config))
        energy = sum(map(norm2, config)) + 10 * norm2(p)
        labels.add((p, energy))
        assert len(config) == len(sea) + n and len(config - sea) == n + sum(bits)
        families[sum(bits) % 2].append(config)
    counts = [Counter(k for config in family for k in config) for family in families]
    weights = [Fraction(sum(sea <= config for config in family), 2) for family in families]
    assert len(labels) == 1 and counts[0] == counts[1] and weights == [Fraction(1, 2), 0]
    # Detector independently misses exterior atoms with probability 1/2.
    false_positive = Fraction(n + 1, 2 ** (n + 1))
    print(f"count n={n} equal_all_singles=True common_(p,Ef)={labels.pop()} "
          f"free_RF_detuning=0 W_even={weights[0]} W_odd=0 loss_false_positive={false_positive}")


def bit_sign(mask, index):
    return (-1) ** ((mask & ((1 << index) - 1)).bit_count())


def build_contact(count):
    """Direct action of c_v^dagger c_u, with recoil implicit in total momentum K=0."""
    occupations = list(combinations(range(len(MODES)), count))
    masks = [sum(1 << i for i in occ) for occ in occupations]
    index = {mask: i for i, mask in enumerate(masks)}
    h = np.zeros((len(masks), len(masks)), dtype=np.int64)
    kinetic = []
    for col, (mask, occ) in enumerate(zip(masks, occupations)):
        bath = [MODES[i] for i in occ]
        kinetic.append(sum(map(norm2, bath)) + 10 * norm2(add(bath)))
        h[col, col] = kinetic[-1]
        for u in occ:
            rest = mask ^ (1 << u)
            for v in range(len(MODES)):
                if rest & (1 << v):
                    continue
                row = index[rest | (1 << v)]
                h[row, col] -= 2 * bit_sign(mask, u) * bit_sign(rest, v)
    assert np.array_equal(h, h.T)
    assert np.array_equal(h.diagonal(), np.array(kinetic) - 2 * count)
    return occupations, h, np.array(kinetic)


def ordered_creation_sign(indices):
    mask, sign = 0, 1
    for i in reversed(indices):
        sign *= bit_sign(mask, i)
        mask |= 1 << i
    return sign


def trial(occupations, sea):
    values = []
    for occ in occupations:
        if not set(sea) <= set(occ):
            values.append(0j)
            continue
        extras = tuple(i for i in occ if i not in sea)
        x = np.array([MODES[i] for i in extras])
        v = x[0] - x[1] if len(x) == 2 else np.cross(x[1] - x[0], x[2] - x[0])
        values.append(ordered_creation_sign(extras + sea) * complex(v[0], v[1]))
    return np.array(values)


def vacuum_variance(n):
    occ, h, _ = build_contact(n)
    q = trial(occ, ())
    u, v = q.real.astype(np.int64), q.imag.astype(np.int64)
    hu, hv = h @ u, h @ v
    norm = int(u @ u + v @ v)
    first = int(u @ hu + v @ hv)
    second = int(hu @ hu + hv @ hv)
    variance = Fraction(norm * second - first * first, norm * norm)
    assert variance > 0
    return variance


def contact_test(n):
    occ, h, kinetic = build_contact(n + 1)
    index = {c: i for i, c in enumerate(occ)}
    rotated_modes = [MODES.index((-y, x, z)) for x, y, z in MODES]
    rotated_lists = [tuple(rotated_modes[i] for i in c) for c in occ]
    image = np.array([index[tuple(sorted(c))] for c in rotated_lists])
    signs = np.array(list(map(ordered_creation_sign, rotated_lists)))
    assert np.array_equal(h[np.ix_(image, image)], h * signs[:, None] * signs)
    assert np.array_equal(image[image[image[image]]], np.arange(len(occ)))
    assert np.all(signs * signs[image] * signs[image[image]] * signs[image[image[image]]] == 1)

    core = MODES.index(ZERO)
    raw = trial(occ, (core,))
    assert np.array_equal(signs * raw, -1j * raw[image])
    reference = raw / np.linalg.norm(raw)
    # Diagonalize only the -i sector. Generate one basis vector per rotation orbit.
    columns, visited = [], set()
    for start in range(len(occ)):
        if start in visited:
            continue
        w = np.zeros(len(occ), dtype=complex)
        row, multiplier = start, 1
        for power in range(4):
            visited.add(row)
            w[row] += (1j ** power) * multiplier
            multiplier *= signs[row]
            row = image[row]
        if np.any(w):
            columns.append(w / np.linalg.norm(w))
    u = np.column_stack(columns)
    assert np.allclose(u.conj().T @ u, np.eye(len(columns)), rtol=0, atol=1e-14)
    energies, vectors = np.linalg.eigh(u.conj().T @ h @ u)
    vectors = u @ vectors
    amplitudes = vectors.conj().T @ reference
    groups = np.split(np.arange(len(energies)), 1 + np.flatnonzero(np.diff(energies) > 1e-9))
    group = max(groups, key=lambda g: np.linalg.norm(amplitudes[g]))
    assert len(group) == 1
    energy = energies[group[0]]
    target = vectors[:, group] @ amplitudes[group] / np.linalg.norm(amplitudes[group])
    partner = target.conjugate()
    multiplicity = np.count_nonzero(abs(np.linalg.eigvalsh(h) - energy) < 1e-9)
    assert multiplicity == 2
    residual = np.max(np.abs(h @ target - energy * target))
    plus, minus = (abs(np.vdot(reference, x)) ** 2 for x in (target, partner))
    assert np.array_equal(abs(target) ** 2, abs(partner) ** 2)
    assert residual < 1e-11 and abs(np.vdot(target, partner)) < 1e-12
    occupation = abs(target) ** 2
    good = np.array([core in c for c in occ])
    weight = sum(occupation[good])
    histogram = Counter()
    for c, ef, prob in zip(occ, kinetic, occupation):
        histogram[(sum(i != core for i in c), float(ef - energy))] += prob
    tagged = sum(v for (outside, _), v in histogram.items() if outside == n)
    assert abs(tagged - weight) < 1e-12 and abs(sum(histogram.values()) - 1) < 1e-12
    expected = {2: (-10.954600477430, .314448292839, .769315940026),
                3: (3.205735588002, .405842317316, .811010226479)}
    assert np.allclose((energy, plus, weight), expected[n], rtol=0, atol=1e-11) and minus < 1e-23
    dephased = sum(abs(np.vdot(reference[kinetic == e], target[kinetic == e])) ** 2
                   for e in set(kinetic))
    assert abs(plus - dephased) > 1e-2
    print(f"contact n={n} dim={len(h)} chiral_dim={len(columns)} multiplicity={multiplicity} "
          f"E={energy:.12f} Z=({plus:.12f},{minus:.3e}) W={tagged:.12f} "
          f"residual={residual:.3e} Z_after_Ef_dephasing={dephased:.12f} "
          f"unblocked_vacuum_trial_variance={vacuum_variance(n)}")
    channel_recovery(occ, reference, target, partner)


def active_kicks(sources, targets):
    kicks = [diff(b, a) for a, b in zip(sources, targets)]
    delta = add(kicks)
    if delta != ZERO:
        kicks.append(diff(ZERO, delta))
    return kicks


def matching(sources, targets):
    delta = diff(add(targets), add(sources))
    if len(sources) == 3 and delta != ZERO:
        for order in permutations(targets):
            if all(diff(b, a) != delta for a, b in zip(sources, order)):
                return order
        raise AssertionError("the forbidden edges form a partial matching")
    return targets


def proper_zero_subsets(kicks):
    return sum(add(subset) == ZERO for size in range(1, len(kicks))
               for subset in combinations(kicks, size))


def exhaustive_match_test(n):
    configs = list(combinations([k for k in MODES if k != ZERO], n))
    failed_default, largest, counts = 0, 0, Counter()
    for a, b in combinations(configs, 2):
        sources = tuple(k for k in a if k not in b)
        targets = tuple(k for k in b if k not in a)
        default = active_kicks(sources, targets)
        interior = proper_zero_subsets(default)
        largest = max(largest, interior)
        failed_default += bool(interior)
        kicks = active_kicks(sources, matching(sources, targets))
        assert add(kicks) == ZERO and proper_zero_subsets(kicks) == 0
        counts[len(kicks)] += 1
    print(f"matching n={n} all_no_hole_pairs={sum(counts.values())} d_hist={sorted(counts.items())} "
          f"default_contaminated={failed_default} max_default_interior={largest} repaired_contaminated=0")


def channel_recovery(occ, ref, target, partner):
    """Forward all-port measurement in the contact box, using actual projected Slater minors."""
    rng = np.random.default_rng(436)
    extra = rng.normal(size=len(occ)) + 1j * rng.normal(size=len(occ))
    extra /= np.linalg.norm(extra)
    pure = np.column_stack((target, partner, extra))
    weights = np.array([.2, .3, .5])
    support = np.flatnonzero(ref)
    recovered = abs(ref) ** 2 @ abs(pure) ** 2
    rows = np.array(occ)
    recoil = [diff(ZERO, add([MODES[i] for i in c])) for c in occ]
    port_patterns = {d: np.array(list(product((1, -1), repeat=d))) for d in (2, 3, 4)}
    worst = 0.
    for ia, ib in combinations(support, 2):
        a, b = occ[ia], occ[ib]
        src = tuple(i for i in a if i not in b)
        dst = tuple(i for i in b if i not in a)
        order = matching(tuple(MODES[i] for i in src), tuple(MODES[i] for i in dst))
        dst = tuple(MODES.index(k) for k in order)
        pa, pb = recoil[ia], recoil[ib]
        d = len(src) + int(pa != pb)
        # Columns are the unnormalized selected bath orbitals, in the original a order.
        orbitals = np.zeros((len(MODES), len(a)))
        orbitals[list(a), np.arange(len(a))] = 1
        for i, j in zip(src, dst):
            orbitals[j, a.index(i)] = 1
        minors = np.rint(np.linalg.det(orbitals[rows])).astype(int)
        visible = [j for j in np.flatnonzero(minors) if recoil[j] in (pa, pb)]
        assert set(visible) == {ia, ib}
        bits = [[int(i in occ[j]) for i in dst] + ([int(recoil[j] == pb)] if pa != pb else [])
                for j in visible]
        patterns = port_patterns[d]
        switches = np.array(bits)
        port_sign = np.prod(patterns[:, None, :] ** switches[None, :, :], axis=2)
        parity = np.prod(patterns, axis=1)
        degree = switches.sum(axis=1)
        signed_minors = port_sign * minors[visible] / np.sqrt(2 ** d)
        endpoint_sign = minors[ia] * minors[ib]

        def interferometer(theta):
            # Each row is the bra of a measured port pattern (linear in exp(-i theta)).
            bras = signed_minors * np.exp(-1j * theta * degree)
            return parity @ (abs(bras @ pure[visible]) ** 2)

        ab = pure[ia] * pure[ib].conj()
        quadrature = interferometer(np.pi / (2 * d))
        recovered_ab = endpoint_sign * (interferometer(0) - 1j * quadrature) / 2
        worst = max(worst, float(np.max(abs(recovered_ab - ab))))
        coefficient = ref[ia].conjugate() * ref[ib]
        recovered += endpoint_sign * abs(coefficient) * interferometer(np.angle(coefficient) / d)
    expected = abs(ref.conjugate() @ pure) ** 2
    assert np.max(abs(recovered - expected)) < 1e-12 and worst < 1e-13
    print(f"channel support={len(support)} pairs={comb(len(support), 2)} "
          f"Z_one_phase=({recovered[0]:.12f},{recovered[1]:.3e}) "
          f"mixed_Z={recovered @ weights:.12f} mixed_error={abs((recovered-expected) @ weights):.3e} "
          f"max_two_phase_coherence_error={worst:.3e}")


class Ports:
    """Independent forward model: one-body orbitals -> all Slater minors times impurity orbital."""

    def __init__(self, sources, targets):
        # Signed integers here are x-components of 3D momenta; sea is {0}.
        self.sources, self.targets = sources, targets
        self.a = tuple(sorted((0, *sources)))
        self.b = tuple(sorted((0, *targets)))
        self.pa, self.pb = -sum(sources), -sum(targets)
        self.modes = sorted(set(self.a + self.b + (19,)))
        self.spin = sorted({self.pa, self.pb, 23})
        self.occ = list(combinations(self.modes, len(self.a)))
        self.rows = np.array([[self.modes.index(k) for k in c] for c in self.occ])
        self.states = list(product(self.spin, self.occ))
        self.ia = self.states.index((self.pa, self.a))
        self.ib = self.states.index((self.pb, self.b))
        self.total_k = np.array([p + sum(c) for p, c in self.states])
        self.fixed = self.total_k == 0
        self.d = len(sources) + int(self.pa != self.pb)
        ordered_b = tuple(dict(zip(sources, targets)).get(k, k) for k in self.a)
        self.sign = ordered_creation_sign(tuple(self.modes.index(k) for k in ordered_b))

    def vector(self, theta, ports):
        phase = np.exp(1j * theta)
        orbital = np.zeros((len(self.modes), len(self.a)), dtype=complex)
        for col, k in enumerate(self.a):
            if k not in self.sources:
                orbital[self.modes.index(k), col] = 1
                continue
            j = self.sources.index(k)
            orbital[self.modes.index(k), col] = 1 / np.sqrt(2)
            orbital[self.modes.index(self.targets[j]), col] = ports[j] * phase / np.sqrt(2)
        impurity = np.zeros(len(self.spin), dtype=complex)
        impurity[self.spin.index(self.pa)] = 1
        if self.pa != self.pb:
            impurity[self.spin.index(self.pb)] = ports[-1] * phase
            impurity /= np.sqrt(2)
        return np.kron(impurity, np.linalg.det(orbital[self.rows]))

    def parity(self, theta, factors):
        total = 0.
        for ports in product((1, -1), repeat=self.d):
            v = self.vector(theta, ports)
            total += prod(ports) * np.linalg.norm(v.conjugate() @ factors) ** 2
        return total

    def dft(self, settings, factors):
        angles = 2 * np.pi * np.arange(settings) / settings
        prob = [np.linalg.norm(self.vector(t, (1,) * self.d).conjugate() @ factors) ** 2
                for t in angles]
        return self.sign * 2 ** self.d * np.mean(np.exp(-1j * self.d * angles) * prob)


def mixed_test(label, sources, targets, safe):
    beam = Ports(sources, targets)
    rng = np.random.default_rng(432 + beam.d)
    shape = len(beam.states), 3
    factors = rng.normal(size=shape) + 1j * rng.normal(size=shape)
    factors[beam.ia] = (2, 1 + 2j, -1j)
    factors[beam.ib] = (1j, -2, 1)
    factors /= np.linalg.norm(factors)
    errors, ranks = [], []
    for fixed in (False, True):
        state = factors.copy()
        if fixed:
            state[~beam.fixed] = 0
        state /= np.linalg.norm(state)
        ranks.append(np.linalg.matrix_rank(state))
        ab = np.vdot(state[beam.ib], state[beam.ia])
        assert abs(ab.imag) > 1e-5
        recovered = beam.dft(2 * beam.d + 1, state)
        errors.append(abs(recovered - ab))
        assert abs(beam.dft(2 * beam.d, state) - 2 * ab.real) < 1e-13
        if fixed and safe:
            q0 = beam.parity(0, state)
            qi = beam.parity(np.pi / (2 * beam.d), state)
            errors.append(abs(beam.sign * (q0 - 1j * qi) / 2 - ab))
            weight = .3 + .7j
            weighted = beam.sign * abs(weight) * beam.parity(np.angle(weight) / beam.d, state)
            errors.append(abs(weighted - 2 * (weight * ab).real))
    if safe:
        # An incoherent mixture of many K blocks: keep each block in separate factor columns.
        diagonal_k = np.column_stack([factors * (beam.total_k == k)[:, None]
                                      for k in np.unique(beam.total_k)])
        ab = np.vdot(factors[beam.ib], factors[beam.ia])
        q0 = beam.parity(0, diagonal_k)
        qi = beam.parity(np.pi / (2 * beam.d), diagonal_k)
        errors.append(abs(beam.sign * (q0 - 1j * qi) / 2 - ab))
    assert max(errors) < 1e-13
    print(f"slater_minor {label} d={beam.d} sign={beam.sign:+d} full/fixed_ranks={ranks[0]}/{ranks[1]} "
          f"DFT_settings={2*beam.d+1} fixed_K_parity_test={safe} max_error={max(errors):.3e}")


def bad_pairing_control():
    naive = Ports((1, 2, 7), (3, 4, 5))
    good = Ports((1, 2, 7), (4, 3, 5))
    state = np.zeros((len(naive.states), 1), dtype=complex)
    # Complementary hybrids with switches {bath1,bath3} and {bath2,impurity}.
    for key in ((-10, (0, 2, 3, 5)), (-12, (0, 1, 4, 7))):
        state[naive.states.index(key)] = 1 / np.sqrt(2)
    assert np.all(state[~naive.fixed] == 0)
    assert state[naive.ia, 0] == state[naive.ib, 0] == 0
    wrong = abs(naive.parity(0, state))
    repaired = abs(good.parity(0, state))
    assert abs(wrong - 1) < 1e-13 and repaired < 1e-13
    assert abs(naive.dft(9, state)) < 1e-13
    print(f"bad_matching exact_ab=0 |naive_parity|={wrong:.12f} |repaired_parity|={repaired:.3e}")
    # Even a safe matching admits cross-K coherence between complementary hybrids.
    state[:] = 0
    for key in ((-10, (0, 2, 4, 7)), (-12, (0, 1, 3, 5))):
        state[good.states.index(key)] = 1 / np.sqrt(2)
    assert set(good.total_k[state[:, 0] != 0]) == {-3, 3}
    wrong = abs(good.parity(0, state))
    assert abs(wrong - 1) < 1e-13 and abs(good.dft(9, state)) < 1e-13
    dephased = np.column_stack([state * (good.total_k == k)[:, None] for k in (-3, 3)])
    restored = abs(good.parity(0, dephased))
    assert restored < 1e-13
    print(f"cross_K exact_ab=0 |coherent_parity|={wrong:.12f} |K_diagonal_parity|={restored:.3e}")


if __name__ == "__main__":
    print(f"Python {platform.python_version()} NumPy {np.__version__} numerical_thread_limit=1")
    for n in (2, 3):
        exterior_count_tests(n)
        contact_test(n)
        exhaustive_match_test(n)
    mixed_test("equal_impurity", (-4, 3), (-2, 1), True)
    mixed_test("trimer", (-3, 1), (4, -1), True)
    mixed_test("tetramer_naive", (1, 2, 7), (3, 4, 5), False)
    mixed_test("tetramer_rematched", (1, 2, 7), (4, 3, 5), True)
    bad_pairing_control()
    print("PASS | independent local finite-volume and identifiability tests")
