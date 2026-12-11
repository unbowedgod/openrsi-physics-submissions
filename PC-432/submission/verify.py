"""Single-thread finite-volume checks for the PC-432 Round 1 derivations."""

import os

for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import itertools
import platform
from collections import defaultdict

import numpy as np


def norm_sq(momentum):
    return sum(component * component for component in momentum)


def total(occupied):
    return tuple(sum(k[d] for k in occupied) for d in range(3))


def shell(occupied, mass_ratio=10):
    recoil = tuple(-x for x in total(occupied))
    kinetic = sum(map(norm_sq, occupied)) + mass_ratio * norm_sq(recoil)
    return recoil, kinetic


def check_collision(n):
    zero = (0, 0, 0)
    core = {k for k in itertools.product(range(-1, 2), repeat=3) if norm_sq(k) <= 1}
    a, c, d = (2, 2, 0), (2, 0, 0), (0, 2, 0)
    common = {(-2, -2, 0)} if n == 2 else {(-2, 0, 1), (0, -2, -1)}
    good = core | {a} | common
    bad = (core - {zero}) | {c, d} | common
    assert len(good) == len(bad) == len(core) + n
    assert len(good - core) == n and len(bad - core) == n + 1
    assert shell(good) == shell(bad)
    print(f"collision n={n} bath_N={len(good)} recoil={shell(good)[0]} "
          f"E_free={shell(good)[1]} W_good=1 W_bad=0")


def antisymmetric_form_factor(extras):
    # Sorted determinants count each antisymmetric configuration only once.
    k = np.array(extras, dtype=int)
    if len(k) == 2:
        v = k[0] - k[1]
    else:
        v = np.cross(k[1] - k[0], k[2] - k[0])
    return complex(v[0], v[1])


def reconstruct_reference(states, index, tags, reference, wavefunctions):
    """Simulate balanced rotations, occupation readout and Fourier inversion."""
    support = np.flatnonzero(reference)
    result = abs(reference[support]) ** 2 @ abs(wavefunctions[support]) ** 2
    max_error = 0.0
    max_settings = 0
    for ia, ib in itertools.combinations(support, 2):
        first, last = states[ia], states[ib]
        sources = sorted(set(first) - set(last))
        targets = sorted(set(last) - set(first))
        substitutions = {k: (j, targets[j]) for j, k in enumerate(sources)}
        pa, pb = tags[ia][0], tags[ib][0]
        d = len(sources) + int(pa != pb)
        # Basis expansion of the selected detector outcome. Independent
        # switches with j substitutions carry the common phase j*theta.
        by_order = np.zeros((d + 1, wavefunctions.shape[1]), dtype=complex)
        endpoint_sign = 1
        for bits in itertools.product((0, 1), repeat=d):
            ordered = list(first)
            for pos, k in enumerate(first):
                if k in substitutions:
                    switch, replacement = substitutions[k]
                    if bits[switch]:
                        ordered[pos] = replacement
            sign = (-1) ** sum(a > b for a, b in itertools.combinations(ordered, 2))
            order = sum(bits)
            if order == d:
                endpoint_sign = sign
            row = index[tuple(sorted(ordered))]
            selected_p = pb if pa != pb and bits[-1] else pa
            if tags[row][0] == selected_p:
                by_order[order] += sign * wavefunctions[row]
        steps = 2 * d + 1
        theta = 2 * np.pi * np.arange(steps) / steps
        amplitudes = np.exp(-1j * np.outer(theta, np.arange(d + 1))) @ by_order
        counts = abs(amplitudes) ** 2 / 2 ** d
        coherence = (2 ** d * endpoint_sign / steps) * (np.exp(-1j * d * theta) @ counts)
        result += 2 * np.real(reference[ia].conjugate() * reference[ib] * coherence)
        max_settings = max(max_settings, steps)
        exact = wavefunctions[ia] * wavefunctions[ib].conjugate()
        max_error = max(max_error, float(np.max(abs(coherence - exact))))
    return result, max_settings, max_error


def check_contact(n):
    zero = (0, 0, 0)
    # Eleven bath momenta, invariant under a quarter-turn about z.
    modes = sorted({(x, y, 0) for x, y in itertools.product(range(-1, 2), repeat=2)}
                   | {(0, 0, 1), (0, 0, -1)})
    states = list(itertools.combinations(modes, n + 1))
    index = {configuration: j for j, configuration in enumerate(states)}
    size = len(states)
    tags = [shell(occupied) for occupied in states]
    good = np.array([zero in occupied for occupied in states])
    kinetic = np.array([tag[1] for tag in tags], dtype=float)
    reference = np.zeros(size, dtype=complex)
    spectator_blocks = defaultdict(list)
    rotation = np.zeros((size, size))
    for column, occupied in enumerate(states):
        for i in range(len(occupied)):
            spectators = occupied[:i] + occupied[i + 1:]
            spectator_blocks[spectators].append((column, (-1) ** i))
        rotated = [(-y, x, z) for x, y, z in occupied]
        swaps = sum(left > right for left, right in itertools.combinations(rotated, 2))
        rotation[index[tuple(sorted(rotated))], column] = (-1) ** swaps
        if good[column]:
            extras = [k for k in occupied if k != zero]
            swaps = sum(k > zero for k in extras)  # order (extras..., sea)
            reference[column] = (-1) ** swaps * antisymmetric_form_factor(extras)
    reference /= np.linalg.norm(reference)

    # At fixed total momentum the impurity carries the unbalanced recoil.
    # A contact collision keeps N-1 bath spectators. Removing the active
    # fermion contributes its determinant sign on each side of the matrix.
    g_over_volume = -2.0
    hamiltonian = np.diag(kinetic)
    for entries in spectator_blocks.values():
        indices, signs = zip(*entries)
        hamiltonian[np.ix_(indices, indices)] += g_over_volume * np.outer(signs, signs)
    def max_abs(array):
        return float(np.max(np.abs(array)))

    assert max_abs(hamiltonian - hamiltonian.T) == 0
    assert max_abs(hamiltonian @ rotation - rotation @ hamiltonian) == 0
    character = np.vdot(reference, rotation @ reference)
    assert abs(character.real) < 1e-12 and abs(abs(character.imag) - 1) < 1e-12
    assert max_abs(rotation @ reference - character * reference) < 1e-12

    energies, vectors = np.linalg.eigh(hamiltonian)
    groups = np.split(np.arange(size), 1 + np.flatnonzero(np.diff(energies) > 1e-9))
    amplitudes = vectors.T @ reference
    line_areas = [float(np.vdot(amplitudes[group], amplitudes[group]).real) for group in groups]
    selected = int(np.argmax(line_areas))
    group = groups[selected]
    pole = float(np.mean(energies[group]))
    area = line_areas[selected]
    plus = (vectors[:, group] @ amplitudes[group]) / np.sqrt(area)
    minus = plus.conjugate()
    probs = abs(plus) ** 2
    z_plus = abs(np.vdot(reference, plus)) ** 2
    z_minus = abs(np.vdot(reference, minus)) ** 2
    w = float(np.sum(probs[good]))

    # Direct determinant projector versus separately aggregated ejecta.
    buckets = defaultdict(lambda: [0.0, set()])
    tagged_area = defaultdict(float)
    for tag, is_good, prob, occupied in zip(tags, good, probs, states):
        buckets[tag][0] += prob
        buckets[tag][1].add(bool(is_good))
        n_outside = sum(k != zero for k in occupied)
        tagged_area[n_outside] += prob
    lower = sum(y for y, flags in buckets.values() if flags == {True})
    upper = sum(y for y, flags in buckets.values() if True in flags)
    phase_lengths = abs(reference) * np.sqrt(probs)
    phase_low = max(0.0, 2 * np.max(phase_lengths) - sum(phase_lengths)) ** 2
    phase_high = sum(phase_lengths) ** 2
    residual = max_abs(hamiltonian @ plus - pole * plus)
    data_difference = max_abs(abs(minus) ** 2 - probs)
    norm_error = max(abs(sum(line_areas) - 1), abs(sum(tagged_area.values()) - 1))
    assert residual < 1e-10 and norm_error < 1e-11
    assert data_difference == 0 and abs(np.vdot(minus, plus)) < 1e-10
    assert abs(z_plus - area) < 1e-11 and z_minus < 1e-20
    assert max(abs(w - tagged_area[n]), lower - w, w - upper) < 1e-11
    assert phase_low <= z_minus + 1e-11 and z_plus <= phase_high + 1e-11
    assert 0 < z_plus <= w + 1e-12 and 0 < w < 1
    recovered, settings, max_coherence_error = reconstruct_reference(
        states, index, tags, reference, np.column_stack((plus, minus))
    )
    assert max_abs(recovered - [z_plus, z_minus]) < 1e-11
    assert settings <= 2 * (n + 1) + 1 and max_coherence_error < 1e-11
    print(f"contact n={n} dim={size} pole={pole:.12f} multiplicity={len(group)} "
          f"reference_C4={character.imag:+.0f}i")
    print(f"  Z_plus={z_plus:.12f} Z_minus={z_minus:.3e} "
          f"W={w:.12f} tagged_W={tagged_area[n]:.12f}")
    print(f"  W_bin_interval=[{lower:.12f}, {upper:.12f}] "
          f"Z_phase_interval=[{phase_low:.12f}, {phase_high:.12f}]")
    print(f"  max_probability_difference={data_difference:.3e} "
          f"pole_residual_inf={residual:.3e} max_sum_rule_error={norm_error:.3e}")
    print(f"  rotated_readout_Z=({recovered[0]:.12f}, {recovered[1]:.3e}) "
          f"reference_support={np.count_nonzero(reference)} max_settings_per_pair={settings} "
          f"max_coherence_error={max_coherence_error:.3e}")


if __name__ == "__main__":
    print(f"Python {platform.python_version()} NumPy {np.__version__} thread_limit=1")
    for number in (2, 3):
        check_collision(number)
        check_contact(number)
    print("PASS | local model and algebra checks | no official checker")
