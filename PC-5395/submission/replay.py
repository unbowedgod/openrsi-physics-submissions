#!/usr/bin/env python3
"""Independent exact replay for PC-5395 (Python standard library only).

Claim checked: for each of the extreme rays 333, 419, 612, 874, 1313 of the five-variable Shannon cone
(Boege-Bolt-Studeny catalogue numbering), NO positive multiple of the ray is the entropy vector of five
jointly distributed finite-valued random variables. Equivalently the relative interior of the face (ray)
contains no entropic vector.

Argument encoded in certificates.json (one per ray):
  * steps: applications of the double-Markov lemma (Studeny 2021, arXiv:2012.04092, Lemma 8):
        xi_A _|_ xi_B | xi_C  and  xi_A _|_ xi_C | xi_B   ==>   exists xi_W, a function of xi_B and of xi_C,
        with xi_A _|_ xi_BC | xi_W.
    Applied with B := B u D, C := C u D (D a conditioning set), the premises read
        I(A;B|CD) = 0 and I(A;C|BD) = 0, and the conclusions read
        H(W|BD) = 0, H(W|CD) = 0, I(A;BCD|W) = 0.
    If xi realised c*h (c > 0), all premises that are zeros of h hold exactly, so W exists, and all W's are
    functions of xi, hence the joint entropy vector g of (xi, W, ...) is a polymatroid satisfying the rows.
  * premise_certificates: for premises involving auxiliary variables, an exact certificate that the
    premise CMI T satisfies T(g) <= 0 for every polymatroid g obeying the rows available at that point:
        T + sum_r y_r * e_r + sum_s z_s * row_s == 0 identically,  sum_s z_s * rhs_s == 0,  y >= 0.
  * infeasibility_certificate: y >= 0, z with  sum_r y_r * e_r + sum_s z_s * row_s == 0 identically
    and sum_s z_s * rhs_s == 1; then 0 = y.(e g) + z.rhs >= 1 for any admissible g: contradiction.
Here e_r are elemental Shannon inequalities  H(all) - H(all - i) >= 0,  I(i;j|K) >= 0  over the ground set.

Usage:  python3 -I replay.py [certificates.json]
"""
import json
import sys
from fractions import Fraction as Fr
from itertools import combinations

ORIG = '12345'


def subsets_cardlex():
    out = []
    for k in range(1, 6):
        for c in combinations(ORIG, k):
            out.append(frozenset(c))
    return out


def as_set(s):
    return frozenset(s)


def h_from_vector(vec):
    keys = subsets_cardlex()
    assert len(vec) == 31
    h = {frozenset(): Fr(0)}
    for k, v in zip(keys, vec):
        h[k] = Fr(v)
    return h


def cmi_form(A, B, C):
    """I(A;B|C) as dict frozenset -> coefficient (empty set dropped)."""
    A, B, C = as_set(A), as_set(B), as_set(C)
    d = {}
    for S, c in ((A | C, 1), (B | C, 1), (A | B | C, -1), (C, -1)):
        if S:
            d[S] = d.get(S, 0) + c
    return {S: c for S, c in d.items() if c}


def add(acc, form, coef):
    for S, c in form.items():
        acc[S] = acc.get(S, 0) + coef * c


def elemental_list(ground):
    g = sorted(ground)
    out = []
    full = frozenset(g)
    for i in g:
        out.append(('FD', i, None, frozenset(), {full: 1, full - {i}: -1}))
    for i, j in combinations(g, 2):
        rest = [x for x in g if x not in (i, j)]
        for r in range(len(rest) + 1):
            for K in combinations(rest, r):
                out.append(('CI', i, j, frozenset(K), cmi_form(i, j, K)))
    return out


def check_ray(h):
    """polymatroid, tight, extreme (rank of tight elemental rows = 30)."""
    rows = elemental_list(ORIG)
    vals = []
    for kind, i, j, K, form in rows:
        v = sum(c * h[S] for S, c in form.items())
        assert v >= 0, 'not a polymatroid'
        vals.append(v)
    tight_fd = all(v == 0 for (kind, *_), v in zip(rows, vals) if kind == 'FD')
    tight = [form for (kind, i, j, K, form), v in zip(rows, vals) if v == 0]
    keys = subsets_cardlex()
    M = [[Fr(f.get(S, 0)) for S in keys] for f in tight]
    r = 0
    for c in range(31):
        p = next((i for i in range(r, len(M)) if M[i][c] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        for i in range(len(M)):
            if i != r and M[i][c] != 0:
                f = M[i][c] / M[r][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r])]
        r += 1
    return tight_fd, r, len(tight)


def row_form(row, h, steps_so_far):
    """Return (form, rhs) for an equality row, after checking it is justified."""
    t = row['type']
    if t == 'value':
        S = as_set(row['set'])
        assert S and S <= set(ORIG), 'value row on non-original set'
        return {S: 1}, h[S]
    st = next((s for s in steps_so_far if s['aux'] == row['aux']), None)
    assert st is not None, 'row refers to an auxiliary variable not yet introduced'
    w = row['aux']
    A, B, C, D = (as_set(st[k]) for k in 'ABCD')
    if t == 'function_of':
        X = as_set(row['of'])
        assert X in (B | D, C | D), 'function_of row not justified by the lemma'
        return {X | {w}: 1, X: -1}, Fr(0)
    if t == 'markov':
        assert as_set(row['A']) == A and as_set(row['rest']) == B | C | D, 'markov row not justified'
        return cmi_form(A, B | C | D, {w}), Fr(0)
    raise ValueError(t)


def check_certificate(cert, ground, h, steps_so_far, target=None):
    els = {(k, i, j, K): f for k, i, j, K, f in elemental_list(ground)}
    acc = {}
    if target is not None:
        add(acc, target, 1)
    for key, v in cert['y']:
        v = Fr(v)
        assert v >= 0, 'negative multiplier on an inequality'
        if key['type'] == 'CI':  # I(i;j|K) is symmetric in i, j
            i, j = sorted((key['i'], key['j']))
            k = ('CI', i, j, as_set(key.get('K', '')))
        else:
            k = ('FD', key['i'], None, frozenset())
        assert k in els, 'unknown elemental inequality %r' % (key,)
        add(acc, els[k], v)
    zb = Fr(0)
    for row, v in cert['z']:
        v = Fr(v)
        form, rhs = row_form(row, h, steps_so_far)
        add(acc, form, v)
        zb += v * rhs
    assert all(c == 0 for c in acc.values()), 'linear identity fails'
    want = Fr(0) if target is not None else Fr(1)
    assert zb == want, 'right-hand side %s != %s' % (zb, want)
    return len(cert['y']), len(cert['z'])


def replay_entry(name, e):
    h = h_from_vector(e['vector'])
    tight, rank, ntight = check_ray(h)
    assert tight and rank == 30, 'not a tight extreme ray'
    steps = e['steps']
    ground = set(ORIG)
    introduced = []
    log = []
    for t, st in enumerate(steps):
        A, B, C, D = (as_set(st[k]) for k in 'ABCD')
        assert A and B and C and not (A & B or A & C or B & C or D & (A | B | C))
        assert st['aux'] not in ground
        for (P, Q, Rr) in ((A, B, C | D), (A, C, B | D)):
            if (P | Q | Rr) <= set(ORIG):
                v = sum(c * h[S] for S, c in cmi_form(P, Q, Rr).items())
                assert v == 0, 'premise not a zero of the ray'
                log.append('step %d premise I(%s;%s|%s)=0 on the ray' % (t, ''.join(sorted(P)), ''.join(sorted(Q)), ''.join(sorted(Rr))))
            else:
                pc = next((p for p in e['premise_certificates'] if p['step'] == t and as_set(p['statement']['A']) == P
                           and as_set(p['statement']['B']) == Q and as_set(p['statement']['C']) == Rr), None)
                assert pc is not None, 'missing premise certificate'
                T = cmi_form(P, Q, Rr)
                stored = {as_set(k): v for k, v in pc['certificate']['target'].items()}
                assert stored == T, 'stored target differs from premise'
                ny, nz = check_certificate(pc['certificate'], ground, h, introduced, target=T)
                log.append('step %d premise I(%s;%s|%s)=0 forced (exact certificate, %d+%d terms)' % (
                    t, ''.join(sorted(P)), ''.join(sorted(Q)), ''.join(sorted(Rr)), ny, nz))
        introduced.append(st)
        ground.add(st['aux'])
    ny, nz = check_certificate(e['infeasibility_certificate'], ground, h, introduced)
    log.append('infeasibility certificate verified (%d inequality terms, %d equality multipliers, ground %d)' % (ny, nz, len(ground)))
    return log


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else 'certificates.json'
    data = json.load(open(path))
    results = {}
    for group in ('targets', 'other_undecided'):
        for name, e in sorted(data[group].items(), key=lambda kv: int(kv[0])):
            try:
                log = replay_entry(name, e)
                ok = True
            except AssertionError as ex:
                log, ok = ['FAILED: %s' % ex], False
            results[name] = ok
            print('[%s] ray %s: %s' % (group, name, 'NOT ENTROPIC (certified)' if ok else 'CHECK FAILED'))
            for line in log:
                print('    ' + line)
    tgt = ['333', '419', '612', '874', '1313']
    print(json.dumps({'all_targets_certified_non_entropic': all(results.get(k) for k in tgt),
                      'targets': {k: results.get(k) for k in tgt},
                      'other_undecided_certified': sum(results.get(k, False) for k in data['other_undecided']),
                      'other_undecided_total': len(data['other_undecided'])}))


if __name__ == '__main__':
    main()
