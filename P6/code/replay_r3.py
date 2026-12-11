"""R3 clean replay with an independent exact implementation.

Independent of m3exact.py in two ways:
  * group elements and their signs come from exact Pauli multiplication of the generators
    (stab.group_arrays phase tracking), NOT from the weight rule lambda = (-1)^{wt/2};
  * twisted sums are computed directly as a +-1 matrix product (no Walsh-Hadamard transform).
Checks, with exact int64 integers scaled by 7^{N/2}:  7|L''(K)| <= D''(K)  and D''(K) > 0.
  full:    every code, output j and twist K for N <= 12
  sampled: random (code, j, K) for N = 14..20, compared with the m3exact numbers.
"""
import os, sys, json, hashlib, random, glob, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m3scan import load_magma, code_generators
from m3exact import accumulate_int, wht_int
from stab import group_arrays

BASE = os.environ.get('P6_DB', 'data/munemasa/')


def gens_with_phases(rows, N):
    """generators (k,x,z) of the Choi group: rows and w*rows, sign from the weight rule on GENERATORS
    only; all other signs are produced by exact multiplication."""
    gx, gz = code_generators(rows, N)
    gens = []
    for x, z in zip(gx.tolist(), gz.tolist()):
        w = bin(x | z).count('1')
        lam = 1 if w % 4 == 0 else -1
        k = ((0 if lam == 1 else 2) + bin(x & z).count('1')) % 4
        gens.append((k, x, z))
    return gens


def direct(rows, N, j, Ks=None):
    k, x, z = group_arrays(gens_with_phases(rows, N))
    xz = np.bitwise_count(x & z).astype(np.int64)
    e = (k - xz) % 4
    assert np.all((e == 0) | (e == 2))
    lam = np.where(e == 0, 1, -1).astype(np.int64)
    s = (x | z)
    w = np.bitwise_count(s).astype(np.int64)
    assert np.all(w % 2 == 0)
    val = lam * (7 ** ((N - w) // 2))
    bj = np.uint64(1 << j)
    xj = (x & bj) != 0
    zj = (z & bj) != 0
    low = np.uint64((1 << j) - 1)
    msk = (s & low) | ((s >> np.uint64(1)) & ~low)
    n = N - 1
    if Ks is None:
        Ks = np.arange(1 << n, dtype=np.uint64)
    Ks = np.asarray(Ks, dtype=np.uint64)
    out = []
    sel0 = (~xj) & (~zj)
    sel1 = xj & (~zj)
    m0, v0 = msk[sel0], val[sel0]
    m1, v1 = msk[sel1], val[sel1]
    for K in Ks:
        D = int(np.sum(v0 * (1 - 2 * (np.bitwise_count(m0 & K) & 1).astype(np.int64))))
        L = int(np.sum(v1 * (1 - 2 * (np.bitwise_count(m1 & K) & 1).astype(np.int64))))
        out.append((D, L))
    return out


def sha(p):
    return hashlib.sha256(open(p, 'rb').read()).hexdigest()


if __name__ == '__main__':
    rep = {'sha256': {}, 'full': {}, 'sampled': {}}
    for f in sorted(glob.glob(BASE + '*.magma')):
        rep['sha256'][f.split('/')[-1].split('\\')[-1]] = sha(f)
    t0 = time.time()
    for L in [4, 6, 8, 10, 12]:
        codes = load_magma(os.path.join(BASE, f'{L}.magma'))
        beat = tie = nonpos = 0
        cases = 0
        for ci, (N, rows) in enumerate(codes):
            for j in range(N):
                for (D, Lv) in direct(rows, N, j):
                    cases += 1
                    if D <= 0:
                        nonpos += 1
                    elif 7 * abs(Lv) > D:
                        beat += 1
                    elif 7 * abs(Lv) == D:
                        tie += 1
        rep['full'][L] = {'codes': len(codes), 'cases': cases, 'beat': beat, 'tie': tie, 'nonpos': nonpos}
        print('full', L, rep['full'][L], '%.0fs' % (time.time() - t0), flush=True)
    rng = random.Random(2026)
    for L, ns in [(14, 60), (16, 60), (18, 40), (20, 30)]:
        codes = load_magma(os.path.join(BASE, f'{L}.magma'))
        agree = 0
        worst = None
        for _ in range(ns):
            ci = rng.randrange(len(codes)); N, rows = codes[ci]
            j = rng.randrange(N); n = N - 1
            Ks = [rng.randrange(1 << n) for _ in range(8)]
            dd = direct(rows, N, j, Ks)
            gx, gz = code_generators(rows, N)
            h0 = np.zeros(1 << n, dtype=np.int64); h1 = np.zeros(1 << n, dtype=np.int64)
            accumulate_int(gx, gz, N, j, h0, h1); wht_int(h0); wht_int(h1)
            for K, (D, Lv) in zip(Ks, dd):
                assert D == int(h0[K]) and abs(Lv) == abs(int(h1[K])), (L, ci, j, K)
                assert D > 0 and 7 * abs(Lv) <= D
                agree += 1
        rep['sampled'][L] = {'triples': agree, 'all_equal_to_WHT_pipeline': True}
        print('sampled', L, rep['sampled'][L], '%.0fs' % (time.time() - t0), flush=True)
    json.dump(rep, open('replay_r3.json', 'w'), indent=1)
    print('R3 replay OK')
