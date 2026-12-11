"""Doubly degenerate family: parts A (contains e), Z (|Z|>=3), B (contains f); no A-B edges;
A-Z weights alpha_z*rho_a, Z-B weights gamma_z*sigma_b (rank one, integers); arbitrary internal edges.
Writes ray input and runs ./ray; reports leading coefficients."""
import random, subprocess, itertools, sys
def build(nA, nZ, nB, pA, pZ, pB, rng, wmax=5):
    A = list(range(nA)); Z = list(range(nA, nA+nZ)); B = list(range(nA+nZ, nA+nZ+nB))
    E = []
    E.append((A[0], A[1], rng.randint(1, wmax)))       # e
    E.append((B[0], B[1], rng.randint(1, wmax)))       # f
    for u, v in itertools.combinations(A, 2):
        if (u, v) != (A[0], A[1]) and rng.random() < pA: E.append((u, v, rng.randint(1, wmax)))
    for u, v in itertools.combinations(B, 2):
        if (u, v) != (B[0], B[1]) and rng.random() < pB: E.append((u, v, rng.randint(1, wmax)))
    for u, v in itertools.combinations(Z, 2):
        if rng.random() < pZ: E.append((u, v, rng.randint(1, wmax)))
    al = [rng.randint(1, wmax) for _ in Z]; rh = [rng.randint(1, wmax) for _ in A]
    ga = [rng.randint(1, wmax) for _ in Z]; si = [rng.randint(1, wmax) for _ in B]
    for i, z in enumerate(Z):
        for j, a in enumerate(A): E.append((a, z, al[i]*rh[j]))
        for j, b in enumerate(B): E.append((z, b, ga[i]*si[j]))
    n = nA+nZ+nB
    return n, E
def run(n, E):
    s = f"{n} {len(E)}\n" + "".join(f"{u} {v} {w}\n" for u, v, w in E) + "0 1\n"
    out = subprocess.run(['./ray'], input=s, capture_output=True, text=True).stdout
    return s, out
if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    for (nA, nZ, nB) in [(2,3,2),(3,3,2),(3,3,3),(2,4,2),(4,3,2),(3,4,3)]:
        for trial in range(3):
            n, E = build(nA, nZ, nB, 0.6, 0.5, 0.6, rng)
            s, out = run(n, E)
            lines = out.split('\n')
            print((nA,nZ,nB), 'm=',len(E), ' | '.join(l for l in lines[:5] if l), lines[-2] if len(lines)>1 else '')
