"""Exact-rational assembly of ring bounds from the referee's certified open/ring gaps (indep_output.txt),
plus brute-force checks of the window-counting step behind Knabe's theorem and #482's weighted lift."""
from fractions import Fraction as Fr
from itertools import combinations

eps = {3: Fr(499999999, 10**9), 4: Fr(52344931, 125000000), 5: Fr(378303587, 10**9),
       6: Fr(14305927, 40000000), 7: Fr(171966367, 500000000)}          # referee-certified open eps_n
ring = {3: Fr(157142857, 200000000), 4: Fr(57142857, 200000000), 5: Fr(201668539, 500000000),
        6: Fr(74672683, 250000000), 7: Fr(175158643, 500000000)}        # referee-certified ring gaps
pkg = {7: Fr(343932689, 10**9)}

def knabe(n, e): return Fr(n-1, n-2)*(e - Fr(1, n-1))                   # valid for m > n
def gm(n, e): return Fr(5, 6)*Fr(n*n+n, n*n-4)*(e - Fr(6, n*(n+1)))     # valid for m > 2n

def weighted_counts(c, m):
    """ring of m bonds, blocks of len(c) consecutive bonds with weights c, all m translates.
    Returns diag coefficient and the coefficient of {h_k,h_l} for each unordered pair at ring distance d."""
    w = len(c); coef = {}
    diag = 0
    for x in range(m):
        blk = [((x+j) % m, c[j]) for j in range(w)]
        assert len({k for k, _ in blk}) == w
        for k, ck in blk:
            if k == 0: diag += ck*ck
        for (k, ck), (l, cl) in combinations(blk, 2):
            key = tuple(sorted((k, l)))
            coef[key] = coef.get(key, 0) + ck*cl
    byd = {}
    for (k, l), v in coef.items():
        d = min(l-k, m-(l-k)); byd.setdefault(d, set()).add(v)
    return diag, byd

def lift_ok(c, m):
    """the Knabe-type step needs: adjacent coefficient == s1 for every adjacent pair, all others <= s1"""
    diag, byd = weighted_counts(c, m)
    s1 = sum(c[j]*c[j+1] for j in range(len(c)-1))
    return byd.get(1) == {s1} and all(max(v) <= s1 for d, v in byd.items() if d >= 2), diag, s1

if __name__ == "__main__":
    print("Knabe/GM from referee-certified eps_n (exact rationals):")
    for n in range(4, 8):
        print("  n=%d  Knabe(m>%d) >= %.9f   GM(m>%d) >= %.9f" % (n, n, float(knabe(n, eps[n])), 2*n, float(gm(n, eps[n]))))
    print("  package's own eps_7 bound -> Knabe %.9f (=531798067/2500000000? %s), GM %.9f"
          % (float(knabe(7, pkg[7])), knabe(7, pkg[7]) == Fr(531798067, 2500000000), float(gm(7, pkg[7]))))
    # uniform over even m >= 4 exactly as the package splits it
    uni = min(ring[4], ring[6], knabe(7, eps[7]), gm(7, eps[7]))
    print("  even m>=4 (m=4,6 direct; 8..14 Knabe n=7; >=16 GM n=7): %.9f" % float(uni))
    # odd rings: m=3,5,7 direct, 9..13 Knabe n=7, >=15 GM n=7
    uni_all = min(ring[3], ring[4], ring[5], ring[6], ring[7], knabe(7, eps[7]), gm(7, eps[7]))
    print("  ALL m>=3 incl. odd (adds referee-certified rings m=3,5,7): %.9f" % float(uni_all))
    print("  odd m=7 without a direct ring certificate: only Knabe n=6 = %.6f" % float(knabe(6, eps[6])))

    print("Window counting (unweighted Knabe: c = (1,)*(n-1)): does the counting step hold on the m > n range?")
    for n in (4, 5, 6, 7):
        good = [m for m in range(n, 3*n) if lift_ok([1]*(n-1), m)[0]]
        print("  n=%d: counting holds for every m from %d up to %d (theorem uses m > n: covered)" % (n, good[0], 3*n-1))
        assert good[0] <= n+1 and all(lift_ok([1]*(n-1), m)[0] for m in range(n+1, 4*n))
    c = [10, 14, 16, 16, 14, 10]
    ok_m = [m for m in range(7, 30) if lift_ok(c, m)[0]]
    print("#482 weights %s: counting step holds for L in %s (claimed L>=13)" % (c, ok_m))
    _, diag, s1 = lift_ok(c, 13)
    s0, S = sum(x*x for x in c), sum(c)
    print("  s0=%d s1=%d sum c=%d -> bound (S*gamma - (s0-s1))/s1" % (s0, s1, S))
    for name, gmm in (("#482 claimed gamma 2359/500", Fr(2359, 500)), ("referee-certified gamma", Fr(4722518961, 10**9))):
        lb = (S*gmm - (s0 - s1))/s1
        print("  %s -> %s = %.9f" % (name, lb if gmm.denominator < 10**4 else "", float(lb)))
    assert (S*Fr(2359, 500) - (s0 - s1))/s1 == Fr(1609, 6150)
