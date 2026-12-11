"""Local exact-integer certificate for a subinterval of PC-705, Python + NumPy."""

import os
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
                 "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from fractions import Fraction as F
import numpy as np


S = 1 << 24          # speed and height units
T = 1 << 34          # time units
W = 1 << 38          # units for excursion distance
Q = 1 << 18          # units for inverse derivative
LIMIT = (1 << 63) - 1


def ceil(value):
    return -(-value.numerator // value.denominator)


def bounded(value):
    if not 0 <= value <= LIMIT:
        raise OverflowError(value)
    return value


def product_ratio(left, right, denominator, up=False):
    """Directed integer product/division for nonnegative inputs."""
    if min(int(np.min(left)), int(np.min(right))) < 0 or int(np.min(denominator)) <= 0:
        raise ArithmeticError("invalid interval endpoint")
    bounded(int(np.max(left))*int(np.max(right)))
    product = left*right
    return -((-product)//denominator) if up else product//denominator


class Side:
    """Uniform radial cells, rational feedback majorant a*x/(1+c*x)."""

    def __init__(self, a, cap, curvature, n):
        self.n = n
        self.cap = cap
        self.width = cap / n
        d = curvature * cap
        self.ceiling = bounded(ceil(S * a * cap / (1+d)))
        # Evaluate all endpoints on an integer lattice with directed rounding.
        i = np.arange(n+1, dtype=np.int64)
        dlo, dhi = (S*d).__floor__(), ceil(S*d)
        bounded(S+2*n*max(abs(dlo), abs(dhi)))
        zlo = S+(dlo*i)//n
        zhi = S-((-dhi*i)//n)
        numerator_lo = product_ratio(int(S*a*cap), i, n)
        numerator_hi = product_ratio(ceil(S*a*cap), i, n, up=True)
        lower = product_ratio(numerator_lo, S, zhi)
        self.speeds = np.minimum(self.ceiling, product_ratio(numerator_hi, S, zlo, up=True))
        if d < 0:
            bounded(2*self.ceiling+1)
            self.height = (self.speeds[:-1]+self.speeds[1:]+1)//2
        else:
            j = 2*i[:-1]+1
            zmid = S+(dlo*j)//(2*n)
            mid = product_ratio(ceil(S*a*cap), j, 2*n, up=True)
            self.height = np.minimum(self.ceiling, product_ratio(mid, S, zmid, up=True))
        # Exact level width is a*dx/(z_i*z_{i+1}). Multiplying by the
        # average endpoint level avoids subtracting nearly equal squares.
        width_lower = product_ratio(int(W*a*self.width), S, zhi[:-1])
        width_lower = product_ratio(width_lower, S, zhi[1:])
        bounded(2*self.ceiling)
        self.area = product_ratio(width_lower, lower[:-1]+lower[1:], 2*S)
        near = np.minimum(zlo[:-1], zlo[1:])
        square = product_ratio(near, near, S)
        self.inv_slope = product_ratio(square, int(Q/a), S)
        self.dist = product_ratio(ceil(W*cap), n-i[:-1], n, up=True)

    def excursions(self, input_speed):
        # Lower Darboux bound in feedback levels. The suffix minimum
        # allows an arbitrary nonmonotone actual feedback below its graph.
        bounded(int(self.inv_slope.max())*S)
        if int(input_speed.min()) <= 0:
            raise ArithmeticError("vanishing input speed on an open cell")
        weight = np.minimum.accumulate(((self.inv_slope*S)//input_speed)[::-1])[::-1]
        bounded(int(weight.max())*int(self.area.max()))
        increments = (self.area*weight)//Q
        bounded(self.n*int(increments.max()))
        return np.cumsum(increments)

    def updated(self, costs, distances, previous):
        # The first strict inequality rules out its test speed. At exhaustion
        # of the cost grid the global feedback ceiling is always available.
        indices = np.minimum(np.searchsorted(costs, distances, side="right")+1, self.n)
        return np.minimum(previous, self.speeds[indices])

    def gain(self, velocity):
        # Travel times rounded down produce a faster upper comparison ramp.
        # Any prefix of an increasing cell has mean at most its full-cell mean.
        numerator = bounded(int(T*S*self.width))
        travel = numerator // velocity
        bounded(self.n*int(travel.max()))
        start = np.cumsum(travel)-travel
        used = np.minimum(travel, np.maximum(0, T-start))
        bounded(T*self.ceiling)
        return F(int(np.dot(used, self.height))+(T-int(used.sum()))*self.ceiling, T*S)


def gains(a, lo, m, ratio, n, steps):
    p = Side(a, ratio, lo, n)
    # po, pi, mo, mi: outward/inward on the positive/negative side.
    po = np.full(n, m.ceiling, dtype=np.int64)
    pi = np.full(n, p.ceiling, dtype=np.int64)
    mo, mi = pi.copy(), po.copy()
    for _ in range(steps):
        po, pi, mo, mi = (
            m.updated(m.excursions(mi), p.dist, po),
            p.updated(p.excursions(po), p.dist, pi),
            p.updated(p.excursions(pi), m.dist, mo),
            m.updated(m.excursions(mo), m.dist, mi))
    return p.gain(pi), m.gain(mi)


def exclude(a, lo, hi, n, steps, verbose=False):
    ratio = a/(1-hi)
    m = Side(a, F(1), -hi, n)
    for index in range(70):
        positive, negative = gains(a, lo, m, ratio, n, steps)
        if verbose:
            print(index+1, float(ratio), float(positive), float(negative))
        if positive < 1:
            return index+1, 1-positive
        # Round upward to control denominators in the next positive cap.
        new_ratio = F(ceil((1 << 23)*negative), 1 << 23)
        if new_ratio >= ratio:
            break
        ratio = new_ratio
    return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--slope", type=F, default=F(15707,10000))
    parser.add_argument("--lo", type=F, default=F(0))
    parser.add_argument("--hi", type=F, default=F(7,10))
    parser.add_argument("--cells", type=int, help="override adaptive radial resolution")
    parser.add_argument("--steps", type=int, default=20)
    parser.add_argument("--box", action="store_true")
    args = parser.parse_args()
    a, lo, hi, n, steps = args.slope, args.lo, args.hi, args.cells, args.steps
    if not (F(3,2) <= a < F(11,7) and 0 <= lo <= hi <= F(7,10)
            and (n is None or 1 <= n <= 262144) and steps >= 1):
        raise ValueError("invalid comparison parameters")
    if args.box:
        print("box", exclude(a, lo, hi, n or 4096, steps, True))
        return
    if lo != 0 or hi != F(7,10) or a*a/(2+a) > hi:
        raise ValueError("full depth cover required")
    pending = [(lo, hi, 0)]
    leaves = tests = maxrounds = maxdepth = 0
    mingap = F(1)
    grids = {}
    while pending:
        low, high, depth = pending.pop()
        cells = n
        if cells is None:
            cells = (512 if high > F(1,10) else 1536 if high > F(1,20)
                     else 4096 if high > F(1,40) else 12288 if high > F(1,80)
                     else 24576)
        result = exclude(a, low, high, cells, steps)
        tests += 1
        if result:
            iterations, gap = result
            leaves += 1
            maxrounds = max(maxrounds, iterations)
            maxdepth = max(maxdepth, depth)
            mingap = min(mingap, gap)
            grids[cells] = grids.get(cells, 0)+1
        else:
            if depth == 18:
                raise ArithmeticError(f"unexcluded depth [{low},{high}]")
            mid = (low+high)/2
            pending.extend(((mid, high, depth+1),(low, mid, depth+1)))
    print(f"PASS a={a} y=[{lo},{hi}] sweeps={steps} grid_leaves={sorted(grids.items())}")
    print(f"tested={tests} leaves={leaves} max_bisections={maxdepth} max_cap_evaluations={maxrounds}")
    print(f"minimum_final_gain_gap={mingap}")


if __name__ == "__main__":
    main()
