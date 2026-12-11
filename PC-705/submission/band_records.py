"""Rebuild the two local state-mesh covers and compare every accepted box."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from r2_replay import one_cpu


HERE = Path(__file__).resolve().parent
MIDDLE = F(157079633, 100000000)
OUTER = F(3927, 2500)


def arctan_sum(x, terms):
    return sum((-1)**i * x**(2*i+1) / (2*i+1) for i in range(terms))


def certificate(band):
    import check_r1 as mesh
    from r2_kernel import trial_gaps

    if band == "middle":
        lo, hi = F(1, 100), F(1, 50)
        slope, max_depth = MIDDLE, 6
        pending = [(F(4, k), F(4, k-1), 0) for k in range(201, 401)]
        header = "lo,hi,radial_cells,bisections,one_minus_positive_gain,trial_ratio_minus_negative_gain"
    else:
        lo, hi = F(1, 50), F(7, 10)
        slope, max_depth = OUTER, 17
        pending = [(lo, hi, 0)]
        header = "lo,hi,radial_cells,bisections,cap_evaluations,one_minus_positive_gain"

    leaves = []
    tested = 0
    while pending:
        left, right, depth = pending.pop()
        tested += 1
        if band == "middle":
            cells = 65536 if left < F(7, 500) else 32768
            result = trial_gaps(mesh, slope, left, right, cells)
            passed = min(result) > 0
        else:
            cells = 768 if left >= F(1, 10) else 2048 if left >= F(1, 20) else 12288
            result = mesh.exclude(slope, left, right, cells, 20)
            passed = result is not None
        if passed:
            leaves.append((left, right, cells, depth, *result))
        elif depth < max_depth:
            mid = (left + right)/2
            pending.extend(((mid, right, depth+1), (left, mid, depth+1)))
        else:
            raise ArithmeticError(f"unexcluded {band} box [{left},{right}]")

    leaves.sort()
    if (leaves[0][0] != lo or leaves[-1][1] != hi or
            any(row[0] >= row[1] for row in leaves) or
            any(a[1] != b[0] for a, b in zip(leaves, leaves[1:])) or
            sum(row[1]-row[0] for row in leaves) != hi-lo):
        raise ArithmeticError(f"{band} depth partition")
    print(f"{band} slope={slope} y=[{lo},{hi}] tested={tested} leaves={len(leaves)}")
    indices = [("positive", 4), ("negative", 5)] if band == "middle" else [("positive", 5)]
    minima = []
    for sign, index in indices:
        row = min(leaves, key=lambda leaf: leaf[index])
        print(f"minimum_{sign}_gap={row[index]} box=[{row[0]},{row[1]}] radial_cells={row[2]}")
        minima.append(row[index])
    body = "".join(",".join(map(str, leaf)) + "\n" for leaf in leaves).encode("ascii")
    digest = sha256(body).hexdigest()
    print(f"data_rows_sha256={digest}")
    if band == "middle":
        expected = (208, 204, [F(173775317983, 288230376151711744),
                               F(3405976406031, 36244969801077751808)])
        if digest != "a6a8d239dd90bf9836282188663e6a870766823befc9f73307d179564a163313":
            raise ArithmeticError("R2 ordered leaf digest")
    else:
        expected = (373, 187, [F(144879597101, 288230376151711744)])
    if (tested, len(leaves), minima) != expected:
        raise ArithmeticError(f"{band} differs from the prior round")
    return (header + "\n").encode("ascii") + body


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-new", action="store_true",
                        help="create missing record files from the full computation")
    args = parser.parse_args()
    core = one_cpu()
    # Machin's identity for pi/2. Alternating partial sums with 9 and 4 terms
    # respectively bound the first term above and the subtracted term below.
    upper = 8*arctan_sum(F(1, 5), 9) - 2*arctan_sum(F(1, 239), 4)
    if not (upper < MIDDLE < OUTER and OUTER**2/(2+OUTER) < F(7, 10)):
        raise ArithmeticError("slope or depth domain")
    print(f"logical_cpu={core} Machin_pi_half_upper={upper}")
    for band in ("middle", "outer"):
        data = certificate(band)
        path = HERE / f"{band}.csv"
        if args.write_new and not path.exists():
            with path.open("xb") as handle:
                handle.write(data)
        if path.read_bytes() != data:
            raise ArithmeticError(f"record bytes differ: {path.name}")
        print(f"PASS {path.name} bytes={len(data)} sha256={sha256(data).hexdigest()}", flush=True)


if __name__ == "__main__":
    main()
