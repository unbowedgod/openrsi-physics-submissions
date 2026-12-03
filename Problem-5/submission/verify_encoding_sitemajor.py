"""Verify canonical, positive Hermitian I/X/Y/Z strings. Site-major row-major modes, with adjacent spin modes."""
import argparse
from collections import Counter
from pathlib import Path

pop = getattr(int, "bit_count", lambda value: bin(value).count("1"))

def verify(L, rows):
    sites = L**2
    modes = 2 * sites
    if len(rows) != 2*modes:
        raise ValueError("wrong number of Majoranas")
    if any(len(row) != modes or set(row) - set("IXYZ") for row in rows):
        raise ValueError("each line must be exactly M characters from IXYZ")
    def mask(row, letters):
        return int("".join("1" if p in letters else "0" for p in row), 2)
    masks = [(mask(row, "XY"), mask(row, "ZY")) for row in rows]
    for i, (x, z) in enumerate(masks):
        for j in range(i):
            xx, zz = masks[j]
            if pop((x & zz) ^ (z & xx)) % 2 != 1:
                raise ValueError(f"Majoranas {i} and {j} commute")
    counts, weights = Counter(), Counter()
    seen = set()
    def term(kind, *indices):
        x = z = 0
        for idx in indices:
            xx, zz = masks[idx]
            x ^= xx
            z ^= zz
        if not (x or z) or (x,z) in seen:
            raise ValueError("duplicate or identity term")
        seen.add((x,z))
        counts[kind] += 1
        weights[kind] += pop(x | z)
    for y in range(L):
        for x in range(L):
            site = L*y + x
            term("onsite", 4*site, 4*site+1, 4*site+2, 4*site+3)
            for spin in range(2):
                u = 4*site + 2*spin
                term("number", u, u+1)
                for yy, xx in ((y+1, x), (y, x+1)):
                    if yy < L and xx < L:
                        v = 4*(yy*L + xx) + 2*spin
                        term("hop", u, v+1)
                        term("hop", v, u+1)
    if counts != {"hop":8*L*(L-1), "number":2*sites, "onsite":sites}:
        raise ValueError(f"bad term counts {counts}")
    print(f"L={L} qubits={modes} ancillas=0 Majoranas={len(rows)} anticommuting_pairs={len(rows)*(len(rows)-1)//2}")
    print(" ".join(f"{k}={counts[k]}/{weights[k]}" for k in ("hop","number","onsite")) +
          f" distinct_terms={len(seen)} total_weight={sum(weights.values())}")
    return sum(weights.values())

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("L", type=int, choices=(8,16))
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--jw", action="store_true")
    g.add_argument("--table", type=Path)
    args = p.parse_args()
    if args.jw:
        m = 2*args.L**2
        rows = ["Z"*i + p + "I"*(m-i-1) for i in range(m) for p in "XY"]
    else:
        rows = args.table.read_text().splitlines()
    weight = verify(args.L, rows)
    if args.jw and weight != 4*args.L*(args.L-1)*(2*args.L+4) + 4*args.L**2:
        raise ValueError("Jordan-Wigner calibration failed")
