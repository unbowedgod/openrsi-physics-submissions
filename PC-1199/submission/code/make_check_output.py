"""Build check_output.txt from the stored run data (no recomputation; every number is read from submission/data).
usage: python make_check_output.py DATA_DIR > check_output.txt"""
import sys, os, json, glob
from collections import defaultdict

D = sys.argv[1]
J = lambda f: [json.loads(l) for l in open(os.path.join(D, f))] if os.path.exists(os.path.join(D, f)) else []
key = lambda d: (d["t"], "%g" % float(d["sigma"]), "%g" % float(d["hbar"]))
BKP_TABLE_I = {2: (2, 0), 3: (5, 0), 4: (7, 0), 5: (9, 0), 6: (13, 2), 7: (14, 0), 8: (18, 0), 9: (18, 0), 10: (22, 2)}
summary = {}

print("PC-1199: summary of the certification and of the independent checks.")
print("No checking program was run: the catalog lists a Lean statement of the full (uniform-in-t) conjecture, and its")
print("task package (gated Hugging Face dataset) was not accessed. Every number below is read from submission/data.")

print("\n== 1. Model: E|Tr U^t|^2 of the original chain vs Tr T^L (code/check_duality.py) ==")
p = os.path.join(D, "check_duality.out")
lines = open(p).read().splitlines() if os.path.exists(p) else ["MISSING"]
print("\n".join(lines))
summary["duality_ok"] = lines[-1].endswith("OK")

print("\n== 2. Certified grid, t = 1..8 (code/run_grid.py -> data/cert_le8_w*.jsonl) ==")
grid = {}
for f in sorted(glob.glob(os.path.join(D, "cert_le8_w*.jsonl"))):
    for l in open(f):
        d = json.loads(l); grid[key(d)] = d
byt = defaultdict(list)
for d in grid.values():
    byt[d["t"]].append(d)
print("points: %d, all certified: %s" % (len(grid), all(d["certified"] for d in grid.values())))
print("max interval width %.2e, max eps %.2e" % (max(d["gap_upper"] - d["gap_lower"] for d in grid.values()),
                                                 max(d["max_eps"] for d in grid.values())))
for t in sorted(byt):
    L = byt[t]
    m = min(L, key=lambda d: d["gap_lower"])
    cnt = sorted({(d["n_eig_plus1"], d["n_eig_minus1"]) for d in L})
    print("t=%d: %d points, all certified %s, smallest certified lower bound %.6f at (sigma, hbar) = (%s, %s); "
          "+-1 counts %s" % (t, len(L), all(d["certified"] for d in L), m["gap_lower"], m["sigma"], m["hbar"], cnt))
summary["grid_points"] = len(grid)
summary["grid_all_certified"] = all(d["certified"] for d in grid.values())

print("\n== 3. Certified points, t = 9 (data/cert_t9*.jsonl) ==")
t9 = {}
for f in sorted(glob.glob(os.path.join(D, "cert_t9*.jsonl"))):
    for l in open(f):
        d = json.loads(l); t9[key(d)] = d
for k in sorted(t9, key=lambda k: (float(k[2]), float(k[1]))):
    d = t9[k]
    print("t=9 (sigma, hbar) = (%s, %s): certified %s, Delta in [%.9f, %.9f], +-1 counts (%d, %d), %.0f s" % (
        d["sigma"], d["hbar"], d["certified"], d["gap_lower"], d["gap_upper"], d["n_eig_plus1"], d["n_eig_minus1"], d["seconds"]))
summary["t9_points"] = len(t9)
summary["t9_all_certified"] = all(d["certified"] for d in t9.values())

print("\n== 4. Strong disorder: bounds for EVERY sigma >= sigma0 and EVERY hbar (data/cert_inf*.jsonl) ==")
inf = {}
for f in ("cert_inf.jsonl", "cert_inf_s3.jsonl"):
    for d in J(f):
        inf[(float(d["sigma0"]), d["t"])] = d
for (s0, t), d in sorted(inf.items()):
    print("sigma0=%g t=%d: certified %s, Delta in [%.6f, %.6f], +-1 counts (%d, %d), max eps %.1e, max K_perp radius %.1e" % (
        s0, t, d["certified"], d["gap_lower"], d["gap_upper"], d["n_eig_plus1"], d["n_eig_minus1"], d["max_eps"],
        d["max_radPerp"]))
c4 = [d for (s0, t), d in inf.items() if s0 == 4.0]
summary["sigma0_4_t"] = sorted(d["t"] for d in c4 if d["certified"])
summary["sigma0_3_t"] = sorted(d["t"] for (s0, t), d in inf.items() if s0 == 3.0 and d["certified"])
summary["min_gap_lower_sigma_ge_4_t_le_10"] = round(min(d["gap_lower"] for d in c4 if d["certified"]), 9)

print("\n== 5. Unimodular counts vs BKP Table I (arXiv:1805.00931) ==")
ok = True
for t in range(2, 11):
    got = set()
    for d in list(byt.get(t, [])) + ([v for v in t9.values()] if t == 9 else []) + [d for (s0, tt), d in inf.items() if tt == t and d["certified"]]:
        got.add((d["n_eig_plus1"], d["n_eig_minus1"]))
    match = got == {BKP_TABLE_I[t]}
    ok &= match
    print("t=%d: certified %s, BKP Table I %s -> %s" % (t, sorted(got), BKP_TABLE_I[t], "match" if match else "MISMATCH"))
summary["counts_match_bkp"] = ok

print("\n== 6. R2: independent constructions inside the certified intervals ==")
r2 = {}
for d in J("r2_w0.jsonl"):
    r2[key(d)] = d
print("num_gap.py (translation-only blocks, other conventions), points: %d, inside: %d" % (
    len(r2), sum(d["num_inside"] for d in r2.values())))
full = [d for d in r2.values() if "full_inside" in d]
print("check_full.py (full 4^t matrix, t <= 5), points: %d, inside: %d, +-1 counts equal: %d" % (
    len(full), sum(d["full_inside"] for d in full), sum(d["full_counts_match"] for d in full)))
cert_keys = set(grid) | set(t9)
print("certified points without an R2 record: %s" % sorted(cert_keys - set(r2)))
ri = J("r2_inf.jsonl") + J("r2_inf_s3.jsonl")
print("strong disorder: num_gap at 4 (sigma, hbar) per certificate, records: %d, inside: %d" % (
    len(ri), sum(d["num_inside"] for d in ri)))
summary["r2_points"] = len(r2) + len(ri)
summary["r2_all_inside"] = all(d["num_inside"] for d in list(r2.values()) + ri) and all(
    d["full_inside"] and d["full_counts_match"] for d in full)

print("\n== 7. R3: clean replay from a fresh copy of the code ==")
r3 = {key(d): d for d in J("cert_r3_w0.jsonl")}
same = [k for k in r3 if k in grid and all(r3[k][f] == grid[k][f] for f in
        ("gap_lower", "gap_upper", "num_gap", "n_eig_plus1", "n_eig_minus1", "certified"))]
print("grid points replayed: %d, all certified: %s, bit-identical to production: %d" % (
    len(r3), all(d["certified"] for d in r3.values()), len(same)))
r3i = J("cert_r3_inf.jsonl")
prod4 = {d["t"]: d for d in c4}
same_i = [d for d in r3i if all(d[f] == prod4[d["t"]][f] for f in ("gap_lower", "gap_upper", "n_eig_plus1", "n_eig_minus1"))]
print("strong-disorder certificates replayed (sigma0 = 4): %d, bit-identical: %d" % (len(r3i), len(same_i)))
summary["r3_identical"] = (len(same) == len(r3) > 0) and (len(same_i) == len(r3i) > 0)

print("\n== 8. Margin of the floating-point rank step (code/rank_margin.py) ==")
p = os.path.join(D, "rank_margin.out")
print(open(p).read().rstrip() if os.path.exists(p) else "MISSING")

print("\nSUMMARY " + json.dumps(summary))
