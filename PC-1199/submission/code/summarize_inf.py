"""Table of the strong-disorder certificates (bounds valid for every sigma >= sigma0 and every hbar).
usage: python summarize_inf.py outdir cert_inf1.jsonl [cert_inf2.jsonl ...]
Bounds rounded OUTWARD to 6 decimals."""
import sys, json, math, os

outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
recs = {}
for fn in sys.argv[2:]:
    for l in open(fn):
        d = json.loads(l)
        recs[(float(d["sigma0"]), d["t"])] = d
down = lambda x: math.floor(x * 1e6) / 1e6
up = lambda x: math.ceil(x * 1e6) / 1e6
keys = ["t", "sigma0", "certified", "gap_lower", "gap_upper", "num_gap_inf", "n_plus1", "n_minus1", "blocks",
        "max_eps", "max_radPerp", "clus_rad_max", "seconds"]
rows = []
for (s0, t), d in sorted(recs.items()):
    rows.append(dict(t=t, sigma0=d["sigma0"], certified=d["certified"], gap_lower=down(d["gap_lower"]),
                     gap_upper=up(d["gap_upper"]), num_gap_inf=d["num_gap_inf"], n_plus1=d["n_eig_plus1"],
                     n_minus1=d["n_eig_minus1"], blocks=d["nblocks"], max_eps=d["max_eps"],
                     max_radPerp=d["max_radPerp"], clus_rad_max=d.get("clus_rad_max", 1e-3), seconds=d["seconds"]))
with open(os.path.join(outdir, "gaps_strong_disorder.csv"), "w", newline="\n") as f:
    f.write(",".join(keys) + "\n")
    for r in rows:
        f.write(",".join(("%.6f" % r[k]) if k in ("gap_lower", "gap_upper") else ("%.10f" % r[k]) if k == "num_gap_inf"
                         else ("%.2e" % r[k]) if k in ("max_eps", "max_radPerp", "clus_rad_max") else str(r[k])
                         for k in keys) + "\n")
lines = ["# Strong-disorder certificates: Delta(t; sigma, hbar) for ALL sigma >= sigma0 and ALL real hbar", "",
         "Entry = certified [lower, upper], rounded outward to 6 decimals; both bounds hold at every sigma >= sigma0",
         "and every hbar. num = numerical gap of the sigma -> infinity limit P_K (W x conj W) P_K (not rigorous).", ""]
s0s = sorted({k[0] for k in recs})
ts = sorted({k[1] for k in recs})
lines.append("| t | " + " | ".join("sigma >= %g" % s for s in s0s) + " | num (sigma = inf) | #(+1) | #(-1) |")
lines.append("|---|" + "---|" * (len(s0s) + 3))
for t in ts:
    cells, num, cnt = [], "", ("", "")
    for s in s0s:
        d = recs.get((s, t))
        if d is None:
            cells.append("")
            continue
        cells.append(("[%.6f, %.6f]" % (down(d["gap_lower"]), up(d["gap_upper"]))) + ("" if d["certified"] else " (NC)"))
        num, cnt = "%.7f" % d["num_gap_inf"], (d["n_eig_plus1"], d["n_eig_minus1"])
    lines.append("| %d | " % t + " | ".join(cells) + " | %s | %s | %s |" % (num, cnt[0], cnt[1]))
with open(os.path.join(outdir, "strong_disorder.md"), "w", newline="\n") as f:
    f.write("\n".join(lines) + "\n")
print("records:", len(recs), "all certified:", all(d["certified"] for d in recs.values()))
