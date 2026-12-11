"""Aggregate certified runs into a CSV and a markdown table.
usage: python summarize.py outdir file1.jsonl [file2.jsonl ...]
Bounds are rounded OUTWARD to 6 decimals (lower bound down, upper bound up)."""
import sys, json, math, os
from collections import defaultdict

outdir = sys.argv[1]
os.makedirs(outdir, exist_ok=True)
pts = {}
for fn in sys.argv[2:]:
    for l in open(fn):
        d = json.loads(l)
        pts[(d["t"], "%g" % float(d["sigma"]), "%g" % float(d["hbar"]))] = d   # "0.40" and "0.4" are one point

down = lambda x: math.floor(x * 1e6) / 1e6
up = lambda x: math.ceil(x * 1e6) / 1e6
rows = []
for (t, s, h), d in sorted(pts.items(), key=lambda kv: (float(kv[0][2]), float(kv[0][1]), kv[0][0])):
    rows.append(dict(t=t, sigma=s, hbar=h, certified=d["certified"], gap_lower=down(d["gap_lower"]),
                     gap_upper=up(d["gap_upper"]), width=d["gap_upper"] - d["gap_lower"],
                     n_plus1=d["n_eig_plus1"], n_minus1=d["n_eig_minus1"], blocks=d["nblocks"],
                     max_eps=d["max_eps"], methods="+".join(d.get("methods", [])), seconds=d["seconds"]))
with open(os.path.join(outdir, "gaps_certified.csv"), "w", newline="\n") as f:
    keys = list(rows[0].keys())
    f.write(",".join(keys) + "\n")
    for r in rows:
        f.write(",".join(("%.6f" % r[k]) if k in ("gap_lower", "gap_upper") else
                         ("%.2e" % r[k]) if k in ("width", "max_eps") else str(r[k]) for k in keys) + "\n")

# markdown: one table per hbar, rows sigma, columns t, entries = certified lower bound (6 dp)
by_h = defaultdict(dict)
ts = sorted({r["t"] for r in rows})
for r in rows:
    by_h[r["hbar"]][(r["sigma"], r["t"])] = r
lines = ["# Certified gaps Delta(t; sigma, hbar) of the BKP transfer matrix",
         "",
         "Entry = certified interval [lower, upper] for Delta, rounded outward to 6 decimals; a single number is",
         "the certified lower bound where the interval is narrower than 5e-7 (full intervals: gaps_certified.csv).",
         "'min over t' = smallest certified lower bound in the row. Points marked '(NC)' are not certified.", ""]
allcert = all(r["certified"] for r in rows)
lines.append("All %d points certified: %s. Max interval width: %.1e. Max eps = ||I - R X||: %.1e." % (
    len(rows), allcert, max(r["width"] for r in rows), max(r["max_eps"] for r in rows)))
lines.append("")
for h in sorted(by_h, key=float):
    sig = sorted({k[0] for k in by_h[h]}, key=float)
    tt = sorted({k[1] for k in by_h[h]})
    lines.append("## hbar = %s" % h)
    lines.append("")
    lines.append("| sigma | " + " | ".join("t=%d" % t for t in tt) + " | min over t |")
    lines.append("|---|" + "---|" * (len(tt) + 1))
    for s in sig:
        cells = []
        lows = []
        for t in tt:
            r = by_h[h].get((s, t))
            if r is None:
                cells.append("")
                continue
            lows.append(r["gap_lower"])
            c = "%.6f" % r["gap_lower"] if r["width"] < 5e-7 else "[%.6f, %.6f]" % (r["gap_lower"], r["gap_upper"])
            cells.append(c + ("" if r["certified"] else " (NC)"))
        lines.append("| %s | " % s + " | ".join(cells) + " | %.6f |" % min(lows))
    lines.append("")
with open(os.path.join(outdir, "tables.md"), "w", newline="\n") as f:
    f.write("\n".join(lines) + "\n")
print("points:", len(rows), "all certified:", allcert)
