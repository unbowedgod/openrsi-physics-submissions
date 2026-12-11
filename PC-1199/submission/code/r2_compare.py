"""R2: recompute every certified point with the independent constructions and compare.
usage: python r2_compare.py out_prefix worker_id n_workers cert1.jsonl [cert2.jsonl ...]
For each certified point: num_gap.gap (translation-only blocks, bit-1=up, W = F U K, numpy phases, ARPACK/dense)
and, for t <= 5, check_full.full_T (full 4^t matrix, no symmetry). Records whether the independent value lies
inside the certified interval (tolerance 1e-9 for ARPACK/dense round-off)."""
import sys, json, glob, os, time
import numpy as np
from num_gap import gap as num_gap
from check_full import full_T

prefix, wid, nw = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
out = "%s_w%d.jsonl" % (prefix, wid)
pts = []
for fn in sys.argv[4:]:
    for l in open(fn):
        d = json.loads(l)
        pts.append((d["t"], d["sigma"], d["hbar"], d["gap_lower"], d["gap_upper"], d["n_eig_plus1"], d["n_eig_minus1"]))
pts.sort()
done = set()
for fn in glob.glob(prefix + "_w*.jsonl"):
    for l in open(fn):
        d = json.loads(l); done.add((d["t"], d["sigma"], d["hbar"]))
for i, (t, s, h, lo, hi, npl, nmi) in enumerate(pts):
    if i % nw != wid or (t, s, h) in done:
        continue
    t0 = time.time()
    g, where, nun = num_gap(t, float(s), float(h))
    rec = dict(t=t, sigma=s, hbar=h, cert_lower=lo, cert_upper=hi, num_gap=g, num_top_block=where,
               num_inside=bool(lo - 1e-9 <= g <= hi + 1e-9))
    if t <= 5:
        T = full_T(t, float(s), float(h))
        lam = np.linalg.eigvals(T)
        a = np.abs(lam)
        p1 = int(np.sum(np.abs(lam - 1) < 1e-7)); m1 = int(np.sum(np.abs(lam + 1) < 1e-7))
        rest = a[(np.abs(lam - 1) >= 1e-7) & (np.abs(lam + 1) >= 1e-7)]
        gf = float(1 - rest.max())
        rec.update(full_gap=gf, full_inside=bool(lo - 1e-9 <= gf <= hi + 1e-9), full_n_plus1=p1, full_n_minus1=m1,
                   full_counts_match=(p1 == npl and m1 == nmi))
    rec["sec"] = round(time.time() - t0, 1)
    with open(out, "a") as f:
        f.write(json.dumps(rec) + "\n")
    print(time.strftime("%H:%M:%S"), json.dumps(rec), flush=True)
