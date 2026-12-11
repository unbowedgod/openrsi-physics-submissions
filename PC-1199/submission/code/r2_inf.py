"""R2 for the strong-disorder results: the certified bounds hold for EVERY sigma >= sigma0 and EVERY hbar,
so the independent numerical gap (num_gap.py: translation-only blocks, bit-1=up, W = F U K) at several
(sigma, hbar) with sigma >= sigma0 must lie inside [gap_lower, gap_upper].
usage: python r2_inf.py out.jsonl cert_inf1.jsonl [cert_inf2.jsonl ...]   (env R2_TMIN, R2_TMAX limit t)"""
import sys, json, os, time
from num_gap import gap as num_gap

out = sys.argv[1]
tmax = int(os.environ.get("R2_TMAX", "99"))
tmin = int(os.environ.get("R2_TMIN", "0"))
done = set()
if os.path.exists(out):
    for l in open(out):
        d = json.loads(l); done.add((d["t"], d["sigma0"], d["sigma"], d["hbar"]))
for fn in sys.argv[2:]:
    for l in open(fn):
        d = json.loads(l)
        t, s0 = d["t"], d["sigma0"]
        if t > tmax or t < tmin or not d["certified"]:
            continue
        for fac, h in ((1.0, 0.0), (1.0, 0.7), (1.5, 1.1), (3.0, 0.3)):
            s = float(s0) * fac
            key = (t, s0, "%g" % s, "%g" % h)
            if key in done:
                continue
            t0 = time.time()
            g, where, nun = num_gap(t, s, h)
            rec = dict(t=t, sigma0=s0, sigma="%g" % s, hbar="%g" % h, cert_lower=d["gap_lower"],
                       cert_upper=d["gap_upper"], num_gap=g, num_top_block=where,
                       num_inside=bool(d["gap_lower"] - 1e-9 <= g <= d["gap_upper"] + 1e-9),
                       sec=round(time.time() - t0, 1))
            with open(out, "a") as f:
                f.write(json.dumps(rec) + "\n")
            done.add(key)
            print(json.dumps(rec), flush=True)
