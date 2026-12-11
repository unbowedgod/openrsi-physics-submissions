"""Run a list of certification tasks with checkpointing.
usage: python run_grid.py tasks.txt out_prefix worker_id n_workers
tasks.txt: lines "t sigma hbar" (decimal strings). Worker w writes <out_prefix>_w<w>.jsonl; a task is skipped
if (t,sigma,hbar) already appears in any <out_prefix>_w*.jsonl. One JSON line per finished point."""
import sys, json, os, time, glob
from run_point import certify_point

tasks_file, prefix, wid, nw = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
out = "%s_w%d.jsonl" % (prefix, wid)
tasks = [l.split() for l in open(tasks_file) if l.strip() and not l.startswith("#")]
done = set()
for fn in glob.glob(prefix + "_w*.jsonl"):
    for l in open(fn):
        try:
            d = json.loads(l); done.add((d["t"], d["sigma"], d["hbar"]))
        except Exception:
            pass
for i, (t, s, h) in enumerate(tasks):
    if i % nw != wid or (int(t), s, h) in done:
        continue
    t0 = time.time()
    r = certify_point(int(t), s, h)
    with open(out, "a") as f:
        f.write(json.dumps(r) + "\n")
    print(time.strftime("%H:%M:%S"), t, s, h, "cert=%s gap in [%.9f, %.9f] %.0fs" % (
        r["certified"], r["gap_lower"], r["gap_upper"], time.time() - t0), flush=True)
