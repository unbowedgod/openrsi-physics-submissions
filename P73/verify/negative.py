"""Negative controls: mutated copies of a pulse must NOT certify.
usage: python -I verify/negative.py submission/pulse.json"""
import sys, os, json, copy, tempfile, io, contextlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cert

d0 = json.load(open(sys.argv[1]))


def verdict(d):
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as f:
        json.dump(d, f)
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            r = cert.main(f.name)
    finally:
        os.unlink(f.name)
    return r["verdict"]


muts = {}
d = copy.deepcopy(d0); d["q"][len(d["q"]) // 2] = str(int(d["q"][len(d["q"]) // 2]) + 10 ** (d["D"] - 3))
muts["one phase +1e-3 rad"] = d
d = copy.deepcopy(d0); d["p0"][0] = format(float(d["p0"][0]) + 1e-6, ".17e")
muts["duration +1e-6"] = d
d = copy.deepcopy(d0); d["rho"] = "1e-17"
muts["box radius 1e-17 (below |QF(p0)|)"] = d
d = copy.deepcopy(d0); d["Q"] = [[format(-float(v), ".12e") for v in row] for row in d["Q"]]
muts["preconditioner sign flipped"] = d
ok = True
for name, dm in muts.items():
    v = verdict(dm)
    print(f"{name:40s} -> {v}")
    ok &= v == "NOT CERTIFIED"
print(json.dumps({"negative_controls_all_rejected": ok, "unmodified": verdict(d0)}))
