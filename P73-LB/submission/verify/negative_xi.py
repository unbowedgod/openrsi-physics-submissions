"""Negative controls: each mutated copy of a valid certificate must be REJECTED by verify_xi.py."""
import sys, json, copy, subprocess, os, tempfile
src = json.load(open(sys.argv[1]))
def run(c, label):
    fd, p = tempfile.mkstemp(suffix=".json", dir=os.environ.get("TMPDIR")); os.close(fd)
    json.dump(c, open(p, "w"))
    r = subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_xi.py"), p], capture_output=True, text=True)
    os.remove(p)
    ok = "VERDICT" in r.stdout
    print(f"{label:60s} -> {'ACCEPTED (BAD)' if ok else 'rejected (good)'}: {(r.stderr.strip().splitlines() or [''])[-1][:90]}")
c = copy.deepcopy(src); c["bound"] = [c["bound"][0] + 1, c["bound"][1]]; run(c, "bound numerator +1")
c = copy.deepcopy(src); c["n"] = [c["n"][0] - 1, c["n"][1]]; run(c, "n numerator -1 (raises -n - V(x0))")
c = copy.deepcopy(src); g = c["cells"][3]["drift0"][5]; x = g["lower"][0][0]
g["lower"][0][0] = (x + 1) if isinstance(x, int) else [x[0] + 1] + x[1:]; run(c, "Gram entry (cell 4, block 6, [0,0]) +1/den")
c = copy.deepcopy(src); del c["cells"][2]["drift1"][0]; run(c, "delete one localized Gram block (cell 3)")
c = copy.deepcopy(src); t = c["cells"][0]["V"]["terms"]; m, a = t[0]; t[0] = [m, (a + 1) if isinstance(a, int) else [a[0] + 1] + a[1:]]; run(c, "V_1 first coefficient +1/den (breaks reality)")
c = copy.deepcopy(src); c["knots"][4] = [c["knots"][4][0] * 1001, c["knots"][4][1] * 1000]; run(c, "move one knot by 0.1%")
