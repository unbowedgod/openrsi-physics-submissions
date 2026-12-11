"""R3: clean certified replay. Writes everything to stdout (redirect to check_output.txt).
Last line is a JSON summary."""
import sys, json, time, subprocess, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from flint import arb
import r1_lohner as R1
import r2_monotone as R2

t0 = time.time()
summary = {}

print("== R1 points (arb, Taylor-Lohner) ==")
r1 = {}
for k in [-0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.48, 3.49]:
    n = k + 1.5
    o = R1.run(n, n)
    fp = R1.fixed_point_data(k, o)
    r1[n] = o
    print(json.dumps(dict(k=k, n=n, xi1=o["xi1"].str(10, radius=True), m1=o["m1"].str(10, radius=True),
                          lam=fp["lam"].str(8, radius=True), rho_c=fp["rho_c"].str(8, radius=True),
                          f_amplitude=fp["amp"].str(8, radius=True))), flush=True)
assert r1[1.0]["xi1"].contains(arb.pi()) and r1[1.0]["m1"].contains(arb.pi()), "sanity n=1 failed"
print("sanity: n=1 enclosures contain pi (xi1 = pi, m1 = pi): OK")
summary["r1_points"] = len(r1)

print("== R1 range cover ==")
def cover(a, b, w):
    todo, pieces, x = [], [], a
    while x < b:
        y = min(b, x + w); todo.append((x, y)); x = y
    while todo:
        x, y = todo.pop(0)
        try:
            o = R1.run(x, y)
            pieces.append((x, y))
            print(json.dumps(dict(n=[x, y], xi1=o["xi1"].str(6, radius=True), m1=o["m1"].str(6, radius=True))), flush=True)
        except Exception:
            m = 0.5 * (x + y); todo[:0] = [(x, m), (m, y)]
    assert pieces[0][0] == a and pieces[-1][1] == b and all(pieces[i][1] == pieces[i + 1][0] for i in range(len(pieces) - 1))
    return len(pieces)
summary["r1_cover_pieces"] = cover(1.0, 4.9, 0.1) + cover(4.9, 4.97, 0.01)
summary["r1_cover_n"] = [1.0, 4.97]
print("covered n in [1, 4.97] contiguously: OK")

print("== R2 points (mpmath.iv, monotone operator) ==")
agree = 0
for n, X, N in [(1.0, 4, 400), (1.5, 4.5, 450), (2.0, 5, 500), (2.5, 6, 600), (3.0, 8, 800),
                (3.5, 11, 1100), (4.0, 16, 8000)]:
    o = R2.certify(n, X, N)
    print(json.dumps(o), flush=True)
    assert o["ok"]
    a = arb(o["xi1"][0]).union(arb(o["xi1"][1]))
    assert a.overlaps(r1[n]["xi1"]), "R1/R2 xi1 disagree at n=%g" % n
    agree += 1
summary["r2_points_agree"] = agree

print("== flat disk (mpmath 40 digits) ==")
out = subprocess.run([sys.executable, os.path.join(HERE, "r1_disk.py")], capture_output=True, text=True).stdout
print(out)
d = json.loads(out)
assert d["potential_max_abs_err"] < 1e-15 and d["max|T(S)-S|"] < 1e-15 and d["exterior_increasing_samples"]
summary["disk_fixed_point_residual"] = d["max|T(S)-S|"]
summary["seconds"] = round(time.time() - t0, 1)
summary["valid"] = True
print(json.dumps(summary))
