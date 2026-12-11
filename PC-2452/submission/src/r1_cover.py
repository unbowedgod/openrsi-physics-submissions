"""Cover n in [a, b] by subintervals, each certified by r1_lohner.run (adaptive bisection)."""
import sys, json, time
sys.path.insert(0, __file__.rsplit("\\", 1)[0].rsplit("/", 1)[0])
from r1_lohner import run

a, b, w0 = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
todo = []
x = a
while x < b:
    y = min(b, x + w0); todo.append((x, y)); x = y
done, t0 = 0, time.time()
while todo:
    x, y = todo.pop(0)
    try:
        o = run(x, y)
        print(json.dumps(dict(n=[x, y], xi1=[float(o["xi1"].lower()), float(o["xi1"].upper())],
                              m1=[float(o["m1"].lower()), float(o["m1"].upper())], steps=o["steps"])), flush=True)
        done += 1
    except Exception as e:
        m = 0.5 * (x + y)
        assert y - x > 1e-6, (x, y, e)
        todo[:0] = [(x, m), (m, y)]
print(json.dumps(dict(covered=[a, b], pieces=done, seconds=round(time.time() - t0, 1))), flush=True)
