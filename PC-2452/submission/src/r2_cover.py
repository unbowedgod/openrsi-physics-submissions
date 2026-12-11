"""R2 range cover with the monotone-operator method (n intervals)."""
import sys, json
sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
from r2_monotone import certify
a, b, w, X, N = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
x = a
while x < b:
    y = min(b, x + w)
    o = certify((x, y), X, N)
    print(json.dumps(o), flush=True)
    if not o["ok"]:
        break
    x = y
