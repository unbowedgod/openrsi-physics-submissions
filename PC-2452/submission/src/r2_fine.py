import sys, json
sys.path.insert(0, __file__.replace("\\", "/").rsplit("/", 1)[0])
from r2_monotone import certify
n, X, N = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
print(json.dumps(certify(n, X, N)), flush=True)
