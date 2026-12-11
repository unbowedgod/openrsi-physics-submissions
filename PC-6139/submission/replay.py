"""R3 replay with independent discretisation parameters:
Ewald lattice cutoff LAM0=44 (main 38), direct-sum cutoff Q0=90 (main 60), initial grid 0.05 (main 0.0625),
grid start y0=0.80, sigma slabs 0.125 (main 0.1), local radius r=0.004 (main 0.005)."""
import sys, json
import lat, cert4, bnb
lat.LAM0 = 44.0
cert4.Q0 = 90.0
a, b, step, outp = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
s = a
while s < b - 1e-12:
    e = round(min(s + step, b), 10)
    res = bnb.slab(s, e, r=0.004, w=0.05, y0=0.80)
    with open(outp, 'a') as f:
        f.write(json.dumps(res) + '\n')
    print(json.dumps(res)[:200], flush=True)
    s = e
