"""Branch and bound certification that Phi(x,y,sig) = F_{2sig}(z) - F_{2sig}(rho) > 0 on
{0 <= x <= 1/2, x^2+y^2 >= 1, y <= Y} minus the local box N(rho, r), for sig in [slo, shi].
Writes one JSON line per slab with counts and the minimum certified lower bound."""
import sys, json, time, math
import cert4, local

RX, RY = 0.5, math.sqrt(3) / 2
Y = 2.0
MINW = 2e-4

def slab(slo, shi, r=0.005, out=None, w=0.0625, y0=0.8125):
    t0 = time.time()
    lok = local.check(r, slo, shi)
    if not lok[0]:
        r = r / 2
        lok = local.check(r, slo, shi)
    if not lok[0]:
        return dict(slab=[slo, shi], ok=False, reason='local', local=lok[:4])
    stack = []
    nx = int(round(0.5 / w))
    ny = int(math.ceil((Y - y0) / w))
    for i in range(nx):
        for j in range(ny):
            stack.append((i * w, (i + 1) * w, y0 + j * w, min(y0 + (j + 1) * w, Y), slo, shi))
    nbox = 0; nskip = 0; nloc = 0; minlb = None; fails = []
    while stack:
        b = stack.pop()
        xlo, xhi, ylo, yhi, s0, s1 = b
        if xhi * xhi + yhi * yhi < 1:
            nskip += 1; continue
        if xlo >= RX - r and xhi <= RX + r and ylo >= RY - r and yhi <= RY + r:
            nloc += 1; continue
        lb = cert4.phi_box(*b).lower()
        nbox += 1
        if lb > 0:
            minlb = float(lb) if minlb is None else min(minlb, float(lb))
            continue
        wx, wy, ws = xhi - xlo, yhi - ylo, s1 - s0
        if max(wx, wy) < MINW:
            fails.append(b); continue
        # split: sigma if its relative contribution dominates, else the larger of x,y
        if ws > 2 * max(wx, wy):
            sm = (s0 + s1) / 2
            stack += [(xlo, xhi, ylo, yhi, s0, sm), (xlo, xhi, ylo, yhi, sm, s1)]
        else:
            xm, ym = (xlo + xhi) / 2, (ylo + yhi) / 2
            stack += [(xlo, xm, ylo, ym, s0, s1), (xm, xhi, ylo, ym, s0, s1), (xlo, xm, ym, yhi, s0, s1), (xm, xhi, ym, yhi, s0, s1)]
    res = dict(slab=[slo, shi], ok=not fails, boxes=nbox, skipped=nskip, local_boxes=nloc, r=r,
               local_mu=lok[1], local_M=lok[2], min_lb=minlb, fails=fails[:20], nfails=len(fails),
               secs=round(time.time() - t0, 1))
    return res

if __name__ == '__main__':
    a, b, step = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
    outp = sys.argv[4]
    k = 0
    s = a
    while s < b - 1e-12:
        e = round(min(s + step, b), 10)
        res = slab(s, e)
        with open(outp, 'a') as f:
            f.write(json.dumps(res) + '\n')
        print(json.dumps(res)[:300], flush=True)
        s = e
