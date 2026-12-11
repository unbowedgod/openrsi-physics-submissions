"""R1 edge checks and an optional state-mesh cover joining the inner and outer proofs."""

import argparse
from fractions import Fraction as F
import hashlib
import time
from r2_replay import one_cpu, peak_bytes


def check(condition, description):
    if not condition:
        raise ArithmeticError(description)


def rational_chart(fast, a, cap, curvature, count, velocity):
    side = fast.Side(a, cap, curvature, count)
    indices = range(count)
    point = [cap*index/count for index in range(count+1)]
    def feedback(x):
        return a*x/(1+curvature*x)
    levels = [feedback(x) for x in point]
    rate = [F(v,fast.S) for v in velocity]
    drive = fast.np.array(velocity,dtype=fast.np.int64)
    costs = side.excursions(drive)
    # Use exact endpoint levels and unrounded reciprocals of the actual step speeds.
    minimum = [min((1+curvature*x)**2 for x in point[k:k+2])/(a*rate[k]) for k in indices]
    total = F(0)
    prefix = []
    for k in indices:
        total += min(minimum[k:])*(levels[k+1]**2-levels[k]**2)/2
        check(F(int(costs[k]),fast.W)<=total,"lower cost")
        prefix.append(total)
    upper = fast.np.full(count,side.ceiling,dtype=fast.np.int64)
    updates = side.updated(costs,side.dist,upper)
    for k in indices:
        j = next((i+1 for i in indices if prefix[i]>cap-point[k]),count)
        check(F(int(updates[k]),fast.S)>=levels[j],"upper speed")

    # Independent gain with exact times and the actual last partial prefix.
    remaining, gain = F(1), F(0)
    terminal = "cell contact"
    for k in indices:
        start,end = point[k:k+2]
        time = (end-start)/rate[k]
        used = min(remaining,time)
        reached = start+used*rate[k]
        mean = ((feedback(start)+feedback(reached))/2 if curvature<0
                else feedback((start+reached)/2))
        gain += used*mean
        remaining -= used
        if remaining==0:
            if used<time:
                terminal = "partial cell"
            break
    if remaining:
        terminal = "plateau"
        gain += remaining*levels[-1]
    check(side.gain(drive)>=gain,"upper ramp gain at "+terminal)
    return terminal


def diagnostics(fast, cpu):
    a = F(15707,10000)
    kinds = []
    for curvature, count, speeds in [
        (F(0), 32, [fast.S//2]*32),
        (F(2,17), 61, [fast.S*(3+((7*i)%8))//16 for i in range(61)]),
        (F(-1,3), 43, [fast.S*(5+((11*i)%8))//2 for i in range(43)]),
    ]:
        kinds.append(rational_chart(fast,a,F(1),curvature,count,speeds))
    check(kinds==["cell contact","partial cell","plateau"],"test coverage")
    side = fast.Side(F(3,2),F(1),F(0),8)
    costs = fast.np.array([3,3,5,7,7,7,11,13],dtype=fast.np.int64)
    distances = fast.np.array([2,3,4,6,7,8,11,13],dtype=fast.np.int64)
    ceiling = fast.np.full(8,side.ceiling,dtype=fast.np.int64)
    check(fast.np.array_equal(side.updated(costs,distances,ceiling),
                              side.speeds[[1,3,3,4,7,7,8,8]]),"strict cost-grid contact")
    try:
        fast.Side(a,F(1),F(-7,10),47)
    except OverflowError:
        guard = True
    else:
        guard = False
    check(guard,"R1 overflow diagnostic")
    print(f"PASS CPU={cpu} exact_chart_cells=136 gain_endings={kinds} "
          "strict_cost_probes=8 overflow_rejected=True")
    for n in (4096,16384):
        for y in (F(0),F(1,200),F(3,200)):
            result = fast.exclude(a,y,y,n,20)
            check(bool(result)==(n==16384),"point diagnostic")
            print(f"y={y} n={n} result={result}")
    for upper in (F(1,8192),F(1,16384)):
        result = fast.exclude(a,F(0),upper,24576,20)
        check(bool(result)==(upper==F(1,16384)),"box diagnostic")
        print(f"y=[0,{upper}] n=24576 result={result}")


def trial_gaps(fast, a, lo, hi, n):
    midpoint = (lo+hi)/2
    cap = 1/(1-F(6,5)*midpoint)
    ceiling = a/(1-hi)
    check(lo*ceiling < F(1,3) and ceiling < 3*cap,"trial-ratio domain")
    p = fast.Side(a,cap,lo,n)
    m = fast.Side(a,F(1),-hi,n)
    for chart in (p,m):
        check((chart.speeds[1:]>=chart.speeds[:-1]).all(),"level order")
        check((chart.dist[1:]<=chart.dist[:-1]).all(),"distance order")
    # Nonincreasing speed profiles follow from the two checked orders,
    # searchsorted against a nondecreasing cost, and the previous-profile minimum.
    po = fast.np.full(n,m.ceiling,dtype=fast.np.int64)
    pi = fast.np.full(n,p.ceiling,dtype=fast.np.int64)
    mo,mi = pi.copy(),po.copy()
    for _ in range(28):
        po,pi,mo,mi = (m.updated(m.excursions(mi),p.dist,po),
                       p.updated(p.excursions(po),p.dist,pi),
                       p.updated(p.excursions(pi),m.dist,mo),
                       m.updated(m.excursions(mo),m.dist,mi))
    return 1-p.gain(pi), cap-m.gain(mi)


def bridge(fast, cpu):
    started, clock = time.perf_counter(), time.process_time()
    a = F(157079633,100000000)
    # 200 closed initial boxes with exact spacing in reciprocal depth.
    pending = [(F(4,k),F(4,k-1),0) for k in range(201,401)]
    leaves = []
    tested = 0
    while pending:
        lo,hi,depth = pending.pop()
        n = 65536 if lo<F(7,500) else 32768
        gp,gm = trial_gaps(fast,a,lo,hi,n)
        tested += 1
        if min(gp,gm)>0:
            leaves.append((lo,hi,n,depth,gp,gm))
        elif depth < 6:
            middle = (lo+hi)/2
            pending.extend(((middle,hi,depth+1),(lo,middle,depth+1)))
        else:
            raise ArithmeticError(f"uncovered bridge [{lo},{hi}] with gaps {gp}, {gm}")
    leaves.sort()
    check(leaves[0][0]==F(1,100) and leaves[-1][1]==F(1,50),"bridge endpoints")
    check(all(a[1]==b[0] for a,b in zip(leaves,leaves[1:])),"leaf adjacency")
    check(sum((h-l for l,h,*_ in leaves),F(0))==F(1,100),"bridge length")
    stream = "".join(",".join(map(str,row))+"\n" for row in leaves).encode("ascii")
    print(f"PASS bridge a={a} y=[1/100,1/50] base_boxes=200 tested={tested} "
          f"leaves={len(leaves)} max_bisections={max(row[3] for row in leaves)}")
    for name,index in (("positive",4),("negative",5)):
        row = min(leaves,key=lambda entry:entry[index])
        print(f"minimum_{name}_gap={row[index]} box=[{row[0]},{row[1]}] n={row[2]}")
    print(f"ordered_leaf_sha256={hashlib.sha256(stream).hexdigest()}")
    print(f"logical_cpu={cpu} wall_s={time.perf_counter()-started:.3f} "
          f"cpu_s={time.process_time()-clock:.3f} peak_working_set_bytes={peak_bytes()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridge",action="store_true")
    args = parser.parse_args()
    cpu = one_cpu()
    import check_r1 as fast
    if args.bridge:
        bridge(fast,cpu)
    else:
        diagnostics(fast,cpu)
