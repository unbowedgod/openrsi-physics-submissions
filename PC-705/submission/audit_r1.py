"""Compare the proof kernel with direct Fraction formulas on four test charts."""

from fractions import Fraction as F
import check_r1 as fast


def audit_side(a, cap, c, n):
    side = fast.Side(a, cap, c, n)
    mesh = [cap*i/n for i in range(n+1)]
    level = lambda x: a*x/(1+c*x)
    heights = list(map(level, mesh))
    # Deliberately use a nonmonotone positive trial speed, so suffix minima
    # need not occur at the local cell. It need not represent an actual orbit.
    velocity = fast.np.array([fast.S*(3+(13*i) % 23)//16 for i in range(n)],
                             dtype=fast.np.int64)
    speeds = [F(int(k), fast.S) for k in velocity]
    weights = [min((1+c*x)**2, (1+c*y)**2)/(a*v)
               for x, y, v in zip(mesh, mesh[1:], speeds)]
    exact_cost = F(0)
    prefix = []
    for i in range(n):
        exact_cost += min(weights[i:])*(heights[i+1]**2-heights[i]**2)/2
        prefix.append(exact_cost)
    fast_cost = side.excursions(velocity)
    previous = fast.np.full(n, side.ceiling, dtype=fast.np.int64)
    updates = side.updated(fast_cost, side.dist, previous)
    gain = F(0)
    time_left = F(1)
    for i in range(n):
        x, y = mesh[i:i+2]
        assert F(int(fast_cost[i]), fast.W) <= prefix[i]
        assert F(int(side.dist[i]), fast.W) >= cap-x
        assert F(int(side.speeds[i+1]), fast.S) >= heights[i+1]
        cap_index = next((j+1 for j, cost in enumerate(prefix) if cost > cap-x), n)
        assert F(int(updates[i]), fast.S) >= heights[cap_index]
        # Use the unshortened exact traversal time and the exact full-cell
        # bound. These bounds increase with the cell index on each side.
        cell_time = (y-x)/speeds[i]
        mean = (heights[i]+heights[i+1])/2 if c < 0 else level((x+y)/2)
        assert F(int(side.height[i]), fast.S) >= mean
        used = min(cell_time, time_left)
        gain += used*mean
        time_left -= used
    gain += time_left*heights[-1]
    assert side.gain(velocity) >= gain


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run without -O")
    a = F(15707,10000)
    charts = [(F(1), F(0), 31), (F(1829,1024), F(3,91), 59),
              (F(1), F(-7,10), 257), (F(103031,100000), F(-1,701), 53)]
    for cap, curvature, count in charts:
        audit_side(a, cap, curvature, count)
    print(f"PASS direct Fraction audit: {len(charts)} charts, {sum(n for _, _, n in charts)} radial cells")
