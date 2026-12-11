"""Float red-team check of an xi-split certificate against the PHYSICAL model, written independently:
i d/dt (g_k, r_k) = (sqrt(k)/2) [[0, u],[conj u, 0]] (g_k, r_k)  (Zhao et al. Eq. (4) convention with v -> u),
X_k := i r_k.  Exposure rate c = (3|r1|^2 + 3|r2|^2 + |r3|^2)/8.
For random controls |u| <= 1 we integrate and check that Phi(t) = V(h(t), x(t)) - h(t) is non-increasing
(V piecewise in cumulative exposure h, cells from the certificate) and that Phi(0) = V_1(0,x0)."""
import sys, json, math, random
import numpy as np
cert = json.load(open(sys.argv[1]))
R = [1, math.sqrt(2), math.sqrt(3), math.sqrt(6)]
def fval(a, den):
    if isinstance(a, int): return a / den
    return sum(a[2 * q] * R[q] for q in range(4)) / den
knots = [p / q for p, q in cert["knots"]]
cells = []
for cell in cert["cells"]:
    den = cell["V"]["den"]
    cells.append([(tuple(m), fval(a, den)) for m, a in cell["V"]["terms"]])
def V(j, xi, g, X):
    vals = {}
    for s in range(3):
        vals[4 * s] = g[s]; vals[4 * s + 1] = np.conj(g[s]); vals[4 * s + 2] = X[s]; vals[4 * s + 3] = np.conj(X[s])
    vals[16] = xi
    tot = 0j
    for m, a in cells[j]:
        p = a
        for i in m: p = p * vals[i]
        tot += p
    return tot
def Vh(h, g, X):
    for j in range(len(knots) - 1):
        if h <= knots[j + 1] or j == len(knots) - 2:
            xi = (h - knots[j]) / (knots[j + 1] - knots[j])
            return V(j, xi, g, X)
def rhs(state, u):
    g = state[:3]; r = state[3:6]
    out = np.zeros(7, complex)
    for k in range(3):
        sk = math.sqrt(k + 1)
        out[k] = -1j * sk / 2 * u * r[k]
        out[3 + k] = -1j * sk / 2 * np.conj(u) * g[k]
    out[6] = (3 * abs(r[0]) ** 2 + 3 * abs(r[1]) ** 2 + abs(r[2]) ** 2) / 8
    return out
random.seed(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
worst = -1e9; imagmax = 0
U = knots[-1]
for trial in range(int(sys.argv[3]) if len(sys.argv) > 3 else 20):
    st = np.array([1, 1, 1, 0, 0, 0, 0], complex)
    dt = 0.01
    def phi(st):
        g = st[:3]; X = 1j * st[3:6]; h = st[6].real
        v = Vh(h, g, X)
        return v.real - h, abs(v.imag)
    p0, im = phi(st); imagmax = max(imagmax, im)
    phase = random.uniform(0, 2 * math.pi); amp = 1.0
    t = 0
    while st[6].real < U * 0.999 and t < 40:
        if random.random() < 0.1:
            phase = random.uniform(0, 2 * math.pi); amp = random.choice([1.0, 1.0, random.random()])
        u = amp * np.exp(1j * phase)
        k1 = rhs(st, u); k2 = rhs(st + dt / 2 * k1, u); k3 = rhs(st + dt / 2 * k2, u); k4 = rhs(st + dt * k3, u)
        st = st + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4); t += dt
        p1, im = phi(st); imagmax = max(imagmax, im)
        worst = max(worst, p1 - p0); p0 = p1
print("max increase of V(h,x)-h over one step:", worst, " (must be <= ~1e-9)   max |Im V|:", imagmax)
g0 = np.array([1, 1, 1], complex); print("V_1(0,x0) =", V(0, 0, g0, np.zeros(3)).real, " -n =", -cert["n"][0] / cert["n"][1])
