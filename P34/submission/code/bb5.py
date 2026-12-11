"""Rigorous branch-and-bound exclusion for planar central configurations of 8 equal masses
with EXACTLY five bodies on one line (the x-axis) and three bodies off it.

Normalisation: m_i = 1, lambda = 1, i.e.
    F_i(q) = sum_{j != i} (q_j - q_i)/|q_j - q_i|^3 + (q_i - c) = 0,   c = centre of mass.
Variables z (11):  x1..x5 (line bodies, (x_k, 0)),  u1..u3, v1..v3 (off bodies (u_a, v_a)).
Gauge / symmetry (WLOG, see README):
    c_x = 0  (translation)          i.e. sum x + sum u = 0
    x1 <= x2 <= ... <= x5           (relabel line bodies)
    u1 <= u2 <= u3                  (relabel off bodies)
    c_y = (v1+v2+v3)/8 >= 0         (reflection y -> -y)
    x1 + x5 >= 0                    (reflection x -> -x)
    |q_i - c| <= RMAX               (radius bound, Physics Commons #79: R* = 2.4758202767526..)
Interval arithmetic: IEEE double, every elementary operation rounded to nearest then pushed outward by
|x|*2^-51 + 1e-300 (dn/up below; at least 2 ulp for normal results and more than the absolute error of a
subnormal one, so a valid directed bound for +,-,*,/,sqrt, which are correctly rounded).
Underflow guard: a pair-term upper bound whose denominator underflows (|b| below about 1e-150) is +inf, and
frange asserts lo <= hi for every pair-term interval it returns.
"""
import numpy as np, numba as nb, math

INF = np.inf
RMAX = 2.4758202767527   # > collinear outer coordinate 2.47582027675264 (#79 upper end)
NV = 11

# Outward nudge by >= 2 ulp (|x|*2^-51 + 1e-300; a normal number, to avoid subnormal-operand slow paths); after a round-to-nearest operation this is a
# valid directed bound (error of the operation <= 0.5 ulp). NaN can only arise from inf-inf and then every
# comparison in the exclusion tests is False, i.e. a NaN never excludes a box.
@nb.njit(inline='always', cache=True)
def dn(x):
    return x - (abs(x) * 4.440892098500626e-16 + 1e-300)

@nb.njit(inline='always', cache=True)
def up(x):
    return x + (abs(x) * 4.440892098500626e-16 + 1e-300)

@nb.njit(inline='always', cache=True)
def iadd(al, ah, bl, bh):
    return dn(al + bl), up(ah + bh)

@nb.njit(inline='always', cache=True)
def isub(al, ah, bl, bh):
    return dn(al - bh), up(ah - bl)

@nb.njit(inline='always', cache=True)
def imul(al, ah, bl, bh):
    p1 = al * bl; p2 = al * bh; p3 = ah * bl; p4 = ah * bh
    return dn(min(min(p1, p2), min(p3, p4))), up(max(max(p1, p2), max(p3, p4)))

@nb.njit(inline='always', cache=True)
def isqr(al, ah):
    if al >= 0.0:
        return dn(al * al), up(ah * ah)
    if ah <= 0.0:
        return dn(ah * ah), up(al * al)
    m = max(-al, ah)
    return 0.0, up(m * m)

@nb.njit(inline='always', cache=True)
def hpt_hi(a, B):
    """upper bound of a/(a^2+B^2)^{3/2} at the point (a,B), (a,B) != (0,0)"""
    s_lo = dn(dn(a * a) + dn(B * B)); s_hi = up(up(a * a) + up(B * B))
    if a >= 0.0:
        if a == 0.0:
            return 0.0
        if s_lo <= 0.0:           # underflow guard: a^2 + B^2 below about 1e-300
            return INF
        den = dn(s_lo * dn(math.sqrt(s_lo)))
        if den <= 0.0:            # underflow guard: (a^2 + B^2)^{3/2} below about 1e-300
            return INF
        r = up(a / den)
        return r if r < INF else INF   # also maps NaN to +inf
    else:
        den = up(s_hi * up(math.sqrt(s_hi)))
        return up(a / den)

C233 = 2.0 / (3.0 * math.sqrt(3.0))   # max_a a/(a^2+1)^{3/2}
C233_UP = np.nextafter(np.nextafter(C233, INF), INF)

@nb.njit(inline='always', cache=True)
def fmax(a1, a2, b1, b2):
    """upper bound of f(a,b) = a/(a^2+b^2)^{3/2} over [a1,a2]x[b1,b2] (origin not in box)"""
    if b1 <= 0.0 <= b2:
        B0 = 0.0
    else:
        B0 = min(abs(b1), abs(b2))
    B1 = max(abs(b1), abs(b2))
    if a2 > 0.0:
        al = max(a1, 0.0)
        if B0 == 0.0:
            if al <= 0.0:
                return INF
            return hpt_hi(al, 0.0)
        ast = B0 * 0.7071067811865476
        tol = 1e-9 * (1.0 + ast)
        if al - tol <= ast <= a2 + tol:
            d = dn(B0 * B0)
            if d <= 0.0:          # underflow guard: B0 below about 1e-150
                return INF
            return up(C233_UP / d)
        if ast < al:
            return hpt_hi(al, B0)
        return hpt_hi(a2, B0)
    else:
        return max(hpt_hi(a1, B1), hpt_hi(a2, B1))

@nb.njit(inline='always', cache=True)
def frange(a1, a2, b1, b2):
    hi = fmax(a1, a2, b1, b2)
    lo = -fmax(-a2, -a1, b1, b2)
    assert lo <= hi, 'frange: inverted or NaN pair-term interval'
    return lo, hi

@nb.njit(cache=True)
def contract(lo, hi):
    """apply gauge/symmetry/radius constraints in place (all sums outward rounded); False if empty"""
    R2 = up(up(RMAX * RMAX))
    for it in range(3):
        # ordering
        for k in range(4):
            if hi[k] > hi[k + 1]: hi[k] = hi[k + 1]
            if lo[k + 1] < lo[k]: lo[k + 1] = lo[k]
        for a in range(2):
            if hi[5 + a] > hi[6 + a]: hi[5 + a] = hi[6 + a]
            if lo[6 + a] < lo[5 + a]: lo[6 + a] = lo[5 + a]
        # x1 + x5 >= 0
        if lo[0] < -hi[4]: lo[0] = -hi[4]
        if lo[4] < -hi[0]: lo[4] = -hi[0]
        # translation: sum x + sum u = 0  ->  z_k in -(sum of the others)
        for k in range(8):
            ol = 0.0; oh = 0.0
            for j in range(8):
                if j != k:
                    ol, oh = iadd(ol, oh, lo[j], hi[j])
            if lo[k] < -oh: lo[k] = -oh
            if hi[k] > -ol: hi[k] = -ol
        # c_y >= 0: v_a >= -(sum others)
        for a in range(3):
            ol = 0.0; oh = 0.0
            for b in range(3):
                if b != a:
                    ol, oh = iadd(ol, oh, lo[8 + b], hi[8 + b])
            if lo[8 + a] < -oh: lo[8 + a] = -oh
        for k in range(NV):
            if lo[k] > hi[k]: return False
        # radius: line bodies x_k^2 + c_y^2 <= R^2 ; off bodies u^2 + (v - c_y)^2 <= R^2
        sl, sh = iadd(lo[8], hi[8], lo[9], hi[9]); sl, sh = iadd(sl, sh, lo[10], hi[10])
        cyl = dn(sl * 0.125); cyh = up(sh * 0.125)     # exact scaling by 1/8, nudged anyway
        cyl = max(cyl, 0.0)
        if cyl > cyh: return False
        m = up(R2 - dn(cyl * cyl))
        if m < 0: return False
        xr = up(math.sqrt(m))
        for k in range(5):
            if lo[k] < -xr: lo[k] = -xr
            if hi[k] > xr: hi[k] = xr
        for a in range(3):
            # w = v_a - c_y = (7/8) v_a - (1/8) sum_{b != a} v_b
            wl = dn(0.875 * lo[8 + a]); wh = up(0.875 * hi[8 + a])
            for b in range(3):
                if b != a:
                    wl, wh = isub(wl, wh, dn(0.125 * lo[8 + b]), up(0.125 * hi[8 + b]))
            w2l, w2h = isqr(wl, wh)
            u2l, u2h = isqr(lo[5 + a], hi[5 + a])
            if dn(w2l + u2l) > R2: return False
            mu = up(R2 - w2l)
            ur = up(math.sqrt(max(mu, 0.0)))
            if lo[5 + a] < -ur: lo[5 + a] = -ur
            if hi[5 + a] > ur: hi[5 + a] = ur
        for k in range(NV):
            if lo[k] > hi[k]: return False
    return True

@nb.njit(cache=True)
def exclude(lo, hi, S):
    """return code: 0 = cannot exclude, >0 = excluded by a test. S: scratch (10,8,8)"""
    bxl = S[0, 0]; bxh = S[0, 1]; byl = S[0, 2]; byh = S[0, 3]
    for k in range(8):
        byl[k] = 0.0; byh[k] = 0.0
    for k in range(5):
        bxl[k] = lo[k]; bxh[k] = hi[k]
    for a in range(3):
        bxl[5 + a] = lo[5 + a]; bxh[5 + a] = hi[5 + a]
        byl[5 + a] = lo[8 + a]; byh[5 + a] = hi[8 + a]
    # pair terms f(q_j - q_i) for i<j ; store x and y components (term for i; term for j is negated)
    pxl = S[1]; pxh = S[2]; pyl = S[3]; pyh = S[4]; coll = S[5]
    for i in range(8):
        for j in range(8):
            coll[i, j] = 0.0
    for i in range(8):
        for j in range(i + 1, 8):
            dxl, dxh = isub(bxl[j], bxh[j], bxl[i], bxh[i])
            dyl, dyh = isub(byl[j], byh[j], byl[i], byh[i])
            if dxl <= 0.0 <= dxh and dyl <= 0.0 <= dyh:
                coll[i, j] = 1.0; coll[j, i] = 1.0
                continue
            a, b = frange(dxl, dxh, dyl, dyh)       # x-comp of (q_j-q_i)/r^3
            c, d = frange(dyl, dyh, dxl, dxh)       # y-comp
            pxl[i, j] = a; pxh[i, j] = b; pyl[i, j] = c; pyh[i, j] = d
            pxl[j, i] = -b; pxh[j, i] = -a; pyl[j, i] = -d; pyh[j, i] = -c
    # (q_i - c): x part = x_i (c_x = 0); y part = (7/8) y_i - (1/8) sum_{j != i} y_j
    # cluster labelling
    lab = np.arange(8)
    for it in range(8):
        for i in range(8):
            for j in range(8):
                if coll[i, j] > 0.0 and lab[j] < lab[i]:
                    lab[i] = lab[j]
    for root in range(8):
        fxl = 0.0; fxh = 0.0; fyl = 0.0; fyh = 0.0
        cnt = 0
        for i in range(8):
            if lab[i] != root: continue
            cnt += 1
            for j in range(8):
                if j == i or lab[j] == root: continue
                fxl, fxh = iadd(fxl, fxh, pxl[i, j], pxh[i, j])
                fyl, fyh = iadd(fyl, fyh, pyl[i, j], pyh[i, j])
            fxl, fxh = iadd(fxl, fxh, bxl[i], bxh[i])
            # y_i - c_y = (7/8) y_i - (1/8) sum_{j != i} y_j
            yl = dn(0.875 * byl[i]); yh = up(0.875 * byh[i])
            for j in range(8):
                if j != i:
                    yl, yh = isub(yl, yh, dn(0.125 * byl[j]), up(0.125 * byh[j]))
            fyl, fyh = iadd(fyl, fyh, yl, yh)
        if cnt == 0: continue
        if fxl > 0.0 or fxh < 0.0: return 1 + (cnt > 1)
        if fyl > 0.0 or fyh < 0.0: return 3 + (cnt > 1)
        if cnt > 1:
            # I_C (sup) versus U_C + F_C (inf)
            Il = 0.0; Ih = 0.0; Ul = 0.0; Fl = 0.0; Fh = 0.0
            for i in range(8):
                if lab[i] != root: continue
                wxl = bxl[i]; wxh = bxh[i]
                wyl = dn(0.875 * byl[i]); wyh = up(0.875 * byh[i])
                for j in range(8):
                    if j != i:
                        wyl, wyh = isub(wyl, wyh, dn(0.125 * byl[j]), up(0.125 * byh[j]))
                a1, a2 = isqr(wxl, wxh); b1, b2 = isqr(wyl, wyh)
                Il, Ih = iadd(Il, Ih, a1, a2); Il, Ih = iadd(Il, Ih, b1, b2)
                for j in range(8):
                    if j == i: continue
                    if lab[j] == root:
                        if j > i:
                            dxl, dxh = isub(bxl[j], bxh[j], bxl[i], bxh[i])
                            dyl, dyh = isub(byl[j], byh[j], byl[i], byh[i])
                            m2l, m2h = isqr(dxl, dxh); n2l, n2h = isqr(dyl, dyh)
                            rh = up(math.sqrt(up(m2h + n2h)))
                            if rh > 0.0:
                                Ul = dn(Ul + dn(1.0 / rh))
                    else:
                        # (q_i - q_j).(q_i - c)/r^3 = -(px_ij * wx + py_ij * wy), px_ij = x-comp of (q_j-q_i)/r^3
                        t1l, t1h = imul(pxl[i, j], pxh[i, j], wxl, wxh)
                        t2l, t2h = imul(pyl[i, j], pyh[i, j], wyl, wyh)
                        Fl, Fh = isub(Fl, Fh, t1l, t1h); Fl, Fh = isub(Fl, Fh, t2l, t2h)
            # I = U + F must hold; Ih computed as upper bound (first iadd lines give [Il, Ih])
            if dn(Ul + Fl) > Ih: return 6
    return 0

@nb.njit(cache=True)
def inside(lo, hi, K):
    for m in range(K.shape[0]):
        ok = True
        for k in range(NV):
            if lo[k] < K[m, k, 0] or hi[k] > K[m, k, 1]:
                ok = False; break
        if ok: return m + 1
    return 0

@nb.njit(cache=True)
def run(lo0, hi0, K, minw, maxboxes, unres_cap):
    stack_lo = np.empty((4000, NV)); stack_hi = np.empty((4000, NV))
    sp = 0
    stack_lo[0] = lo0; stack_hi[0] = hi0; sp = 1
    stats = np.zeros(12, dtype=np.int64)   # 0 boxes,1 empty,2..5 eq tests,6 krawczyk,7 lemma12,8 maxdepth,9 abort,10 unresolved
    S = np.zeros((10, 8, 8))
    unres = np.empty((unres_cap, NV, 2)); nun = 0
    while sp > 0:
        sp -= 1
        lo = stack_lo[sp].copy(); hi = stack_hi[sp].copy()
        stats[0] += 1
        if stats[0] > maxboxes:
            stats[9] = 1
            break
        if not contract(lo, hi):
            stats[1] += 1; continue
        if K.shape[0] > 0:
            if inside(lo, hi, K) > 0:
                stats[6] += 1; continue
        code = exclude(lo, hi, S)
        if code > 0:
            stats[1 + code] += 1; continue
        # bisect widest
        w = 0.0; kk = 0
        for k in range(NV):
            if hi[k] - lo[k] > w:
                w = hi[k] - lo[k]; kk = k
        if w < minw:
            stats[10] += 1
            if nun < unres_cap:
                for k in range(NV):
                    unres[nun, k, 0] = lo[k]; unres[nun, k, 1] = hi[k]
                nun += 1
            continue
        mid = 0.5 * (lo[kk] + hi[kk])
        if sp + 2 >= 4000:
            stats[9] = 2
            break
        stack_lo[sp] = lo; stack_hi[sp] = hi; stack_hi[sp, kk] = mid; sp += 1
        stack_lo[sp] = lo; stack_hi[sp] = hi; stack_lo[sp, kk] = mid; sp += 1
        if sp > stats[8]: stats[8] = sp
    return stats, unres[:nun]

def initial_box():
    R = RMAX
    lo = np.array([-R] * 5 + [-R] * 3 + [-R] * 3, float)
    hi = np.array([R] * 5 + [R] * 3 + [2 * R] * 3, float)
    return lo, hi
