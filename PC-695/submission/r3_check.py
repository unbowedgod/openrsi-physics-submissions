"""Exact PC-695 Round 3 calculations. Python standard library, one thread.

No input data or earlier checker is imported. Candidate generation uses integer
grids. All acceptance tests use integers or fractions.Fraction.
"""

from fractions import Fraction as F
from hashlib import sha256
from math import comb, factorial, isqrt
from platform import python_version


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def decimal_bound(x, places, upper=False):
    scale = 10**places
    n = -((-x * scale) // 1) if upper else (x * scale) // 1
    sign = "-" if n < 0 else ""
    whole, frac = divmod(abs(n), scale)
    return f"{sign}{whole}.{frac:0{places}d}"


def root_up(x):
    scale = 1 << 50
    n = isqrt((x * scale**2) // 1) + 1
    check((n-1)**2 <= x * scale**2 < n**2, "square root enclosure")
    return F(n, scale)


def check_transfer():
    # Rotate and scale to a=1, b=x+iy. Multiply the directional
    # derivative of G by S^2. All differences have individual degree <= 8.
    for x in range(9):
        for y in range(9):
            bb = x*x + y*y
            S = 1 + bb

            def dg(da, dai, db, dbi):
                d_im = dbi + 2*y*da - 2*x*dai
                d_S = 2*(da + x*db + y*dbi)
                return -S*d_im + y*d_S

            ag, ai = dg(1,0,0,0), dg(0,1,0,0)
            bg, bi = dg(0,0,1,0), dg(0,0,0,1)
            check(4*bb*S*S - ag*ag - ai*ai == 4*y*y*(S*S - bb*bb), "a gradient")
            check(S*S - bg*bg - bi*bi == 4*y*y, "b gradient")
            check(dg(y,-x,0,-1) == (1-2*bb)*S, "conservative transfer")
            check(dg(1,0,0,0) == -2*bb*y, "linear growth")
            check(dg(0,0,-x,-y) == (S-2*bb)*y, "linear decay")
    print("G: 5 polynomial identities, unisolvent 9 x 9 grid, a=1 by symmetry")


def short_periods():
    # On a closed (x,t) box, enclose the entire scalar comparison, without
    # replacing the b-mode transfer by a tangent or sampling trajectories.
    def margin(x0, x1, t0, t1, cap):
        r,s,v = ((x1-1)/(j*j*(j*j-x1)) for j in (2,3,4))
        check(0 <= v <= s <= r <= 1 and x1 < 4, "dissipation ordering")
        w = 1-t0*t0
        u = r*w + s*t0*t0
        beta = r*w
        losses = 3*beta/(1+beta) + t1*(root_up(u*s) + 2*root_up(s+u*v))
        demand = root_up(8*(x1-1)*(4-x0)*(1+u)*w/(cap*x0**3))
        return 1 - losses - demand

    left = F(1)
    for right, cap in [(F(3,2),F("7.3")), (F(31,20),F("9.6")),
                       (F(8,5),F("15.5")), (F(5,3),F(81)), (F("1.69"),F(560))]:
        cells = [(left**2, right**2, F(0), F(1), 0)]
        accepted, least = 0, F(1)
        while cells:
            a,b,t,u,depth = cells.pop()
            m = margin(a,b,t,u,cap)
            if m > 0:
                least = min(least,m)
                accepted += 1
                continue
            check(depth < 42, f"failed rectangle {a} {b} {t} {u}, cap={cap}")
            # Bisection preserves the shared endpoint in both children.
            if depth % 2 == 0:
                mid = (a+b)/2
                children = [(a,mid,t,u),(mid,b,t,u)]
            else:
                mid = (t+u)/2
                children = [(a,b,t,mid),(a,b,mid,u)]
            cells.extend((*child,depth+1) for child in children)
        print(f"L in [{left},{right}]: cap {cap}, {accepted} closed leaves,"
              f" worst strict margin >= {decimal_bound(least,12)}")
        left = right


def poly_product(a,b,order):
    return [sum(a[i]*b[j-i] for i in range(j+1)) for j in range(order+1)]


def onset():
    # v*v_y is computed as sin(i y) cos(j y), before dividing by n.
    # t is the first sine amplitude for u=k*v, epsilon=k^2. Rows index
    # amplitude degree; each dict contains the corresponding harmonics.
    V = [{}, {1:F(1)}]
    eps = [F(1)] + [F(0)]*6
    for degree in range(2,8):
        nonlinear = [F(0)]*(degree+1)
        for i in range(1,degree):
            for m,am in V[i].items():
                for n,bn in V[degree-i].items():
                    term = am*bn*n/2
                    nonlinear[m+n] += term
                    if m != n:
                        nonlinear[abs(m-n)] += term if m > n else -term
        eps[degree-1] = -nonlinear[1]
        row = {}
        for n in range(2,degree+1):
            correction = n**4*sum(eps[j]*V[degree-j].get(n,0) for j in range(1,degree))
            value = -(correction+nonlinear[n])/(n**4-n*n)
            if value:
                row[n] = value
        V.append(row)
    check(all(eps[j] == 0 for j in (1,3,5)), "half-period parity")
    norm2 = [sum(a*V[d-i].get(n,0) for i in range(1,d) for n,a in V[i].items())
             for d in range(7)]
    energy_t = [v/2 for v in poly_product(eps,norm2,6)]
    e1,e2,e3 = eps[2::2]
    # h=epsilon^(-1/2)-1. Equate coefficients in E=C1*h+C2*h^2+C3*h^3.
    h1 = -e1/2
    h2 = -e2/2 + F(3,8)*e1**2
    h3 = -e3/2 + F(3,4)*e1*e2 - F(5,16)*e1**3
    c1 = energy_t[2]/h1
    c2 = (energy_t[4]-c1*h2)/h1**2
    c3 = (energy_t[6]-c1*h3-2*c2*h1*h2)/h1**3
    check((c1,c2,c3) == (48,-284,F(14434,15)), "onset coefficients")
    print("epsilon(t) coefficients of t^2,t^4,t^6:", e1,e2,e3)
    print("physical energy coefficients of t^2,t^4,t^6:", *energy_t[2::2])
    print("physical M(1+h) coefficients:", c1,c2,c3)


def heat_cutoff():
    def exp_bounds(x):
        terms = [x**j/factorial(j) for j in range(19)]
        lo = sum(terms)
        hi = lo + terms[-1]*x/19/(1-x/20)
        return lo,hi

    _, e_hi = exp_bounds(F(1))
    for scale, cap in [(F(1),1830),(F(19,20),1822)]:
        exp_lo,_ = exp_bounds(2*scale)
        # Cube the comparison. All discarded exponential contributions
        # have the favorable sign and the geometric majorant is strict.
        check(6**3*(576*e_hi**2)**2*scale < (cap*(1-1/exp_lo))**3,
              "heat cutoff constant")
        print(f"all-length cutoff coefficient < {cap} at S*kappa^2={scale}")


WIDTH = 40
HEAD = 8
GRID = 1 << 184
INVERSE_GRID = 1 << 80
NU = F(9,8)
K0 = F(50000000,59733427)
EPS0 = K0*K0
MID = F("0.8370522605834079152")
SPREAD = F(1,400)
RADIUS = F(1,20)
TINY = F(1,10**48)


def diag(eps,n):
    return n*(eps*n*n-1)


def signed(a,n):
    if n < 0:
        return -signed(a,-n)
    return a[n] if n < len(a) else 0


def jac(a,eps,n,j):
    nonlinear = F(signed(a,n-j)-signed(a,n+j),2)
    return nonlinear + (diag(eps,n) if n == j else 0)


def inverse_head(a):
    # The result only proposes a preconditioner. The proof checks its
    # actual column sums, including the error from dyadic rounding.
    rows = [[jac(a,EPS0,n,j) for j in range(1,HEAD+1)] +
            [F(i == n) for i in range(1,HEAD+1)] for n in range(1,HEAD+1)]
    for j in range(HEAD):
        i = next(i for i in range(j,HEAD) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(HEAD):
            if i != j:
                scale = rows[i][j]
                rows[i] = [x-scale*y for x,y in zip(rows[i],rows[j])]
    return [[round(x*INVERSE_GRID) for x in row[HEAD:]] for row in rows]


def guess(k,initial,B):
    # Relax the projected equations on a fixed grid. Exact verification
    # below instead uses signed Laurent convolution, including rows 41..80.
    p,q = (k*k).as_integer_ratio()
    a = [round(GRID*x) for x in initial] + [0]*(WIDTH+1-len(initial))
    for _ in range(62):
        res = [0]
        for n in range(1,WIDTH+1):
            plus = sum(a[i]*a[n-i] for i in range(1,n))
            minus = sum(a[i]*a[n+i] for i in range(1,WIDTH-n+1))
            res.append(4*GRID*(p*n**3-q*n)*a[n] + q*(plus-2*minus))
        for n,row in enumerate(B,1):
            a[n] -= round(F(sum(b*g for b,g in zip(row,res[1:])),4*q*GRID*INVERSE_GRID))
        for n in range(HEAD+1,WIDTH+1):
            a[n] -= round(F(res[n],4*GRID*(p*n**3-q*n)))
    return [F(x,GRID) for x in a]


def wnorm(a,weight=NU):
    return sum(abs(v)*weight**n for n,v in enumerate(a) if v)


def precondition(B,a):
    # All callers supply at least HEAD rows. B itself is fixed at EPS0.
    low = [sum(x*y for x,y in zip(row,a[1:])) for row in B]
    high = [a[n]/diag(EPS0,n) for n in range(HEAD+1,len(a))]
    return [F(0)] + low + high


def full_residual(a,eps):
    width = len(a)-1
    out = [F(0)]
    for n in range(1,2*width+1):
        quad = sum(a[j]*(signed(a,n-j)-signed(a,n+j)) for j in range(1,width+1))/4
        out.append(diag(eps,n)*signed(a,n)+quad)
    check(out[-1] == a[-1]**2/4 > 0, "outermost omitted nonlinear row")
    return out


def matrix_bounds(c,B,weight=NU):
    width = len(c)-1
    first = HEAD+1
    colnorms = [sum(weight**(i-j)*abs(B[i][j]) for i in range(HEAD)) for j in range(HEAD)]
    inv = max(*colnorms, 1/diag(EPS0,first))
    D3 = max(*(n**3*b for n,b in enumerate(colnorms,1)), 1/(EPS0-F(1,first**2)))
    motion = wnorm(precondition(B,[n**3*v for n,v in enumerate(c)]),weight)
    unseen = wnorm(c,weight)/diag(EPS0,first)
    finite = F(0)
    for j in range(1,width+HEAD+1):
        col = [F(0)] + [jac(c,EPS0,n,j) for n in range(1,width+j+1)]
        applied = precondition(B,col)
        applied[j] -= 1
        finite = max(finite,wnorm(applied,weight)/weight**j)
    return max(finite,unseen),inv,D3,motion,finite,unseen


def energy_interval(c,eps,r):
    center = eps*sum(x*x for x in c)/2
    # Duality for the weighted norm and ||h||_2 <= ||h||_nu/nu.
    err = eps*(max(abs(x)/NU**n for n,x in enumerate(c))*r+(r/NU)**2/2)
    return center-err,center+err


def wave():
    seed = [F(0),F(3),F(-3,5),F(1,20),F(-1,250)]
    c = guess(K0,seed,inverse_head(seed))
    Bint = inverse_head(c)
    B = [[F(x,INVERSE_GRID) for x in row] for row in Bint]
    Z,beta,K,H,finite,unseen = matrix_bounds(c,B)
    res = full_residual(c,EPS0)
    Y = wnorm(precondition(B,res))
    check(Y+(Z+beta*TINY)*TINY < TINY and Z+beta*TINY < 1, "reference wave")
    e0 = energy_interval(c,EPS0,TINY)
    check(F("3.206688662879450832113064667") < e0[0] <= e0[1]
          < F("3.206688662879450832113064668"), "reference energy")
    print(f"wave: weights (9/8)^n, {WIDTH} center modes, {HEAD} dyadic head rows")
    seed_text = ",".join(str(int(x*GRID)) for x in c[1:])
    print("reference center SHA256 (ASCII comma-separated grid numerators):",
          sha256(seed_text.encode("ascii")).hexdigest())
    check(Y > F(1,10**53), "negative control: residual rejects radius 1e-53")
    print("lower bounds for |F[41]|, F[80] >=",
          decimal_bound(abs(res[41]),56), decimal_bound(res[80],108))
    check(res[41] != 0, "first omitted mode")
    print("weighted finite-column and all-uncomputed-column bounds <=",
          *(decimal_bound(x,9,True) for x in (finite,unseen)))
    print("reference residual Y <=",decimal_bound(Y,51,True),"; certified radius 1e-48")
    print("reference E in",decimal_bound(e0[0],35),decimal_bound(e0[1],35,True))
    # Published R1 seed, used solely to label the independently discovered root.
    old = [0,2967298071177988367,-587833961363351835,54405052205071970,
           -4081698789334245,266671506259475,-16058248621844,913582695968,
           -49867917344,2637341344,-136047746,6878072,-341995,16769,-813]
    distance = sum(abs(v-F(signed(old,n),10**18)) for n,v in enumerate(c))
    check(distance+TINY < F(1,10**16), "inside the earlier unweighted R1 ball")
    z1,b1,k1,m1,_,_ = matrix_bounds(c,B,F(1))
    plain_radius = F(51,1000)
    plain_q = z1+b1*plain_radius+k1*SPREAD
    plain_in = sum(map(abs,precondition(B,res)))+m1*SPREAD+plain_q*plain_radius
    check(plain_q < 1 and plain_in < plain_radius, "larger plain l1 tube uniqueness")
    print("unweighted reference distance to R1 center <=",decimal_bound(distance,21,True))
    print("plain l1 tube radius 0.051: q, image radius <=",
          decimal_bound(plain_q,8,True),decimal_bound(plain_in,8,True))
    q = Z + beta*RADIUS + K*SPREAD
    inclusion = Y+H*SPREAD+q*RADIUS
    check(q < 1 and inclusion < RADIUS, "uniform tube")
    print("tube beta,K,H,q,inclusion <=",
          *(decimal_bound(x,8,True) for x in (beta,K,H,q,inclusion)))
    # Derivatives with respect to epsilon in the weighted space. Use
    # separate l2 bounds in the pairings defining physical energy.
    a1 = (H+K*RADIUS)/(1-q)
    a2 = (beta*a1*a1+2*K*a1)/(1-q)
    a3 = 3*(beta*a1+K)*a2/(1-q)
    a4 = (beta*(4*a1*a3+3*a2*a2)+4*K*a3)/(1-q)
    V = root_up(sum(x*x for x in c)) + RADIUS/NU
    d1,d2,d3 = a1/NU,a2/NU,a3/NU
    emax = EPS0+SPREAD
    e1 = V*V/2+emax*V*d1
    e2 = 2*V*d1+emax*(d1*d1+V*d2)
    e3 = 3*(d1*d1+V*d2)+emax*(3*d1*d2+V*d3)
    e4 = 4*(3*d1*d2+V*d3)+emax*(4*d1*d3+3*d2**2+V*a4/NU)
    kmax = root_up(emax)
    curvature = 2*e1+4*emax*e2
    third = 12*kmax*e2+8*kmax**3*e3
    fourth = 12*e2+48*emax*e3+16*emax**2*e4
    print("tube epsilon-derivative norms A1,A2,A3 <=",
          *(decimal_bound(x,6,True) for x in (a1,a2,a3)))
    print("tube |f''|, |f'''| <=",decimal_bound(curvature,6,True),decimal_bound(third,6,True))
    print("tube A4, |f''''| <=",decimal_bound(a4,6,True),decimal_bound(fourth,6,True))

    def sample(k):
        a = guess(k,c,Bint)
        y = wnorm(precondition(B,full_residual(a,k*k)))
        dist = wnorm([v-w for v,w in zip(a,c)])
        check(abs(k*k-EPS0) < SPREAD and dist+TINY < RADIUS, "sample tube membership")
        check(y+q*TINY < TINY, "sample self-mapping")
        return a,energy_interval(a,k*k,TINY),y

    # Use both the historical spacing and a narrower bracket, with a
    # fresh residual test for each distinct wavenumber.
    mid,center_box,_ = sample(MID)
    for h in (F(1,10**14),F(1,10**17)):
        _,left,yl = sample(MID-h)
        _,right,yr = sample(MID+h)
        delta = center_box[0]-max(left[1],right[1])
        check(delta > 0, "interior peak")
        ddmin = (left[0]+right[0]-2*center_box[1])/h**2 - 2*h*third
        ddmax = (left[1]+right[1]-2*center_box[0])/h**2 + 2*h*third
        check(-153 < ddmin <= ddmax < -152, "strict concavity")
        top = max(left[1],right[1])-ddmin*h*h/2
        check(F("3.206688662879451057613969578") < center_box[0] <= top
              < F("3.206688662879451057613969579"), "peak energy")
        print(f"peak h={h}, side Y max <= {decimal_bound(max(yl,yr),51,True)}")
        print("  energies left, middle, right; outward 41 places")
        for box in (left,center_box,right):
            print(" ",decimal_bound(box[0],41),decimal_bound(box[1],41,True))
        print("  central lower - largest endpoint upper >=",decimal_bound(delta,42))
        print("  f'' enclosure",decimal_bound(ddmin,8),decimal_bound(ddmax,8,True))
    # Symmetric first difference and signed curvature give a narrower
    # peak box, independent of treating the middle sample as stationary.
    slope_lo = (right[0]-left[1])/(2*h) - third*h*h/6
    slope_hi = (right[1]-left[0])/(2*h) + third*h*h/6
    check(slope_lo <= slope_hi < 0 and -slope_lo/(-ddmax) < h, "peak slope")
    klow,khigh = MID+slope_lo/(-ddmax), MID+slope_hi/(-ddmin)
    peaklow = center_box[0] + slope_hi**2/(-2*ddmin)
    peakhigh = center_box[1] + slope_lo**2/(-2*ddmax)
    check(MID-h < klow <= khigh < MID+h and peaklow <= peakhigh <= top,
          "refined peak")
    print("refined peak k* in",decimal_bound(klow,31),decimal_bound(khigh,31,True))
    print("refined peak L* in",decimal_bound(1/khigh,30),decimal_bound(1/klow,30,True))
    print("local peak E* in",decimal_bound(peaklow,46),decimal_bound(peakhigh,46,True))
    reach = F(1,800)+h
    check(0 < MID-reach and EPS0-SPREAD < (MID-reach)**2 < (MID+reach)**2
          < EPS0+SPREAD and (MID-h)*400 > 1, "nearest positive copies")
    loss = -ddmin/8 + third/(48*400)
    check(loss < 32, "L >= 400")
    print("all real L >= 400: cubic Taylor loss constant <=",decimal_bound(loss,6,True))
    # Four more fully validated samples enclose f''' at an intermediate
    # point. Move to k* using the uniform fourth-derivative bound.
    step = F(1,10**8)
    stencil = [sample(MID+j*step/2)[1] for j in (-3,-1,1,3)]
    signs = [-1,3,-3,1]
    low = sum(w*box[int(w < 0)] for w,box in zip(signs,stencil))/step**3
    high = sum(w*box[int(w > 0)] for w,box in zip(signs,stencil))/step**3
    local_third = max(abs(low),abs(high)) + fourth*(3*step/2+h)
    loss = -ddmin/8 + local_third/(48*400) + fourth/(384*400**2)
    check(loss < 20, "quartic Taylor repeat bound")
    print("at k*, |f'''| <=",decimal_bound(local_third,5,True))
    print("all real L >= 400: quartic Taylor loss constant <=",decimal_bound(loss,6,True))
    width_k = F(3,2000)
    check(0 < MID+h-width_k and (MID+h-width_k)**2 < EPS0-SPREAD
          and EPS0+SPREAD < (MID-h+width_k)**2, "full tube distance from peak")
    curvature_drift = local_third*width_k + fourth*width_k**2/2
    check(ddmax+curvature_drift < -117, "strict concavity on the entire tube")
    print("entire positive-k tube: sup f'' <=",decimal_bound(ddmax+curvature_drift,5,True))
    reach = F(1,2*336)+h
    check(EPS0-SPREAD < (MID-reach)**2 < (MID+reach)**2 < EPS0+SPREAD
          and MID-reach > 0 and (MID-h)*336 > 1, "336 coverage")
    loss336 = -ddmin/8 + local_third/(48*336) + fourth/(384*336**2)
    check(loss336 < 20, "336 Taylor bound")
    print("all real L >= 336: quartic Taylor loss constant <=",decimal_bound(loss336,6,True))
    return mid,h,a1,(peaklow,peakhigh)


def moment_bound(power):
    # Successive ratios for n^power/nu^n decrease with n. Once a ratio
    # is <= 1 the entire infinite suffix is below its initial value.
    n = 1
    while F(n+1,n)**power > NU:
        n += 1
    return n**power/NU**n


def bernstein_on_interval(power,lo,hi):
    # Coefficients in binomial(d,i)*s^i*(1-s)^(d-i), t=lo+(hi-lo)*s.
    degree = len(power)-1
    shifted = [sum(power[i]*comb(i,j)*lo**(i-j)*(hi-lo)**j
                   for i in range(j,degree+1)) for j in range(degree+1)]
    return [sum(shifted[j]*F(comb(i,j),comb(degree,j)) for j in range(i+1))
            for i in range(degree+1)]


def return_section(mid,h,a1,peak):
    # z = -k^3 sin(phi) H(cos(phi)); H = sum n^2 v_n U_(n-1).
    # The change of all Fourier coefficients across the peak bracket
    # is bounded by integrating the already validated epsilon derivative.
    eps_shift = h*(2*MID+h)
    drift = TINY + a1*eps_shift
    m1,m3,m5 = (moment_bound(p) for p in (1,3,5))
    y_seed = sum(n*a for n,a in enumerate(mid))
    y_error = eps_shift*abs(y_seed) + (MID+h)**2*m1*drift
    ylo,yhi = MID**2*y_seed-y_error, MID**2*y_seed+y_error
    C = (F("1.2662323370670545"),F("1.2662323370713253"))
    Ybox = (F("1.3591065061611036"),F("1.3591065061634906"))
    check(2*C[0]**2 < peak[0] <= peak[1] < 2*C[1]**2, "KWZ c box at peak")
    check(Ybox[0] < ylo <= yhi < Ybox[1], "KWZ y box throughout bracket")
    upper_at_1 = sum(n**3*a for n,a in enumerate(mid)) + m3*drift
    lower_at_minus1 = sum((-1)**(n-1)*n**3*mid[n] for n in range(1,len(mid))) - m3*drift
    check(upper_at_1 < 0 < lower_at_minus1, "transversal endpoints")
    # Use nine exact Chebyshev terms, bound all others in derivative
    # norm. U_(n-1) = sum of n cosines of orders <= n-1, counting
    # multiplicity, so its supremum is <= n and that of its derivative <= n^3.
    count = 9
    H = [F(0)]*count
    previous, current = [], [1]
    for n in range(1,count+1):
        for j,b in enumerate(current):
            H[j] += n*n*mid[n]*b
        following = [0]+[2*b for b in current]
        for j,b in enumerate(previous):
            following[j] -= b
        previous,current = current,following
    hp = [j*H[j] for j in range(1,len(H))]
    err = sum(n**5*abs(mid[n]) for n in range(count+1,len(mid))) + m5*drift
    upper_deriv = max(max(bernstein_on_interval(hp,F(j,4),F(j+1,4)))
                      for j in range(-4,4)) + err
    check(upper_deriv < 0, "exactly one internal return on each half-period")
    prior = (2*F("1.2662323370671162")**2, 2*F("1.2662323370712558")**2)
    check(prior[0] < peak[0] <= peak[1] < prior[1], "prior Newton image")
    print("KWZ section y(0) in",decimal_bound(ylo,17),decimal_bound(yhi,17,True))
    print("H(1) <=",decimal_bound(upper_at_1,7,True),"H(-1) >=",
          decimal_bound(lower_at_minus1,7),"sup H' <=",decimal_bound(upper_deriv,7,True))
    print("KWZ 2007 E=2*c^2 in",decimal_bound(prior[0],32),decimal_bound(prior[1],32,True))
    print("E* minus their lower endpoint in",
          decimal_bound(peak[0]-prior[0],28),decimal_bound(peak[1]-prior[0],28,True))
    scale = 10**44
    clo,chi = [isqrt((v*scale**2/2)//1) for v in peak]
    c_lo,c_hi = F(clo,scale),F(chi+1,scale)
    check(2*c_lo**2 < peak[0] <= peak[1] < 2*c_hi**2, "new KWZ parameter enclosure")
    print("identified c_infinity in",decimal_bound(c_lo,44),decimal_bound(c_hi,44,True))


def branch_connection(mid,h,a1):
    # w=v/epsilon=s*(sin(phi)+tail). Eliminate delta=L^2-1 by the
    # n=1 equation. The regularized tail equation has the form tail=s*P(tail).
    # This additional homotopy uses unweighted real sine coefficients.
    width, rad = 9,F(1,40)

    def P(tail):
        b = [F(0),F(1)]+list(tail[2:])
        g = -sum(b[j]*b[j+1] for j in range(1,len(b)-1))/2
        out = [F(0),F(0)]
        for n in range(2,2*width+1):
            quad = sum(b[j]*(signed(b,n-j)-signed(b,n+j)) for j in range(1,width+1))/4
            out.append((n*g*signed(tail,n)-quad)/(n**3-n))
        return out,g

    def derivative(tail,g):
        b = [F(0),F(1)]+list(tail[2:])
        # Columns j>width+4: Dg[e_j]=0, convolution only in n>=5.
        sup = abs(g)/((width+5)**2-1)+sum(map(abs,b))/(5**3-5)
        for j in range(2,width+5):
            dg = F(signed(b,1-j)-signed(b,1+j),2)
            total = F(0)
            for n in range(2,j+width+1):
                dq = (signed(b,n-j)-signed(b,n+j))*F(1,2)
                col = n*((g if n == j else 0) + dg*signed(tail,n)) - dq
                total += abs(col)/(n**3-n)
            sup = max(sup,total)
        return sup

    # s_* and the whole peak bracket, bounded in terms of the middle
    # certified profile. Dividing by a positive interval controls normalization.
    drift = TINY + a1*h*(2*MID+h)
    lo1,hi1 = mid[1]-drift,mid[1]+drift
    check(lo1 > 0, "normalization by the first mode")
    slo,shi = lo1/(MID+h)**2,hi1/(MID-h)**2
    tail0 = [F(0),F(0)]+[x/mid[1] for x in mid[2:]]
    normalization_error = drift*(1+sum(map(abs,tail0)))/lo1
    previous = None
    worst_q = worst_root = worst_join = F(0)
    matched = False
    for i in range(36):
        lo,hi = F(i,8),F(i+1,8)
        s = (lo+hi)/2
        tail = [F(0)]*(width+1)
        for _ in range(22):
            values,_ = P(tail)
            tail = [F(round(s*v*10**14),10**14) for v in values[:width+1]]
        values,g = P(tail)
        # ||P''|| <= ||tail||/3 + 2*(1+||tail||)/3 + 1/6.
        mass = sum(map(abs,tail))
        slope = derivative(tail,g)
        q = hi*(slope+(F(5,6)+mass+rad)*rad)
        ymid = sum(abs(s*v-signed(tail,n)) for n,v in enumerate(values))
        defect = ymid+(hi-s)*sum(map(abs,values))
        check(q < 1 and defect+q*rad < rad, "amplitude slab self-mapping")
        root_dist = defect/(1-q)
        worst_q,worst_root = max(worst_q,q),max(worst_root,root_dist)
        if previous is not None:
            prev_tail, prev_root = previous
            join = sum(abs(v-w) for v,w in zip(tail,prev_tail))+prev_root
            check(join < rad, "unique root shared at adjacent slab endpoint")
            worst_join = max(worst_join,join)
        previous = tail,root_dist
        # 1+delta stays positive on every box so the conversion to k and L is real.
        total_mass = mass+rad
        check(hi*(total_mass+total_mass**2)/2 < 1, "positive squared length")
        if lo <= slo <= shi <= hi:
            dist = sum(abs(v-signed(tail,n)) for n,v in enumerate(tail0))+normalization_error
            check(dist < rad, "peak belongs to the primary continuation")
            matched = True
            print("peak normalized into onset-connected slab",lo,hi,
                  "; distance <=",decimal_bound(dist,8,True))
    check(matched, "peak amplitude covered")
    print("primary continuation: 36 closed slabs s=0..9/2; max q, root distance, seam distance <=",
          *(decimal_bound(v,8,True) for v in (worst_q,worst_root,worst_join)))


if __name__ == "__main__":
    print(f"PC-695 R3 | CPython {python_version()} | exact integer/rational checks")
    check_transfer()
    short_periods()
    onset()
    heat_cutoff()
    branch_data = wave()
    return_section(*branch_data)
    branch_connection(*branch_data[:3])
    print("PASS: local Round 3 arithmetic and infinite-tail certificate")
