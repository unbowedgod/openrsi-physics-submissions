"""Independent PC-306 audit. Python 3.9+, numpy, sympy, mpmath. No Round-1 imports."""
import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS",
             "MKL_NUM_THREADS"):
    os.environ[name] = "2"

import sys
import resource
from collections import Counter
import mpmath as mp
import numpy as np
import sympy as sp

rng = np.random.default_rng(30602)
mp.mp.dps = 100


def complex_array(shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


def density(factor):
    mat = factor @ factor.conj().T
    return mat / mat.trace().real


def ent(mat):
    eig = np.linalg.eigvalsh(mat)
    assert eig[0] > -2e-13 and abs(eig.sum() - 1) < 2e-13
    pos = eig[eig > 0]
    return -np.dot(pos, np.log(pos))


def marginal(mat, r):
    return mat.reshape(r, len(mat)//r, r, -1).trace(axis1=0, axis2=2)


def mi_variable_part(mat, r):
    return ent(marginal(mat, r)) - ent(mat)  # S(R) is the same at every u.


def pinched(mat):
    parity = np.arange(len(mat)) % 2
    return mat * (parity[:, None] == parity)


def named_state(indices):
    v = np.zeros((8, 1))
    v[indices] = 1
    return density(v)


def states():
    for name, indices in [('Bell_RA', [0, 5]), ('Bell_YA', [0, 3]),
                          ('GHZ', [0, 7]), ('W', [1, 2, 4])]:
        yield name, 2, named_state(indices)
    for i in range(1680):
        r, y = ((2, 2), (3, 2), (2, 3), (4, 2), (2, 1))[i % 5]
        d = 2*r*y
        family = (i//5) % 8
        if family == 0:
            name, mat = 'Haar pure', density(complex_array((d, 1)))
        elif family == 1:
            name, mat = 'rank two', density(complex_array((d, 2)))
        elif family == 2:
            name, mat = 'full rank', density(complex_array((d, d+1)))
        elif family == 3:
            name, f = 'coordinate face', complex_array((d, 3))
            f[rng.choice(d, size=d//2, replace=False)] = 0
            mat = density(f)
        elif family == 4:
            name, f = 'nearly pure', complex_array((d, d))
            f[:, 1:] *= 10**rng.uniform(-9, -3)
            mat = density(f)
        elif family == 5:
            name = 'product R:YA'
            mat = np.kron(density(complex_array((r, 2))), density(complex_array((2*y, 2))))
        elif family == 6:
            name, mat = 'weak coherence', density(complex_array((d, 3)))
            base = pinched(mat)
            mat = base + 10**rng.uniform(-8, -2)*(mat-base)
        else:
            name = 'maximally entangled A:RY'
            frame, _ = np.linalg.qr(complex_array((r*y, 2)))
            mat = density(frame.reshape(d, 1))
        yield name, r, mat


def stress():
    counts = Counter()
    min_eq, min_ratio, min_l, min_small = [np.inf]*4
    singular = 0
    comparisons = 0
    worst = None
    for name, r, w in states():
        counts[name] += 1
        m = pinched(w)
        x = w - m
        singular += int(np.linalg.eigvalsh(m)[0] < 1e-13)
        baseline = mi_variable_part(m, r)
        j1 = mi_variable_part(w, r) - baseline
        grid = sorted([.02, .15, .5, .9, 1-1e-9, 1., rng.uniform(.03, .99)])
        ratios = []
        for u in grid:
            ju = mi_variable_part(m+u*x, r) - baseline
            min_eq = min(min_eq, u*u*j1-ju)
            ratios.append(ju/u**2)
        increments = np.diff(ratios)
        k = np.argmin(increments)
        if increments[k] < min_ratio:
            min_ratio = increments[k]
            worst = (name, w, r, grid[k], grid[k+1])
        comparisons += len(grid)-1
        # Direct inequality in nats. At 1e-7 the quotient loses significant digits.
        u = 1e-7
        min_small = min(min_small, u*u*j1 - (mi_variable_part(m+u*x, r)-baseline))
        for s in (0., rng.random(), 1-1e-9, 1.):
            z = x-s*m
            def positive_trace(h):
                return np.maximum(np.linalg.eigvalsh(h), 0).sum()
            min_l = min(min_l, positive_trace(z)-positive_trace(marginal(z,r)))
    print("Seed 30602. State families:", dict(counts))
    print("Total states", sum(counts.values()), "pinched minimum eigenvalue < 1e-13:", singular)
    print("Minimum Eq.(1) slack (nats), grid / tiny t:", min_eq, min_small)
    print("Minimum adjacent normalized increment:", min_ratio, "comparisons:", comparisons)
    print("Minimum hockey-stick loss:", min_l)
    replay_ratio(*worst)
    assert min_eq >= -2e-12 and min_small >= -2e-12 and min_ratio >= -2e-10 and min_l >= -1e-13


def replay_ratio(name, arr, r, u0, u1):
    # Interpret input entries in high precision, then project the rounded
    # representative onto density matrices. Record how much had to change.
    w = mp.matrix(arr.tolist())
    w = (w+w.H)/2
    vals, vecs = mp.eighe(w)
    fixed = [max(mp.mpf(0), v) for v in vals]
    w = vecs * mp.diag([v/sum(fixed) for v in fixed]) * vecs.H
    correction = max(abs(w[i,j]-arr[i,j]) for i in range(w.rows) for j in range(w.cols))
    m = w.copy()
    for i in range(m.rows):
        for j in range(m.cols):
            if (i-j)%2:
                m[i,j]=0
    def variable_part(state):
        def entropy(h):
            return -sum(x*mp.log(x) for x in mp.eighe(h,eigvals_only=True) if x>0)
        n=state.rows//r
        reduced=mp.matrix(n)
        for k in range(r):
            reduced+=state[k*n:(k+1)*n,k*n:(k+1)*n]
        return entropy(reduced)-entropy(state)
    baseline=variable_part(m)
    def ratio(u):
        u=mp.mpf(u)
        return (variable_part(m+u*(w-m))-baseline)/u**2
    change=ratio(u1)-ratio(u0)
    print("100-digit replay of worst ratio increment:",name,u0,u1,mp.nstr(change,10),
          "max physical-state repair:",mp.nstr(correction,6))
    assert change > -mp.mpf('1e-85')


def dense_hybrids():
    # A channel tensor on matrix units, indexed (out bra, out ket, in bra, in ket).
    # Contract with a single purification at n=2 and n=3, retaining every flag.
    gaps=[]
    last=[]
    for t in (.1,.5,.95):
        g=t*t/(1+t*t)
        for q in (g,(1+g)/2):
            a,b,c=(1-q)*t*t,(1-q)*(1-t*t),q
            n_map=np.zeros((3,3,2,2))
            f_map=np.zeros((5,5,2,2))
            for i in range(2):
                for j in range(2):
                    n_map[i,j,i,j]=(1-q)*(1 if i==j else t)
                    f_map[i,j,i,j]=a
                    if i==j:
                        n_map[2,2,i,j]=c
                        f_map[2+i,2+i,i,j]=b
                        f_map[4,4,i,j]=c
            for n in (2,3):
                r=2
                w=density(complex_array((r*2**n,1)))
                vals=[]
                for k in range(n+1):
                    maps=[f_map]*k+[n_map]*(n-k)
                    args=[w.reshape([r]+[2]*n+[r]+[2]*n),list(range(2*n+2))]
                    left=[2*n+2+i for i in range(n)]
                    right=[3*n+2+i for i in range(n)]
                    for j,ch in enumerate(maps):
                        args.extend([ch,[left[j],right[j],1+j,n+2+j]])
                    size=r*int(np.prod([len(ch) for ch in maps]))
                    out=np.einsum(*args,[0]+left+[n+1]+right,optimize=True).reshape(size,size)
                    vals.append(mi_variable_part(out,r))  # exactly I_c for this purification
                gaps.extend(np.diff(vals))
                last.append(vals[-1])
                if q==g:
                    assert abs(vals[-1]) < 2e-12
    print("Dense two/three-use hybrids:",len(gaps),"minimum increase:",min(gaps),
          "maximum final coherent information (nats):",max(last))
    assert min(gaps)>-2e-12 and max(last)<2e-12


def exact():
    # a,b,d positive with c=a+d; weights homogeneous until a+b+c=1 is imposed.
    a,b,d = sp.symbols('a b d', positive=True)
    c = a+d
    v = sp.zeros(25, 2)
    for j in range(2):
        for bob,eve,w in [(j,0,a), (2+j,1+j,b), (4,3+j,c)]:
            v[5*bob+eve,j] = sp.sqrt(w)
    assert sp.simplify(v.H*v-(a+b+c)*sp.eye(2)) == sp.zeros(2)
    def embed(pairs, scale=1):
        k = sp.zeros(5)
        for row,col in pairs:
            k[row,col] = scale
        return k
    ks = [embed([(4,0)]), embed([(2,1),(3,2)]),
          embed([(0,3),(1,4)], sp.sqrt(a/c)),
          embed([(4,3)], sp.sqrt(d/c)), embed([(4,4)], sp.sqrt(d/c))]
    assert sp.simplify(sum((k.H*k for k in ks),sp.zeros(5))) == sp.eye(5)
    h = sp.Matrix(2,2,sp.symbols('h0:4'))
    joint = v*h*v.H
    bob = sp.Matrix(5,5,lambda i,j:sum(joint[i*5+k,j*5+k] for k in range(5)))
    eve = sp.Matrix(5,5,lambda i,j:sum(joint[5*k+i,5*k+j] for k in range(5)))
    diag = sp.diag(h[0,0],h[1,1])
    assert sp.simplify(bob-sp.diag(a*h,b*diag,c*h.trace())) == sp.zeros(5)
    assert sp.simplify(eve-sp.diag(a*h.trace(),b*diag,c*h)) == sp.zeros(5)
    diff = sp.simplify(sum((k*eve*k.H for k in ks),sp.zeros(5))-bob)
    assert diff == sp.zeros(5)
    print("Symbolic V, both partial traces, CPTP simulator and A(Fc(H))-F(H): exact on all four independent operator entries.")
    e,p,q,t = sp.symbols('e p q t', real=True)
    phi0 = sp.Matrix([sp.sqrt(1-p),sp.sqrt(p)])
    phi1 = sp.Matrix([sp.sqrt(1-p),-sp.sqrt(p)])
    # Real amplitudes for 0 <= p <= 1.
    mixture = (1-e)*phi0*phi0.T+e*phi1*phi1.T
    assert sp.simplify(mixture.det()-e*(1-e)*(1-(1-2*p)**2)) == 0
    assert sp.simplify(mixture.trace()-1) == 0
    vsmall=(1-sp.sqrt(1-4*e*(1-e)*(1-t*t)))/2
    slope=sp.diff(vsmall,e).subs(e,0)
    coeff=sp.expand(1-2*q-(1-q)*slope)
    assert sp.simplify(coeff-((1-q)*t*t-q)) == 0
    print("Symbolic small eigenvalue derivative:",slope,"leading entropy coefficient:",coeff)


def dilation_numeric():
    residual = 0.
    tests = 0
    for t in [0., 1e-8,.2,.5,.99999999,1.]:
        g = t*t/(1+t*t)
        for q in [g,(1+g)/2,1.]:
            a,b,c=(1-q)*t*t,(1-q)*(1-t*t),q
            v = np.zeros((25,2))
            for j in (0,1):
                v[5*j,j]=np.sqrt(a)
                v[5*(2+j)+1+j,j]=np.sqrt(b)
                v[20+3+j,j]=np.sqrt(c)
            U = np.kron(np.eye(3),v)
            vec = complex_array((6,1))
            frame, _ = np.linalg.qr(complex_array((3,2)))
            for h in (density(vec),density(frame.reshape(6,1)),complex_array((6,6))):
                z = (U@h@U.T).reshape(3,5,5,3,5,5)
                bob=z.trace(axis1=2,axis2=5)
                eve=z.trace(axis1=1,axis2=4)
                sim=np.zeros_like(bob)
                alpha = a/c if c else 0
                sim[:,:2,:,:2] = alpha*eve[:,3:,:,3:]
                sim[:,2:4,:,2:4]=eve[:,1:3,:,1:3]
                sim[:,4,:,4]=eve[:,0,:,0]+(1-alpha)*eve[:,3:,:,3:].trace(axis1=1,axis2=3)
                residual=max(residual,np.max(np.abs(sim-bob)))
                tests+=1
    print("Reference-extended dilation/simulation tests:", tests, "maximum entrywise error:", residual)
    assert residual < 1e-13


def hbit(x):
    if x == 0 or x == 1:
        return mp.mpf(0)
    return -(x*mp.log(x)+(1-x)*mp.log1p(-x))/mp.log(2)


def high_precision():
    # Analytic Bell_RA/GHZ spectrum: joint (1+-u)/2 and fixed marginal.
    # Keep u as an mp number before evaluating logs near 1/2.
    grid=list(map(mp.mpf,['1e-30','1e-12','.0001','.2','.9','.99999999999999999999999','1']))
    ratios=[(1-hbit((1-u)/2))/u**2 for u in grid]
    assert all(y>=x for x,y in zip(ratios,ratios[1:]))
    assert all(r<=1 for r in ratios)
    print("100-digit Bell/GHZ grid: min/max normalized gain (bits)",mp.nstr(min(ratios),16),mp.nstr(max(ratios),16))
    for t in map(mp.mpf,['.02','.5','.98']):
        g=t*t/(1+t*t)
        for fraction in map(mp.mpf,['.99','1','1.01']):
            q=g*fraction
            coeff=(1-q)*t*t-q
            for exponent in (100,1000,10000):
                e=mp.mpf(10)**(-exponent)
                det=e*(1-e)*(1-t*t)
                v=2*det/(1+mp.sqrt(1-4*det))
                ic=(1-2*q)*hbit(e)-(1-q)*hbit(v)
                norm=ic/(e*exponent*mp.log(10,2))
                if exponent==10000:
                    print("t, q/g, log10(e), scaled I_c, predicted limit:",mp.nstr(t,3),
                          mp.nstr(fraction,4),-exponent,mp.nstr(norm,14),mp.nstr(coeff,14))
                    assert (ic>0) == (fraction<1)
                # Compare the next coefficient after removing the log singularity.
                expected=(coeff+(1-q)*(1-t*t)*mp.log(1-t*t))/mp.log(2)
                err=abs(ic/e-coeff*exponent*mp.log(10,2)-expected)
                assert err < mp.mpf('1e-89')


if __name__ == '__main__':
    print("numpy",np.__version__,"sympy",sp.__version__,"mpmath",mp.__version__)
    exact()
    stress()
    dilation_numeric()
    high_precision()
    dense_hybrids()
    rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print("Peak process RSS (MiB):",round(rss/(1024**2 if sys.platform=='darwin' else 1024),1))
    print("PASS")
