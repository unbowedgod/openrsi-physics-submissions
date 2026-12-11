from master import *
b = sp.Symbol('b')
eqs = all_equations()
seedS = lambda s_, t_: -g2/(s_*t_)
seedD = lambda s_, t_: -k2/(s_*(1+b*s_))
bad = []
for key, e in eqs.items():
    v = sp.simplify(e.replace(FS, seedS).replace(FD, seedD))
    if v != 0: bad.append((sector(key), key, safe(key)))
print('nonzero after seed substitution:', bad)
# exponent factor: for each channel, sum of n-th powers of left (s,t,u) + right (s,t,u), n odd
n = sp.Symbol('n')
for T in CHANNELS:
    Tc = tuple(sorted(set(range(1,7)) - set(T)))
    inv = [s(*p) for p in itertools.combinations(T, 2)] + [s(*p) for p in itertools.combinations(Tc, 2)]
    print(T, [sp.expand(sum(v**k for v in inv) - (x1**k+x2**k+x3**k+x4**k)) for k in (3,5,7,9)])
# planar check vs 2610.02124 boxed eq. with generic symmetric B
c = sp.symbols('c0:12')
B = lambda s_, u_: 1 + c[0]*(s_+u_) + c[1]*(s_**2+u_**2) + c[2]*s_*u_ + c[3]*(s_**3+u_**3) + c[4]*s_*u_*(s_+u_)
e = eqs[((1,2,3,4,5,6),)].replace(FS, lambda s_, t_: -B(s_, t_)/(s_*t_))
paper = (x1*x3 - x2*x4)*B(x1,x2)*B(x3,x4) + x2*x4*B(x1,x2+x3)*B(x3,x1+x4) - x1*x3*B(x2,x1+x4)*B(x2+x3,x4)
print('planar ratio:', sp.simplify(e*x1*x2*x3*x4*(x2+x3)/paper))
