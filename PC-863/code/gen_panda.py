"""Generate PANDA input for the local polytope L(X,Y,A,B) in full probability coordinates
p(ab|xy), with no-signalling+normalization equations and symmetry generators as coordinate
permutations. Usage: python gen_panda.py X Y A B > file"""
import sys, itertools
X, Y, A, B = map(int, sys.argv[1:5])
name = lambda a, b, x, y: f"p{a}{b}_{x}{y}"
coords = [(a, b, x, y) for x in range(X) for y in range(Y) for a in range(A) for b in range(B)]
idx = {c: i for i, c in enumerate(coords)}
out = []
out.append("Names")
out.append(" ".join(name(*c) for c in coords))
# symmetry generators as maps: each line gives the image expression of each coordinate
def perm_map(f):
    # f maps coordinate tuple -> coordinate tuple; output line lists, for each coord c, name of f^{-1}? PANDA: line lists new value of each coordinate.
    # Map sends point p to p' with p'[c] = p[g(c)]; any bijection works as generator.
    return " ".join(name(*f(c)) for c in coords)
maps = []
def outcome_perm_A(x0, sigma):
    return lambda c: (sigma[c[0]] if c[2] == x0 else c[0], c[1], c[2], c[3])
def outcome_perm_B(y0, sigma):
    return lambda c: (c[0], sigma[c[1]] if c[3] == y0 else c[1], c[2], c[3])
for x0 in range(X):
    maps.append(perm_map(outcome_perm_A(x0, [1, 0] + list(range(2, A)))))
    if A > 2: maps.append(perm_map(outcome_perm_A(x0, list(range(1, A)) + [0])))
for y0 in range(Y):
    maps.append(perm_map(outcome_perm_B(y0, [1, 0] + list(range(2, B)))))
    if B > 2: maps.append(perm_map(outcome_perm_B(y0, list(range(1, B)) + [0])))
if X > 1:
    maps.append(perm_map(lambda c: (c[0], c[1], [1, 0] + list(range(2, X)) and ([1, 0] + list(range(2, X)))[c[2]], c[3])))
    if X > 2: maps.append(perm_map(lambda c: (c[0], c[1], (c[2] + 1) % X, c[3])))
if Y > 1:
    maps.append(perm_map(lambda c: (c[0], c[1], c[2], ([1, 0] + list(range(2, Y)))[c[3]])))
    if Y > 2: maps.append(perm_map(lambda c: (c[0], c[1], c[2], (c[3] + 1) % Y)))
if X == Y and A == B:
    maps.append(perm_map(lambda c: (c[1], c[0], c[3], c[2])))
out.append("Maps")
out += maps
out.append("Equations")
for x in range(X):
    for y in range(Y):
        out.append(" ".join(f"+{name(a,b,x,y)}" for a in range(A) for b in range(B)) + " = 1")
# no-signalling: sum_b p(ab|xy) independent of y; sum_a p(ab|xy) independent of x
for x in range(X):
    for a in range(A):
        for y in range(1, Y):
            out.append(" ".join(f"+{name(a,b,x,y)}" for b in range(B)) + " " + " ".join(f"-{name(a,b,x,0)}" for b in range(B)) + " = 0")
for y in range(Y):
    for b in range(B):
        for x in range(1, X):
            out.append(" ".join(f"+{name(a,b,x,y)}" for a in range(A)) + " " + " ".join(f"-{name(a,b,0,y)}" for a in range(A)) + " = 0")
out.append("Vertices")
for fa in itertools.product(range(A), repeat=X):
    for fb in itertools.product(range(B), repeat=Y):
        out.append(" ".join("1" if (fa[c[2]] == c[0] and fb[c[3]] == c[1]) else "0" for c in coords))
print("\n".join(out))
