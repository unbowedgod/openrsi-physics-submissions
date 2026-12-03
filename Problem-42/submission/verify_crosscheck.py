"""Compare checker-format circuits on exact physical phase space. Python 3.9+."""
import argparse
from fractions import Fraction
from hashlib import sha256
from operator import add, sub, mul, truediv, neg
from pathlib import Path
import random
import re

OPS = dict(add=add, sub=sub, mul=mul, div=truediv, neg=neg)


def event(n, seed):
    """Mix padded incoming Weyl spinors by real reflections and complex phases."""
    rng = random.Random(seed)
    incoming = [[(Fraction(rng.randint(1, 7)), Fraction(rng.randint(-7, 7)))
                 for _ in range(2)] for _ in range(2)]
    rows = [list(row) + [(0, 0)] * (n - 4) for row in zip(*incoming)]
    for _ in range(3):
        v = [rng.randint(1, 7) for _ in range(n - 2)]
        scale = Fraction(2, sum(t*t for t in v))
        for row in rows:
            ar, ai = [scale * sum(t*z[k] for t, z in zip(v, row)) for k in range(2)]
            row[:] = [(r-t*ar, i-t*ai) for (r, i), t in zip(row, v)]
        j = rng.randrange(n - 2)
        for row in rows:
            r, i = row[j]
            row[j] = (-i, r)
    values = {}
    momenta = []
    for leg, ((a, b), (c, d)) in enumerate(incoming + list(zip(*rows)), 1):
        for name, value in zip(('1r', '1i', '2r', '2i'), (a, b, c, d)):
            values[f'la{leg}_{name}'] = value
        aa, bb = a*a + b*b, c*c + d*d
        sign = -1 if leg <= 2 else 1
        p = [sign*t for t in ((aa+bb)/2, a*c+b*d, a*d-b*c, (aa-bb)/2)]
        if p[0]*sign <= 0 or p[0]**2 != sum(x*x for x in p[1:]):
            raise ValueError('invalid massless momentum')
        momenta.append(p)
        values.update({f'p{leg}_{k}': x for k, x in enumerate(p)})
    if any(map(sum, zip(*momenta))):
        raise ValueError('momentum conservation failed')
    return values


def read_program(path, inputs):
    lines = path.read_text(encoding='ascii').splitlines()
    defined = set(inputs)
    code = []
    for line in lines[:-1]:
        dest, eq, op, *args = line.split()
        if (not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_]*', dest) or dest in defined
                or eq != '=' or op not in OPS or len(args) != (1 if op == 'neg' else 2)):
            raise ValueError(line)
        for arg in args:
            if arg not in defined and not re.fullmatch(r'-?[0-9]+', arg):
                raise ValueError(f'unknown operand {arg}')
        code.append((dest, OPS[op], args))
        defined.add(dest)
    ret, value = lines[-1].split()
    if ret != 'return' or value not in defined:
        raise ValueError(lines[-1])
    print(path.name, 'ops', len(code), 'sha256', sha256(path.read_text(encoding='ascii').encode('ascii')).hexdigest())
    return code, value


def evaluate(program, inputs):
    values = inputs.copy()
    code, ret = program
    for dest, operation, args in code:
        values[dest] = operation(*(values[a] if a in values else Fraction(a) for a in args))
    return values[ret]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('gist_directory', type=Path)
    args = parser.parse_args()
    for n, count in [(5, 85), (6, 2944)]:
        name = f'n{n}.slp'
        inputs = event(n, 20261203)
        print('submitted', end=' ')
        ours = read_program(Path(__file__).with_name(name),
                            [k for k in inputs if k.startswith('p')])
        print('Issue 12', end=' ')
        ref = read_program(args.gist_directory / name, inputs)
        if len(ours[0]) != count:
            raise ValueError('unexpected cost')
        for i in range(20):
            seed = 20261203 + 100*n + i
            inputs = event(n, seed)
            ratio = evaluate(ours, inputs) / evaluate(ref, inputs)
            if not isinstance(ratio, Fraction) or ratio != 1:
                raise ValueError(f'{name} seed {seed} ratio {float(ratio)}')
            print(f'{name} seed {seed} exact {ratio}/1 ratio {float(ratio):.12f}')


if __name__ == '__main__':
    main()
