"""Round an LP solution (beta, a) to an exact rational certificate JSON."""
import sys, json, math
import numpy as np
from fractions import Fraction as Fr


def make(beta, a, J, D, den=10**24, a_den=10**5):
    b = [Fr(int(round(float(x) * den)), den) for x in beta]
    b[J] = Fr(0); b[J - 1] = Fr(0)
    # Fourier: elevated Bernstein max <= 1, else scale down
    mx = None
    for k in range(D + 1):
        s = sum(b[j] * math.comb(J, j) * math.comb(D - J, k - j) for j in range(max(0, k - (D - J)), min(J, k) + 1)) / math.comb(D, k)
        mx = s if mx is None or s > mx else mx
    if mx > 1:
        lam = Fr(1) / mx
        lam = Fr(math.floor(lam * den), den)  # rational slightly below 1/mx
        b = [x * lam for x in b]
    af = Fr(int(round(a * a_den)), a_den)
    return dict(J=J, D=D, a='%d/%d' % (af.numerator, af.denominator),
                beta=['%d/%d' % (x.numerator, x.denominator) for x in b])


if __name__ == '__main__':
    beta = np.load(sys.argv[1]); a = float(sys.argv[2]); J = len(beta) - 1; D = int(sys.argv[3]); out = sys.argv[4]
    json.dump(make(beta, a, J, D), open(out, 'w'), indent=0)
    print('wrote', out)
