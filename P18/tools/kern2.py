"""Generalised publication kernel (LtS is the special case d10=d11=d, dl10=dl11=delta, wb=hb=1, d01=0)."""
from cone import sign, role, nat, SWAP


class Kernel2:
    names = ['d10', 'd11', 'dl10', 'dl11', 'w', 'h', 'wb', 'hb', 'w0', 'h0', 'e10', 'e11', 'dw', 'oo10', 'tt10', 'to10', 'ot10', 'oo11', 'tt11', 'to11', 'ot11']

    def __init__(self, **kw):
        self.d10 = kw.get('d10', 0.0); self.d11 = kw.get('d11', 0.0)
        self.dl10 = kw.get('dl10', 0.0); self.dl11 = kw.get('dl11', 0.0)
        self.w = kw.get('w', 1.0); self.h = kw.get('h', 1.0)      # minority retention, record "one of two"
        self.wb = kw.get('wb', 1.0); self.hb = kw.get('hb', 1.0)  # record "both of two"
        self.w0 = kw.get('w0', 1.0); self.h0 = kw.get('h0', 1.0)  # record "none of two"
        self.pair = None
        if 'oo10' in kw:  # pair-type thinning replaces d/dl: per sender, publish-only probabilities
            self.pair = {s: tuple(kw[n + str(s)] for n in ('oo', 'tt', 'to', 'ot')) for s in (10, 11)}
        self.dw = kw.get('dw', 0.0)  # weak sender: thin a double majority success
        self.e10 = kw.get('e10', 0.0); self.e11 = kw.get('e11', 0.0)  # single fresh majority: thin non-10 child

    def valid(self):
        for d, dl in ((self.d10, self.dl10), (self.d11, self.dl11)):
            if not (0 <= dl <= d and 2 * d <= 1):
                return False
        if self.pair:
            for oo, tt, to, ot in self.pair.values():
                if min(oo, tt, to, ot) < 0 or 2 * oo > 1 or 2 * tt > 1 or to + ot > 1:
                    return False
        if not 0 <= 2 * self.dw <= 1:
            return False
        return all(0 <= x <= 1 for x in (self.w, self.h, self.wb, self.hb, self.w0, self.h0, self.e10, self.e11))

    def law(self, a, s, F, t):
        n = [nat(s, dd, tt) for dd, tt in zip(F, t)]
        if a is None:
            return [(tuple(n), 1.0)]
        o = (lambda x: x) if sign(a) == 1 else (lambda x: SWAP[x])
        so = o(s)
        maj = [i for i, dd in enumerate(F) if role(a, dd) != 'min']
        mn = [i for i, dd in enumerate(F) if role(a, dd) == 'min']
        opts = [(list(n), 1.0)]
        if len(maj) == 2 and n[maj[0]] and n[maj[1]] and so in (2, 3):
            d, dl = (self.d10, self.dl10) if so == 2 else (self.d11, self.dl11)
            i, j = maj
            ti, tj = int(o(t[i]) == 2), int(o(t[j]) == 2)
            pi_, pj_ = d + dl * (ti - tj), d + dl * (tj - ti)
            if self.pair:
                oo, tt, to, ot = self.pair[10 if so == 2 else 11]
                pi_, pj_ = {(0, 0): (oo, oo), (1, 1): (tt, tt), (1, 0): (to, ot), (0, 1): (ot, to)}[(ti, tj)]
            a1 = list(n); a1[j] = 0
            a2 = list(n); a2[i] = 0
            opts = [(list(n), 1 - pi_ - pj_), (a1, pi_), (a2, pj_)]
        elif len(maj) == 2 and n[maj[0]] and n[maj[1]] and so == 1 and self.dw > 0:
            i, j = maj
            a1 = list(n); a1[j] = 0
            a2 = list(n); a2[i] = 0
            opts = [(list(n), 1 - 2 * self.dw), (a1, self.dw), (a2, self.dw)]
        if len(maj) == 1 and so in (2, 3) and n[maj[0]] and o(t[maj[0]]) != 2:
            e = self.e10 if so == 2 else self.e11
            if e > 0:
                y0 = list(n); y0[maj[0]] = 0
                opts = [(list(n), 1 - e), (y0, e)]
        res = []
        for y, pr in opts:
            if pr == 0:
                continue
            r = 1.0
            if len(maj) == 2 and len(mn) == 1 and y[mn[0]] == 1 and o(t[mn[0]]) == 1:
                c = y[maj[0]] + y[maj[1]]
                r = {1: (self.w, self.h), 2: (self.wb, self.hb), 0: (self.w0, self.h0)}[c][0 if so == 1 else 1]
            if r < 1:
                y0 = list(y); y0[mn[0]] = 0
                res.append((tuple(y), pr * r)); res.append((tuple(y0), pr * (1 - r)))
            else:
                res.append((tuple(y), pr))
        return res
