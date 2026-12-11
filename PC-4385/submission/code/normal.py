from master import *
S, D = sp.Function('S'), sp.Function('D')
def normalize(e):
    e = e.replace(FS, lambda a, b_: -g2*S(a, b_)/(a*b_)).replace(FD, lambda a, b_: -k2*D(a, b_)/a)
    return sp.factor(sp.together(e))
def canonical_args(e):
    # S symmetric; D(s,t)=D(s,-s-t): pick second arg with fewer minus signs deterministically
    def cS(a, b_):
        a, b_ = sorted([sp.expand(a), sp.expand(b_)], key=sp.default_sort_key); return S(a, b_)
    def cD(a, b_):
        o = sp.expand(-a - b_); b_ = sorted([sp.expand(b_), o], key=sp.default_sort_key)[0]; return D(sp.expand(a), b_)
    return e.replace(S, cS).replace(D, cD)
if __name__ == '__main__':
    eqs = all_equations()
    seen = {}
    for key in sorted(eqs, key=lambda k: (sector(k), k)):
        if sector(key) in ('MIX', 'TRIPLE') and safe(key) and eqs[key] != 0:
            num = sp.numer(normalize(eqs[key]))
            num = sp.factor(canonical_args(sp.expand(num)))
            print(sector(key), key, ':', num)
