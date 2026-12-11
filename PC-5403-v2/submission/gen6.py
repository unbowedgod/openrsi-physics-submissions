import itertools, sys
base = sys.argv[1] if len(sys.argv) > 1 else 'rs=bd:ac;tu=cd:abs;v=b:acrst;w=b:crstv;x=v:abw;y=v:abtw'
O = 'abcdrstuvwxy'
for X in O:
    rest = [c for c in O if c != X]
    for r in range(1, 5):
        for Z in itertools.combinations(rest, r):
            print(base + ';z=%s:%s' % (X, ''.join(Z)))
