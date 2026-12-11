"""Convert certify.py output (row indices) into a self-describing certificate."""
import sys, json
import copylp

src, dst = sys.argv[1], sys.argv[2]
c = json.load(open(src))
P = copylp.build([c['program']], sym=True)
letters, _ = copylp.parse(c['program'])
inv = {}
for (b, msk), col in P['cols'].items():
    inv[col] = msk


def sname(msk):
    return ''.join(ch for i, ch in enumerate(letters) if msk >> i & 1)


shannon = []
for j, v in c['lambda_'].items():
    t = P['tags_in'][int(j)]
    if t[0] == 'H':
        shannon.append(['H', letters[t[2]], v])
    else:
        _, _, i, k, km = t
        shannon.append(['I', letters[i], letters[k], sname(km), v])
copy_eq, sym_eq = [], []
for j, v in c['mu'].items():
    d = {sname(inv[col]): cf for col, cf in P['eq'][int(j)].items()}
    (sym_eq if P['tags_eq'][int(j)][0] == 'sym' else copy_eq).append([d, v])
out = dict(problem='PC-5403', program=c['program'], letters=''.join(letters),
           claim='Ing >= nu * H(abcd) for all finite random variables a,b,c,d, i.e. M <= -nu',
           nu=c['nu'], bound=c['bound'],
           identity='Ing - nu*h(abcd) = sum shannon + sum copy_eq + sum sym_eq (identically in all block coordinates)',
           shannon=shannon, copy_eq=copy_eq, sym_eq=sym_eq,
           primal_original={sname(int(k)): v for k, v in c['primal_original'].items()},
           primal_full={sname(inv[i]): v for i, v in enumerate(c['primal_full'])})
json.dump(out, open(dst, 'w'), indent=1)
print('shannon', len(shannon), 'copy_eq', len(copy_eq), 'sym_eq', len(sym_eq))
