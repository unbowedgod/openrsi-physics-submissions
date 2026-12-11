import sys, json, numpy as np, time
from multiprocessing import Pool
def job(args):
    import audit_check as A
    t, lo, hi, code, budget = args
    ok, used, why = A.prove(lo, hi, budget)
    return {'leaf': int(t), 'prod_code': int(code), 'confirmed': bool(ok), 'subboxes': used, 'why': why}
if __name__ == '__main__':
    d = np.load(sys.argv[1]); out = sys.argv[2]; budget = int(sys.argv[3]) if len(sys.argv) > 3 else 512
    L = d['leaves']; C = d['codes']
    args = [(t, L[t][:, 0], L[t][:, 1], C[t], budget) for t in range(len(L))]
    t0 = time.time()
    with Pool(6) as p:
        res = p.map(job, args, chunksize=4)
    n = sum(r['confirmed'] for r in res)
    json.dump({'n': len(res), 'confirmed': n, 'budget': budget, 'sec': round(time.time() - t0, 1), 'results': res}, open(out, 'w'), indent=0)
    import collections
    print('leaves', len(res), 'confirmed', n, 'not confirmed', len(res) - n, f'{time.time()-t0:.0f}s')
    print('by production code:', {c: (sum(1 for r in res if r['prod_code'] == c and r['confirmed']), sum(1 for r in res if r['prod_code'] == c)) for c in sorted(set(r['prod_code'] for r in res))})
    print('independent reasons:', collections.Counter(k for r in res for k in r['why']))
    print('subboxes used: max', max(r['subboxes'] for r in res), 'mean', np.mean([r['subboxes'] for r in res]))
