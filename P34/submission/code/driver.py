"""Parallel, restartable driver for the bb5 exclusion run.
usage: python driver.py OUTDIR [nchunks] [cap] [workers]
Writes OUTDIR/chunks.npy (the chunk boxes) once, then appends one JSON line per finished chunk to
OUTDIR/results.jsonl; finished chunks are skipped on restart.
"""
import os, sys, json, time
os.environ['NUMBA_NUM_THREADS'] = '1'
import numpy as np
from multiprocessing import Pool

def make_chunks(n_target):
    import bb5
    lo, hi = bb5.initial_box()
    boxes = [(lo, hi)]
    while len(boxes) < n_target:
        new = []
        for lo, hi in boxes:
            lo = lo.copy(); hi = hi.copy()
            if not bb5.contract(lo, hi):
                continue
            k = int(np.argmax(hi - lo)); m = 0.5 * (lo[k] + hi[k])
            h1 = hi.copy(); h1[k] = m; l2 = lo.copy(); l2[k] = m
            new += [(lo, h1), (l2, hi)]
        boxes = new
    return np.array([np.stack([l, h], -1) for l, h in boxes])

def work(args):
    cid, box, cap, minw = args
    import bb5
    K = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), os.environ.get('P34_KBOXES', 'kboxes.npy')))
    t = time.time()
    st, un = bb5.run(box[:, 0].copy(), box[:, 1].copy(), K, minw, cap, 50)
    return {'id': int(cid), 'stats': st.tolist(), 'unres': un.tolist(), 'sec': round(time.time() - t, 2)}

def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 2048
    cap = int(float(sys.argv[3])) if len(sys.argv) > 3 else 20_000_000
    nw = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    minw = 1e-9
    cf = os.path.join(out, 'chunks.npy')
    if not os.path.exists(cf):
        np.save(cf, make_chunks(n))
    chunks = np.load(cf)
    rf = os.path.join(out, 'results.jsonl')
    done = set()
    if os.path.exists(rf):
        for line in open(rf):
            try: done.add(json.loads(line)['id'])
            except Exception: pass
    todo = [(i, chunks[i], cap, minw) for i in range(len(chunks)) if i not in done]
    print(f'{len(chunks)} chunks, {len(done)} done, {len(todo)} to do', flush=True)
    t0 = time.time(); tot = 0
    with Pool(nw) as pool, open(rf, 'a') as f:
        for r in pool.imap_unordered(work, todo, chunksize=1):
            f.write(json.dumps(r) + '\n'); f.flush()
            tot += r['stats'][0]
            print(f"chunk {r['id']} boxes {r['stats'][0]} unres {r['stats'][10]} abort {r['stats'][9]} {r['sec']}s | total {tot} {time.time()-t0:.0f}s", flush=True)
    print('finished', flush=True)

if __name__ == '__main__':
    main()
