import numpy as np
def dump(path, k, D):
    items = sorted((u, v) for u, v in D.items() if v)
    arr = np.zeros((len(items), 2), dtype=np.uint64)
    for i, (u, v) in enumerate(items): arr[i, 0] = u; arr[i, 1] = np.int64(v).view(np.uint64)
    with open(path, 'wb') as fh:
        np.array([k, len(items)], dtype=np.uint64).tofile(fh); arr.tofile(fh)
