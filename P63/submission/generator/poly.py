import numpy as np
def load(path):
    with open(path,'rb') as fh:
        k,N=np.frombuffer(fh.read(16),dtype=np.uint64)
        data=np.frombuffer(fh.read(),dtype=np.uint64).reshape(-1,2)
    codes=data[:,0].copy(); coefs=data[:,1].view(np.int64).copy()
    return int(k),codes,coefs
def trits(code,k):
    t=[]
    for _ in range(k): t.append(code%3); code//=3
    return t
