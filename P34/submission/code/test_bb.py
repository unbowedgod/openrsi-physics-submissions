import numpy as np, time, bb5
E=np.load('embeddings.npy'); C=np.load('embeddings_cls.npy')
K=np.zeros((0,11,2))
# soundness: tiny boxes around embedded true solutions must NOT be excluded
bad=0
for z in E:
    lo=z-1e-9; hi=z+1e-9
    ok=bb5.contract(lo,hi)
    code=bb5.exclude(lo,hi,np.zeros((10,8,8))) if ok else -1
    if not ok or code!=0: bad+=1; print('excluded a true solution!', ok, code, z)
print('soundness check on', len(E), 'embedded solutions: excluded', bad)
# a far-from-solution subbox: v in [0.5,1.5]^3
lo,hi=bb5.initial_box()
lo[8:]=0.5; hi[8:]=1.5
t=time.time(); st,un=bb5.run(lo,hi,K,1e-7,3_000_000,100); print('v in [0.5,1.5]^3:',st, len(un), f'{time.time()-t:.1f}s')
