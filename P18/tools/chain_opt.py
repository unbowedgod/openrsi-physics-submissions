import sys, json, numpy as np
from chain import *
from scipy.optimize import minimize
d=0.0571262
th0=np.array([0,0, 0]+[d,0, d,0, 2*d,0,0, 0,0]*2)
def thr(th,lo=0.555,hi=0.575):
    for _ in range(30):
        mid=(lo+hi)/2
        if evaluate_fast(th,mid)[0]>0: lo=mid
        else: hi=mid
    return lo
obj=lambda th: -thr(th)
best=(obj(th0),th0)
print('start',-best[0])
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
for trial in range(4):
    x0=best[1]+rng.normal(0,0.03,len(th0))*(trial>0)
    r=minimize(obj,np.clip(x0,0,1),method='Nelder-Mead',options={'maxfev':6000,'xatol':1e-9,'fatol':1e-12,'adaptive':True})
    if r.fun<best[0]: best=(r.fun,r.x)
    print(trial,-r.fun,-best[0],flush=True); open("chain_best.json","w").write(json.dumps({"q":-best[0],"th":np.clip(best[1],0,1).tolist()}))
print('BEST',-best[0],np.round(np.clip(best[1],0,1),5).tolist())
