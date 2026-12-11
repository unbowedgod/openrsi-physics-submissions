# numerical exploration: 5 bodies forced on the x-axis, 3 free; least-squares residual of the 16 CC equations
import numpy as np, sys
from scipy.optimize import least_squares
def F(z):
    x=z[:5]; u=z[5:8]; v=z[8:11]
    q=np.zeros((8,2)); q[:5,0]=x; q[5:,0]=u; q[5:,1]=v
    D=q[None,:,:]-q[:,None,:]; r2=(D**2).sum(-1); np.fill_diagonal(r2,1.0)
    inv3=r2**-1.5; np.fill_diagonal(inv3,0)
    c=q.mean(0)
    return ((D*inv3[...,None]).sum(1)+(q-c)).ravel()
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
N=int(sys.argv[2]) if len(sys.argv)>2 else 3000
rows=[]
for t in range(N):
    z0=np.concatenate([np.sort(rng.uniform(-2,2,5)), rng.uniform(-2,2,3), rng.uniform(-2,2,3)])
    try:
        s=least_squares(F,z0,method='lm',xtol=1e-14,ftol=1e-14,max_nfev=4000)
    except Exception: continue
    z=s.x; res=np.sqrt((s.fun**2).sum())
    q=np.zeros((8,2)); q[:5,0]=z[:5]; q[5:,0]=z[5:8]; q[5:,1]=z[8:11]
    d=np.sqrt(((q[:,None]-q[None])**2).sum(-1)); np.fill_diagonal(d,9)
    rows.append((res, np.abs(z[8:11]).min(), d.min(), z))
rows.sort(key=lambda r:r[0])
print("lowest residuals overall:")
for r in rows[:5]: print(f"  res={r[0]:.3e} min|v|={r[1]:.4f} mindist={r[2]:.4f}")
good=[r for r in rows if r[1]>0.02 and r[2]>0.1]
print("lowest residuals with min|v|>0.02, mindist>0.1:")
for r in good[:12]: print(f"  res={r[0]:.4e} min|v|={r[1]:.4f} mindist={r[2]:.4f} z={np.round(r[3],3).tolist()}")
