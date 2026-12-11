import json, numpy as np, itertools, sys
res = json.load(open(sys.argv[1] if len(sys.argv)>1 else 'classes_n8.json'))
def sym_ops(q, tol=1e-6):
    """count rotations / reflections (about c=0) mapping point set to itself"""
    n=len(q); refl=0; rot=0
    ang=np.arctan2(q[:,1],q[:,0]); rr=np.hypot(q[:,0],q[:,1])
    cands=set()
    for i in range(n):
        for j in range(n):
            if rr[i]>1e-6 and rr[j]>1e-6 and abs(rr[i]-rr[j])<1e-5:
                cands.add(round(((ang[i]+ang[j])/2)%np.pi,7))   # reflection axes
    axes=[]
    for a in cands:
        R=np.array([[np.cos(2*a),np.sin(2*a)],[np.sin(2*a),-np.cos(2*a)]])
        p=q@R.T
        d=np.sqrt(((p[:,None]-q[None])**2).sum(-1)).min(1).max()
        if d<tol and not any(abs(((a-b+np.pi/2)%np.pi)-np.pi/2)<1e-5 for b in axes): axes.append(a)
    for k in range(1,n+1):
        t=2*np.pi/k
        R=np.array([[np.cos(t),-np.sin(t)],[np.sin(t),np.cos(t)]])
        d=np.sqrt(((q@R.T)[:,None]-q[None])**2).sum(-1) if False else np.sqrt((((q@R.T)[:,None]-q[None])**2).sum(-1)).min(1).max()
        if d<tol: rot=max(rot,k)
    return len(axes), rot
def max_collinear(q, tol=1e-7):
    n=len(q); best=2; bestset=None
    for i,j in itertools.combinations(range(n),2):
        d=q[j]-q[i]; d/=np.linalg.norm(d)
        nrm=np.array([-d[1],d[0]])
        on=[k for k in range(n) if abs((q[k]-q[i])@nrm)<tol]
        if len(on)>best: best=len(on); bestset=on
    return best
def min_width(q):
    # min over directions of projection range; critical directions are perpendicular to edges of hull
    best=1e9
    n=len(q)
    for i,j in itertools.combinations(range(n),2):
        d=q[j]-q[i]; d/=np.linalg.norm(d); nrm=np.array([-d[1],d[0]])
        p=q@nrm; best=min(best,p.max()-p.min())
    return best
out=[]
for k,C in enumerate(res):
    q=np.array(C['q'])
    na,rot=sym_ops(q)
    mc=max_collinear(q)
    # count of collinear 4-sets and 3-sets
    n3=sum(1 for t in itertools.combinations(range(8),3) if abs(np.cross(q[t[1]]-q[t[0]],q[t[2]]-q[t[0]]))<1e-7)
    w=min_width(q)
    print(f"{k:2d} I={C['I']:.8f} axes={na} rot={rot} maxcollinear={mc} collinear3sets={n3} minwidth={w:.6f} maxr={np.hypot(*q.T).max():.5f}")
