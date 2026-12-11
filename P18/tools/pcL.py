# Monte Carlo estimate of p_c(L) for L = S* minus vertical edges (a,b)-(a,b+1) with b-a odd (vdB-E graph).
import numpy as np, sys
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
rng=np.random.default_rng(1)
def span(n,p,full=False):
    o=rng.random((n,n))<p   # o[a,b], a=x, b=y
    idx=np.arange(n*n).reshape(n,n)
    rows=[];cols=[]
    def add(m,i,j):
        rows.append(i[m]);cols.append(j[m])
    # horizontal (a,b)-(a+1,b)
    m=o[:-1,:]&o[1:,:]; add(m,idx[:-1,:],idx[1:,:])
    # diagonals
    m=o[:-1,:-1]&o[1:,1:]; add(m,idx[:-1,:-1],idx[1:,1:])
    m=o[1:,:-1]&o[:-1,1:]; add(m,idx[1:,:-1],idx[:-1,1:])
    # vertical (a,b)-(a,b+1): keep if full or (b-a) even
    A,B=np.meshgrid(np.arange(n),np.arange(n-1),indexing='ij')
    keep=np.ones_like(A,bool) if full else ((B-A)%2==0)
    m=o[:,:-1]&o[:,1:]&keep; add(m,idx[:,:-1],idx[:,1:])
    r=np.concatenate(rows);c=np.concatenate(cols)
    g=coo_matrix((np.ones(len(r)),(r,c)),shape=(n*n,n*n))
    _,lab=connected_components(g,directed=False)
    lab=lab.reshape(n,n)
    bot=set(lab[:,0][o[:,0]]); top=set(lab[:,-1][o[:,-1]])
    return len(bot&top)>0
n=int(sys.argv[1]); T=int(sys.argv[2]); full=len(sys.argv)>3
for p in np.arange(0.400,0.446,0.005):
    s=sum(span(n,p,full) for _ in range(T))
    print(n,'full' if full else 'L',round(p,3),s/T,flush=True)
