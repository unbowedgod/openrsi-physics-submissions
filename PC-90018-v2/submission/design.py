"""LP proposal of exponential-tail weights (no proof burden; the certificate re-checks the minorant exactly).
design(R, c_list, beta, dtarget) -> (a_i, missing mass, A_i, least degrees P_i with delta_i <= dtarget).
CLI: python design.py R c1,c2,...
"""
import sys,math,json,numpy as np
from scipy.optimize import linprog
from math import factorial
def design(R,cs,beta=0.632,dtarget=2e-10):
    q=np.exp(-np.array(cs))
    rs=np.unique(np.concatenate([np.arange(R+1,6000),np.geomspace(6000,1e8,4000).astype(np.int64)]))
    Amat=q[None,:]**(rs[:,None]-R-1); b=1.0/rs.astype(float)**2
    mass=1/(1-q)
    res=linprog(-mass,A_ub=Amat/b[:,None],b_ub=np.ones(len(rs)),bounds=[(0,None)]*len(q),method='highs')
    a=res.x*(1-1e-9)
    tail=math.pi**2/6-sum(1/r**2 for r in range(1,R+1))
    missing=tail-float(a@mass)
    A=4*beta*a*mass/(1-q)
    P=[]
    for Ai in A:
        p=1
        while Ai>=p+2 or Ai**(p+1)/factorial(p+1)/(1-Ai/(p+2))>dtarget: p+=1
        P.append(p)
    return a,missing,A,P
if __name__=='__main__':
    R=int(sys.argv[1]); cs=[float(x) for x in sys.argv[2].split(',')]
    a,m,A,P=design(R,cs)
    print(R,cs,'missing %.6f'%m,'A',np.round(A,3),'P',P,'size',(1<<R)*int(np.prod([p+1 for p in P])))
