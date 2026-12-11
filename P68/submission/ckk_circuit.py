"""Chin-Karczewski-Kim style N=3 GHZ circuit (12 modes, 6 photons), translated to dual rail.
Site k modes: q0=4k, q1=4k+1 (output qubit), d0=4k+2, d1=4k+3 (detected)."""
from lo import *
import numpy as np, math
H2 = np.array([[1,1],[1,-1]])/math.sqrt(2)
def ckk(N=3):
    m=4*N; U=np.eye(m,dtype=complex); inp=[]
    for j in range(N):            # source j: photons in 4j and 4(j+1)+2, HOM on a 50:50 BS
        a,b = 4*j, 4*((j+1)%N)+2; inp += [a,b]; U = bs(m,a,b) @ U
    for k in range(N):            # subtractor at site k
        U = bs(m,4*k,4*k+3) @ U; U = bs(m,4*k+2,4*k+1) @ U
        U = embed(m,[4*k+2,4*k+3],H2) @ U
    out = [x for k in range(N) for x in (4*k,4*k+1)]
    return U, sorted(inp), out
if __name__ == '__main__':
    U,inp,out = ckk(3)
    tf,P,tr,h = analyse(U,inp,out,3)
    fixed = [(0,1),(4,5),(8,9)]
    print('natural pairing', tf[P.index(fixed)] if fixed in P else None)
    print('best fixed', max(tf), P[int(np.argmax(tf))], 'herald-dependent pairing', tr, 'n heralds', len(h))
    for hh,p in h: print(hh, round(p*256,6))
