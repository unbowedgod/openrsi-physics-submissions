from lo import *
import numpy as np, math
H2 = np.array([[1,1],[1,-1]])/math.sqrt(2); H4 = np.kron(H2,H2)
m=8; U=np.eye(m,dtype=complex)
for i in range(4): U = bs(m,i,i+4) @ U
U = embed(m,[4,5,6,7],H4) @ U
best=None
for outm in [ (0,1,2,3),(4,5,6,7),(0,1,4,5),(0,2,4,6)]:
    tf,P,tr,h = analyse(U,[0,1,2,3],list(outm),2)
    print(outm, 'best fixed', max(tf), P[int(np.argmax(tf))], 'repair', tr, len(h))
