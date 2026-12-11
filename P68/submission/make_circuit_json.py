import json, sympy as sp
from sympy import sqrt
m=12; s=1/sqrt(2)
def bs(i,j):
    B=sp.eye(m); B[i,i]=s; B[j,i]=s; B[i,j]=s; B[j,j]=-s; return B
U=sp.eye(m); inp=[]
for j in range(3):
    a,b=4*j,4*((j+1)%3)+2; inp+=[a,b]; U=bs(a,b)*U
for k in range(3):
    U=bs(4*k,4*k+3)*U; U=bs(4*k+2,4*k+1)*U; U=bs(4*k+2,4*k+3)*U
c={'description':'12-mode heralded 3-qubit dual-rail GHZ source from 6 single photons (Chin-Karczewski-Kim / Varnava-Browne-Rudolph value 1/32). Convention: a_in^dag -> sum_o U[o][in] a_o^dag.',
   'modes':m,'input_modes':sorted(inp),'output_pairs':[[0,1],[4,5],[8,9]],
   'detected_modes':[2,3,6,7,10,11],'unitary':[[str(sp.nsimplify(U[r,cc])) for cc in range(m)] for r in range(m)]}
json.dump(c,open('circuit.json','w'),indent=1)
