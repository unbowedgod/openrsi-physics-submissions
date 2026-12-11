# how close do known classes come to having 5 bodies on one line?
import json, numpy as np, itertools
res=json.load(open('classes_n8.json'))
for k,C in enumerate(res):
    q=np.array(C['q']); best=(9,None)
    for i,j in itertools.combinations(range(8),2):
        d=q[j]-q[i]; d/=np.linalg.norm(d); nrm=np.array([-d[1],d[0]])
        dist=np.sort(np.abs((q-q[i])@nrm))
        # best line through i,j: 5th smallest distance
        if dist[4]<best[0]: best=(dist[4],(i,j))
    # also general line fit: best 5-subset total least squares
    bestf=9
    for S in itertools.combinations(range(8),5):
        P=q[list(S)]; P=P-P.mean(0); s=np.linalg.svd(P,compute_uv=False); bestf=min(bestf,s[1])
    print(k, f"5th-dist to line through a pair: {best[0]:.4f}; best 5-subset TLS residual {bestf:.4f}")
