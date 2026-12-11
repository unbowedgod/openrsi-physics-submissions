"""make witness json from npz state: mkwit.py state.npz kind q_num/q_den M out.json"""
import sys, json, numpy as np
from fractions import Fraction
d=np.load(sys.argv[1]); kind=sys.argv[2]; q=sys.argv[3]; M=int(sys.argv[4])
vs=[d["v0"],d["v1"]]
K=max(max(np.nonzero(v)[0]) for v in vs)
vec=[[str(Fraction(float(x))) for x in v[:K+1]] for v in vs]
json.dump({"channel":kind,"q":q,"n":M,"vectors":vec},open(sys.argv[5],"w"))
