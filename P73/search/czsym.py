import os; os.environ["MODE"]="cz"
import sys, numpy as np, jax, jax.numpy as jnp, opt, optsym
from scipy.optimize import minimize
N=int(sys.argv[1])
def make(N):
    J=lambda x: opt.run(optsym.full(x,N),N,False)[1]
    def R(x):
        st,_=opt.run(optsym.full(x,N),N,False); g,r=st[:,0],st[:,1]
        z2=g[1]*jnp.conj(g[0])**2
        return jnp.concatenate([jnp.imag(r), jnp.angle(-z2)[None]])
    return jax.jit(J),jax.jit(jax.grad(J)),jax.jit(R),jax.jit(jax.jacfwd(R))
J,dJ,R,dR=make(N)
T=7.72506187; D=-0.92491109; A=[-0.89119131,0.63210387]; al=[-2.91001616,-0.08132401]
t=(np.arange(N)+0.5)*T/N
xi=sum(al[n]*np.sin(2*np.pi/T*(n+1)*(1+0.5*np.tanh(A[n]))*(t-T/2)) for n in range(2))-D*(t-T/2)
x0=np.concatenate([[T],xi[:N//2],[0.]])
print("Locher CZ TR-opt pulse J",float(J(x0)),np.asarray(R(x0)))
r=minimize(lambda x: float(J(x)),x0,jac=lambda x:np.asarray(dJ(x)),constraints=[{"type":"eq","fun":lambda x:np.asarray(R(x)),"jac":lambda x:np.asarray(dR(x))}],method="SLSQP",options={"maxiter":5000,"ftol":1e-15})
print("refined N",N,"J=%.9f"%float(J(r.x)),"R",np.max(np.abs(np.asarray(R(r.x)))),"T",r.x[0],r.message)
