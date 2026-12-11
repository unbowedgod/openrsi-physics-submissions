import numpy as np, jax.numpy as jnp, opt
T=12.72911958; D=-1.43281803
A=[-1.98920752,0.10028046,0.71976922,0.65327507]; al=[-6.31464092,1.08234350,-0.43203706,0.20638712]
def xi(t,sgn):
    s=sum(al[n]*np.sin(2*np.pi/T*(n+1)*(1+0.5*np.tanh(A[n]))*(t-T/2)) for n in range(4))
    return s+sgn*D*(t-T/2)
def evalp(N,sgn):
    t=(np.arange(N)+0.5)*T/N
    x=np.concatenate([[T],xi(t,sgn),[0.0]])
    st,J=opt.run(jnp.array(x),N,False)
    g=np.array(st[:,0]); z=g[0]
    F=abs((1+3*g[0]/z-3*g[1]/z**2+g[2]/z**3)/8)**2   # not a full fidelity; quick
    return float(J), np.abs(np.array(st[:,1]))**2, g[1]/g[0]**2, g[2]/g[0]**3, x
if __name__=="__main__":
    for sgn in (1,-1):
        for N in (400,4000):
            J,pr,a,b,x=evalp(N,sgn); print(sgn,N,J,pr,a,b)
