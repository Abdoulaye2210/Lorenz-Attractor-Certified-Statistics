# Numerical (non-rigorous) sensitivity of lambda1 = lambda(f)/rbar to perturbations of the model of the size of the fit error.
import numpy as np, sys, json
from numpy.polynomial import chebyshev as C
import model_np as M
N=2**16
def stats(CF,CR):
    M.CF=CF; M.CFd=C.chebder(CF); M.CFdd=C.chebder(M.CFd); M.CR=CR
    y=np.linspace(-1,1,N+1); d=2.0/N; f1=M.fpos(1.0)
    yr=np.clip(y,-1+1e-300,f1); pr=M.inv_pos(yr); pr=np.where(y<=-1,0.0,pr); pr=np.where(y>=f1,1.0,pr)
    vr=(y>-1)&(y<=f1); gr=np.where(pr>0,1.0/M.dfpos(np.maximum(pr,1e-300)),0.0)*vr
    pl=-pr[::-1]; gl=gr[::-1]
    def lin(p):
        t=(p+1)/d; k=np.minimum(np.floor(t).astype(np.int64),N-1); return k,t-k
    kr,thr=lin(pr); kl,thl=lin(pl)
    w=np.ones(N+1); w[0]=w[-1]=0
    for it in range(200):
        wn=gr*((1-thr)*w[kr]+thr*w[kr+1])+gl*((1-thl)*w[kl]+thl*w[kl+1]); wn/=d*wn.sum(); 
        if np.abs(wn-w).max()<1e-15: w=wn; break
        w=wn
    gx,gw=np.polynomial.legendre.leggauss(12)
    a=y[N//2:-1]; b=y[N//2+1:]
    # geometric refinement of the first cell handled by many Gauss points: split [0,d] into geometric pieces
    X=(0.5*d)*gx[None,:]+(0.5*(a+b))[:,None]; Wq=(0.5*d)*gw[None,:]
    wl=w[N//2:-1][:,None]; wr=w[N//2+1:][:,None]; WX=wl+(wr-wl)*(X-a[:,None])/d
    lam=2*np.sum(np.log(M.dfpos(X))*WX*Wq); rb=2*np.sum(M.rpos(X)*WX*Wq)
    return lam,rb
CF0=M.CF.copy(); CR0=M.CR.copy()
lam0,rb0=stats(CF0,CR0); print("base: lambda=%.10f rbar=%.10f lambda1=%.10f"%(lam0,rb0,lam0/rb0))
eps=3e-7
for k in range(0,6):
    CF=CF0.copy(); CF[k]+=eps; l,r=stats(CF,CR0)
    CR=CR0.copy(); CR[k]+=eps; l2,r2=stats(CF0,CR)
    print("k=%d  f-perturbation: d(lambda1)=%+.3e   r-perturbation: d(lambda1)=%+.3e"%(k,l/r-lam0/rb0,l2/r2-lam0/rb0))
