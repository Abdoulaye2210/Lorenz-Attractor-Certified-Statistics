import numpy as np, sys, time
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from model_np import *
N=int(sys.argv[1]) if len(sys.argv)>1 else 2**18
t0=time.time()
y=np.linspace(-1,1,N+1); d=2.0/N
f1=fpos(1.0)
yr=np.clip(y,-1+1e-300,f1)
pr=inv_pos(yr); pr=np.where(y<=-1,0.0,pr); pr=np.where(y>=f1,1.0,pr)
vr=(y>-1)&(y<=f1)
gr=np.where(pr>0, 1.0/dfpos(np.maximum(pr,1e-300)), 0.0)*vr
pl=-pr[::-1]; gl=gr[::-1]
# interpolation weights for piecewise-linear w at preimages
def lin(p):
    t=(p+1)/d; k=np.minimum(np.floor(t).astype(np.int64),N-1); th=t-k; return k,th
kr,thr=lin(pr); kl,thl=lin(pl)
def K(w):
    return gr*((1-thr)*w[kr]+thr*w[kr+1]) + gl*((1-thl)*w[kl]+thl*w[kl+1])
w=np.ones(N+1); w[0]=w[-1]=0
mass=lambda w: d*(w.sum()-0.5*(w[0]+w[-1]))
for it in range(500):
    wn=K(w); wn/=mass(wn); e=np.abs(wn-w).max(); w=wn
    if e<1e-15: break
print("N=%d it=%d e=%.1e time %.1fs"%(N,it,e,time.time()-t0))
w=0.5*(w+w[::-1])
# statistics with Gauss-Legendre per cell on x>0 (w linear on each cell)
gx,gw=np.polynomial.legendre.leggauss(10)
a=y[N//2:-1]; b=y[N//2+1:]
X=(0.5*d)*gx[None,:]+(0.5*(a+b))[:,None]; Wq=(0.5*d)*gw[None,:]
wl=w[N//2:-1][:,None]; wr=w[N//2+1:][:,None]; WX=wl+(wr-wl)*(X-a[:,None])/d
lam=2*np.sum(np.log(dfpos(X))*WX*Wq); rb=2*np.sum(rpos(X)*WX*Wq); zb=2*np.sum(Zpos(X)*WX*Wq)
print("lambda(f)=%.10f rbar=%.10f lambda1=%.10f <z>=%.10f"%(lam,rb,lam/rb,zb/rb))
# variation quantities for the a posteriori bound (estimates)
xs=y[N//2:]; g=np.where(xs>0,1/dfpos(np.maximum(xs,1e-300)),0.0)
q=np.where(xs>0,-d2fpos(np.maximum(xs,1e-300))/dfpos(np.maximum(xs,1e-300))**3,0.0)
ws=w[N//2:]; wd=np.diff(ws)/d
V1=np.sum(np.abs(wd)*np.diff(g**2))+np.sum(np.abs(np.diff(wd))*g[1:-1]**2)
V2=np.sum(np.abs(np.diff(ws*q)))
V3=abs(wd[-1])*g[-1]**2
VarD=2*(V1+V2+V3)
print("Var(w')=%.4f  V1=%.4f V2=%.4f V3=%.4f  VarD<=%.4f  sup w=%.6f Var w=%.6f"%(np.abs(np.diff(np.diff(w)/d)).sum(),V1,V2,V3,VarD,w.max(),np.abs(np.diff(w)).sum()))
print("=> ||rho||_1 <= %.3e   V(rho) <= %.3e"%(d*d/4*VarD, d/2*VarD))
np.save('wcoll_%d.npy'%N,w)
