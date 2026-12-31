import numpy as np, sys, time
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from model_np import *
N=int(sys.argv[1]) if len(sys.argv)>1 else 2**20
t0=time.time()
y=np.linspace(-1,1,N+1); delta=2.0/N
f1=fpos(1.0)
# preimages of grid points under right branch (for y in (-1,f1]) ; clamp outside
yr=np.clip(y,-1+1e-300,f1)
pr=inv_pos(yr); pr=np.where(y<=-1,0.0,pr); pr=np.where(y>=f1,1.0,pr)
# left branch preimage: psi_-(y) = -psi_+(-y)
pl=-pr[::-1]
print("preimages done %.1fs"%(time.time()-t0))
def cumW(w):   # cumulative integral of step function w at grid points
    return np.r_[0.0,np.cumsum(w)*delta]
def W_at(Wg,x): # evaluate piecewise-linear cumulative at points x in [-1,1]
    return np.interp(x,y,Wg)
def L(w):
    Wg=cumW(w)
    a=W_at(Wg,pr); b=W_at(Wg,pl)
    return (np.diff(a)+np.diff(b))/delta
w=np.ones(N)/2.0
for it in range(3000):
    wn=L(w); err=np.abs(wn-w).sum()*delta; w=wn
    if it%200==0: print(it,err)
    if err<1e-14: break
print("iterations",it,"residual",err," mass",w.sum()*delta, "time %.1fs"%(time.time()-t0))
# statistics: cell integrals by 8-pt Gauss-Legendre on each cell (symmetry: integrate over x>0 and double)
gx,gw=np.polynomial.legendre.leggauss(8)
xm=0.5*(y[:-1]+y[1:]); pos=xm>0
a=y[:-1][pos]; b=y[1:][pos]
X=(0.5*(b-a))[:,None]*gx[None,:]+(0.5*(a+b))[:,None]; Wq=(0.5*(b-a))[:,None]*gw[None,:]
def cellint(fun): return (fun(X)*Wq).sum(1)
wp=w[pos]
lam=2*np.sum(wp*cellint(lambda s: np.log(dfpos(s))))
rbar=2*np.sum(wp*cellint(rpos))
zbar=2*np.sum(wp*cellint(Zpos))
print("N=%d  lambda(f)=%.9f  rbar=%.9f  lambda1=%.9f  <z>=%.9f"%(N,lam,rbar,lam/rbar,zbar/rbar))
print("Var(w)=%.6f  max w=%.6f  w(0+)=%.6f"%(np.abs(np.diff(w)).sum(),w.max(),w[N//2]))
np.save('w_np_%d.npy'%N,w)
