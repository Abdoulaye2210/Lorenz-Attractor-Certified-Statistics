# Non-rigorous sanity check of the rigorous LY constants: sample g_p and |g_p'| outside the collars.
import numpy as np, sys
import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from model_np import *
eta=1e-4
def g(y):  # 1/|f'(y)|
    a=np.abs(y); return 1.0/dfpos(a)
def gp(y): # g'(y) (odd)
    a=np.abs(y); return np.sign(y)*(-d2fpos(a)/dfpos(a)**2)
x=np.concatenate([np.linspace(-1,1,4000001)[1:-1]])
x=x[np.abs(x)>0]
ys=[x.copy()]
for k in range(12): ys.append(f(ys[-1]))
rig={}
for line in open('../runs/rho28/ly_12_1e-4.txt'):
    if line.startswith('#'): continue
    p,lam,b,gmax,W,nb=line.split(); rig[int(p)]=(float(lam),float(b),float(gmax))
for p in range(1,13):
    Y=np.array(ys[:p])               # y_0..y_{p-1}
    incoll=np.any(np.abs(Y)<eta,axis=0)
    G=np.prod(g(Y),axis=0)
    # derivative: sum_j g'(y_j) prod_{k>j} g(y_k)
    d=np.zeros_like(x); tail=np.ones_like(x)
    for j in range(p-1,-1,-1):
        d+=gp(Y[j])*tail; tail*=g(Y[j])
    core=~incoll
    print("p=%2d  sampled max g_p=%.6f (rig sup %.6f)   sampled max|g_p'| core=%.4f (rig B_p %.4f)"%(p,G.max(),rig[p][2],np.abs(d[core]).max(),rig[p][1]))
