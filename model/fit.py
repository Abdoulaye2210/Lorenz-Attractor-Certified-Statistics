# Least-squares fit of the computed quotient map, roof and z-integral by Chebyshev expansions in u=s^alpha.
import numpy as np, json
from numpy.polynomial import chebyshev as C
D=np.loadtxt('../lorenz_numerics/quot_data.txt')
s,f,r,Z=D[:,0],D[:,1],D[:,2],D[:,3]
LU=(-11+np.sqrt(1201.0))/2; AL=(8/3)/LU; N=32
u=s**AL; t=2*u-1
V=C.chebvander(t,N-1)
cf=np.linalg.lstsq(u[:,None]*V, f+1, rcond=None)[0]          # f+1 = u S(t)
cr=np.linalg.lstsq(V, r+np.log(s)/LU, rcond=None)[0]         # r + log(s)/lambda_u = R(t)
cz=np.linalg.lstsq(V, Z, rcond=None)[0]
m=json.load(open('model.json'))
for name,c,key in [('f',cf,'f_cheb'),('r',cr,'r_cheb'),('Z',cz,'Z_cheb')]:
    ref=np.array([float(x) for x in m[key]])
    print(name,"max |coef - model.json| = %.2e   max residual = %.3e"%(np.abs(c-ref).max(), np.abs((u*(V@c)-1 if name=='f' else (V@c-np.log(s)/LU if name=='r' else V@c))-(f if name=='f' else (r if name=='r' else Z))).max()))
