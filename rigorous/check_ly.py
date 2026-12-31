"""Check of the Lasota-Yorke constants (files ly_*.txt, Table 7.1) by sampling, in double precision and with other code; not a proof.
   python3 check_ly.py model.json ly_file eta                    (for the maps f_rho; about one minute)
For p = 1,...,p0 the program evaluates sup g_p on all branches, the sum W_p of the variations over the collars, and the largest |g_p'| on the
cores (all points x with |f^k(x)| >= eta for k < p, the ends of the cores included).  The certified numbers must not be smaller."""
import json, sys, numpy as np
from math import sqrt
from numpy.polynomial import chebyshev as Ch
M = json.load(open(sys.argv[1])); cert = np.atleast_2d(np.loadtxt(sys.argv[2])); eta = float(sys.argv[3]); pmax = len(cert); m = 160
al = (8/3)/((-11+sqrt(M.get('disc', 1201)))/2); c = np.array([float(x) for x in M['f_cheb']]); c1 = Ch.chebder(c); c2 = Ch.chebder(c, 2)
G = lambda u: u*Ch.chebval(2*u-1, c); G1 = lambda u: Ch.chebval(2*u-1, c)+2*u*Ch.chebval(2*u-1, c1); G2 = lambda u: 4*Ch.chebval(2*u-1, c1)+4*u*Ch.chebval(2*u-1, c2)
f = lambda x: np.sign(x)*(-1+G(np.abs(x)**al)); g = lambda x: np.abs(x)**(1-al)/(al*G1(np.abs(x)**al))
def dg(x): u = np.abs(x)**al; return -np.sign(x)*(al*u*G2(u)+(al-1)*G1(u))/(al*u*G1(u)**2)
def psi(y):                       # inverse of the right branch by Newton's method, y in (-1, f(1)]
    u = np.clip((1+y)/G1(0.0), 0, 1)
    for _ in range(60):
        d = (G(u)-1-y)/G1(u); u = np.clip(u-d, 0, 1)
        if np.max(np.abs(d), initial=0) < 1e-16: break
    return u**(1/al)
f1 = min(1.0, float(f(np.array([1.0]))[0])); U = np.geomspace(1e-26, eta, m)
X = U[None, :].copy(); A = np.ones_like(X)       # points psi_omega(u), 0 < u < eta, and the product of g along the orbit from there to u; the side u < 0 by symmetry
Fw = [g(U)]; y = f(U)
for i in range(1, pmax): Fw.append(Fw[-1]*g(y)); y = f(y)
W = np.zeros(pmax+1); ends = []; cuts = [0.0]
for j in range(pmax):
    for p in range(j+1, pmax+1): F = A*Fw[p-1-j][None, :]; W[p] += 2*(np.abs(F[:, 0])+np.abs(np.diff(F, axis=1)).sum(1)).sum()
    ends.append(X[:, -1].copy())
    if j == pmax-1: break
    P = []; Q = []
    for s in (1, -1): ok = (s*X <= f1).all(1) & (s*X > -1).all(1); Z = s*psi(s*X[ok]); P.append(Z); Q.append(A[ok]*g(Z))
    X = np.concatenate(P); A = np.concatenate(Q); cuts += list(X[:, 0])+list(-X[:, 0])
J = np.unique(np.round(np.array(cuts), 15)); J = np.concatenate([[-1.0], J, [1.0]]); J = J[np.concatenate([[True], np.diff(J) > 1e-13])]      # ends of the branches
t = ((1-np.cos(np.linspace(0, np.pi, 402)))/2)[1:-1]; E = np.concatenate(ends)
x = np.concatenate([(J[:-1, None]+(J[1:]-J[:-1])[:, None]*t[None, :]).ravel(), E, -E, [1.0, -1.0]]); z = x.copy(); gp = np.ones_like(x); S = np.zeros_like(x); core = np.ones(len(x), bool); bad = 0
print('points', len(x), ' branches of the last iterate', len(J)-1, 'certified run', int(cert[-1, 5]))
print(' p   sup g_p: sampled certified    W_p: sampled certified    B_p: sampled certified')
for p in range(1, pmax+1):
    gz = g(z); S += dg(z)/gz/gp; gp = gp*gz; core &= np.abs(z) >= eta*(1-1e-9); s0 = gp.max(); b0 = np.abs(gp*S)[core].max(); z = f(z); r = cert[p-1]
    bad += s0 > r[3]*(1+1e-9) or W[p] > r[4]*(1+1e-6) or b0 > r[2]*(1+1e-6); print('%2d   %.6f %.6f   %.6f %.6f   %.4f %.4f' % (p, s0, r[3], W[p], r[4], b0, r[2]))
print('certified numbers smaller than sampled ones:', bad, '' if len(J)-1 == cert[-1, 5] else 'NUMBER OF BRANCHES DIFFERENT')
