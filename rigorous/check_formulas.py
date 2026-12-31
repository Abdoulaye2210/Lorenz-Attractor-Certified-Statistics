"""Numerical tests of formulas and inequalities in the proofs of the paper, in floating point (python3 check_formulas.py, from the folder
rigorous; numpy and mpmath; about half a minute).  The tests are a check against misprints. No proof uses them."""
import json, os
import mpmath as mp, numpy as np
from numpy.polynomial import chebyshev as C
here = os.path.dirname(os.path.abspath(__file__)); mp.mp.dps = 30; bad = []; rng = np.random.default_rng(3)
def ok(name, good, val=''):
    print('ok  ' if good else 'FAIL', name, val)
    if not good: bad.append(name)
# equation (6.4) and Theorem 6.2(i) for a stochastic matrix in place of the transfer operator
n = 40; P = rng.random((n, n)); P /= P.sum(0); w_, V_ = np.linalg.eig(P); h = np.real(V_[:, np.argmax(np.real(w_))]); h /= h.sum(); r = 1+rng.random(n); X, Y = rng.standard_normal((2, n)); X = X-r*(X@h)/(r@h); Y = Y-r*(Y@h)/(r@h)
R = np.linalg.pinv(np.eye(n)-P+np.outer(h, np.ones(n))); vX = R@(P@(X*h)); vY = R@(P@(Y*h)); sig = (X*Y)@h+X@vY+Y@vX; S = (X*Y)@h; Pk = np.eye(n)
for k in range(400): Pk = P@Pk; S += Y@(Pk@(X*h))+X@(Pk@(Y*h))
ok('Theorem 6.2(i): sigma(X,Y) = int XYh + int X v_Y + int Y v_X', abs(sig-S) < 1e-12)
eX, eY = 1e-2, -3e-2; Xt, Yt = X+eX*r, Y+eY*r; w = h*(1+.01*rng.standard_normal(n)); w /= w.sum(); vx, vy = vX+.01*rng.standard_normal(n), vY+.01*rng.standard_normal(n)
ok('equation (6.4)', abs(sig-((Xt*Yt)@w+Xt@vy+Yt@vx+(Xt*Yt)@(h-w)+Xt@(vY-vy)+Yt@(vX-vx)-eX*((r*Yt)@h)-eY*((r*Xt)@h)+eX*eY*((r*r)@h)-eX*(r@vY)-eY*(r@vX))) < 1e-12)
# Proposition 9.1(ii)
for b in (1, 2, 3, 4):
    c = 1/mp.quad(lambda x: (1-x*x)**b, [-1, 0, 1]); m = -2*c*mp.quad(lambda x: mp.log(x)*(1-x*x)**b, [0, 1e-6, 1e-2, 1]); q = c*mp.quad(lambda x: x*x*(1-x*x)**b, [-1, 0, 1])
    ok('Proposition 9.1(ii), beta = %d' % b, abs(m-mp.fsum(mp.mpf(1)/(2*j+1) for j in range(b+1))) < 1e-9 and abs(q-mp.mpf(1)/(2*b+3)) < 1e-12)
# Sections 12.5 and 12.8
u = mp.mpf(2)**-52; gam = 7*u/(1-7*u); e = mp.mpf('1.81e-10'); ok('Section 12.5: eps_mat^2 < 4e-20 < gamma/2 and (1-eps_mat^2)(1+gamma) >= 1', e**2 < 4e-20 and mp.mpf('4e-20') < gam/2 and (1-e**2)*(1+gam) >= 1)
for rho in (27.5, 27.75, 28, 28.25, 28.5):
    a = mp.mpf(16)/3/(-11+mp.sqrt(81+40*rho)); T = mp.quad(lambda y: mp.exp(-(2-2*a)*y)*(1+y), [20*mp.log(10), 25*mp.log(10), mp.inf]); ok('Section 12.8: the integral over (0,1e-20), rho = %s' % rho, T < 1e-28, mp.nstr(T, 3))
# the inequalities of Lemma 2.5 (weight g) and Lemma 10.1 for f_L and random step functions
M = json.load(open(here+'/../model/model_28.00.json')); cS = np.array([float(x) for x in M['f_cheb']]); al = 16/3/(-11+1201**.5)
def mk(p0=lambda q: 0*q, p1=lambda q: 0*q):
    S = lambda q: C.chebval(2*q-1, cS); G = lambda q: q*S(q)+p0(q); dG = lambda q: S(q)+2*q*C.chebval(2*q-1, C.chebder(cS))+p1(q); return (lambda s: np.sign(s)*(-1+G(np.abs(s)**al))), (lambda s: al*np.abs(s)**(al-1)*dG(np.abs(s)**al))
f, df = mk(); NY = 60000; yy = -1+(np.arange(NY)+.5)*2/NY; dy = 2/NY; tab = np.linspace(0, 1, 20001)
def inv(f, y):
    q = np.interp(y, np.concatenate([[-1.], f(tab[1:]**(1/al))]), tab); F = lambda q: f(q**(1/al))
    for _ in range(4): a, b = np.maximum(q-1e-6, 1e-12), np.minimum(q+1e-6, 1); q = np.clip(q-(F(np.maximum(q, 1e-300))-y)*(b-a)/(F(b)-F(a)), 1e-14, 1)
    return q**(1/al)
def L(f, df, phi):
    a = float(f(np.array([1.]))[0]); s, t = inv(f, np.minimum(yy, a-1e-15)), -inv(f, np.minimum(-yy, a-1e-15)); return np.where(yy < a, phi(s)/df(s), 0)+np.where(yy > -a, phi(t)/df(t), 0)
x_ = np.concatenate([[1e-14], np.geomspace(1e-13, 1e-3, 3000), np.linspace(1e-3, 1, 60000)[1:]]); gx = 1/df(x_); eta = 1e-4; Lam = gx.max()+1/df(eta); B = np.abs(np.gradient(gx, x_))[x_ >= 1.001*eta].max()
Vpm = lambda phi: sum(np.abs(np.diff(z)).sum()+abs(z[-1]) for z in (phi(x_)*gx, phi(-x_)*gx)); worst = [0, 0]
for _ in range(40):
    K = rng.integers(2, 60); br = np.sort(rng.uniform(-1, 1, K)); vals = rng.standard_normal(K+1)*rng.exponential(1, K+1); phi = lambda s: vals[np.searchsorted(br, s)]; V = np.abs(np.diff(vals)).sum()+abs(vals[0])+abs(vals[-1]); n1 = np.abs(phi(yy)).sum()*dy; a = rng.uniform(-1, 1, 3)*1e-2
    fh, dfh = mk(lambda q: a[0]*q*(1-q)+a[1]*np.sin(3*q)*q+a[2]*q**2/3, lambda q: a[0]*(1-2*q)+a[1]*(3*q*np.cos(3*q)+np.sin(3*q))+a[2]*2*q/3); e0 = np.abs(fh(x_)-f(x_)).max()
    worst[0] = max(worst[0], Vpm(phi)/(Lam*V+B*n1)); worst[1] = max(worst[1], np.abs(L(f, df, phi)-L(fh, dfh, phi)).sum()*dy/(e0*Vpm(phi)+(np.abs(dfh(yy)/df(yy)-1)*np.abs(phi(yy))).sum()*dy))
ok('Lemma 2.5 with the weight g: largest quotient of the two sides', worst[0] < 1, '%.3f' % worst[0]); ok('Lemma 10.1: largest quotient of the two sides', worst[1] < 1, '%.3f' % worst[1])
# Lemma 7.3 (Rokhlin's formula) for f_L with the computed density
W = np.fromfile(here+'/../runs/rho28/w_1048576.bin'); N = len(W)-1; W /= W.sum()*2/N; hh = lambda x: np.interp(x, np.linspace(-1, 1, N+1), W); q, wq = np.polynomial.legendre.leggauss(6)
def quad(F, a, b, m): c = np.linspace(a, b, m+1); X = ((c[1:]+c[:-1])/2)[:, None]+(b-a)/m/2*q; return (F(X)*hh(X)*wq).sum()*(b-a)/m/2
E = np.concatenate([[0], 2.**-np.arange(50, 4, -1)]); I = lambda F: 2*(sum(quad(F, a, b, 40) for a, b in zip(E[:-1], E[1:]))+quad(F, 1/32, .5, 20000)+sum(quad(F, 1-2.**-j, 1-2.**-(j+1), 2000) for j in range(1, 40)))
A, J = I(lambda x: np.log(df(x))), I(lambda x: np.log(df(x)*hh(f(x))/hh(x))); ok('Lemma 7.3: int log J = int log f\' for f_L', abs(A-J) < 1e-8, '%.9f %.9f' % (A, J))
print('all tests passed' if not bad else 'FAILED: %s' % bad)
