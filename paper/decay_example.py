"""Certified bounds for ||L^k phi||_1 and the actual norms (floating point) for two functions of zero mean, f = f_L.  Writes ../runs/rho28/decay_example.json"""
import json, os, pathlib, numpy as np
os.chdir(pathlib.Path(__file__).resolve().parent); num = lambda s: float(str(s).strip('[]').split(',')[-1])
c = json.load(open('../runs/rho28/certified_16384_1048576.json')); th, ka, n = c['theta_new'], c['kappa_new'], c['n2']; an, bn = num(c['an']), num(c['bn']); assert c['n'] == n
C = np.array([float(v) for v in json.load(open('../model/model_28.00.json'))['f_cheb']]); lu = (-11 + 1201 ** .5) / 2; al = 8 / (3 * lu); ch = np.polynomial.chebyshev
S = lambda u: ch.chebval(2 * u - 1, C); dS = lambda u: ch.chebval(2 * u - 1, ch.chebder(C)); N = 2 ** 18; y = np.linspace(-1, 1, N + 1); f1 = S(1.0) - 1
u = np.clip((y + 1) / 1.6, 1e-300, 1)                       # u with u S(2u-1) = y+1 for y < f(1)
for _ in range(60): u = np.clip(u - (u * S(u) - y - 1) / (S(u) + 2 * u * dS(u)), 0, 1)
p = np.where(y < f1, u ** (1 / al), 1.0); p[0] = 0; m = -p[::-1]                                # preimages under the right and the left branch
out = {}
for nm, phi, l1, V in (('abs', lambda x: (np.sign(x) * x * x / 2 + .5) - (x + 1) / 2, .5, 3.0), ('step', lambda x: np.maximum(x, 0) - (x + 1) / 2, 1.0, 2.0)):   # primitives of |x|-1/2 and of 1_[0,1]-1/2
    F = phi(y); act, cert, x0, y0 = [], [], l1, V
    for k in range(91):
        j, l = divmod(k, n)
        if l == 0 and j: x0, y0 = th[n] * x0 + ka[n] * y0, bn * x0 + an * y0
        act.append(float(np.abs(np.diff(F)).sum())); cert.append(min(x0, th[l] * x0 + ka[l] * y0) if l else x0); F = np.interp(m, y, F) + np.interp(p, y, F) - np.interp(0, y, F) - F[0]
    out[nm] = dict(actual=act, certified=cert); print(nm, [(k, '%.2e' % act[k], '%.2e' % cert[k]) for k in (0, 5, 10, 20, 30, 36, 60, 90)])
json.dump(out, open('../runs/rho28/decay_example.json', 'w'))
