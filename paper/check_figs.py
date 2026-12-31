"""Checks the points and curves that are plotted in the figures of the paper: python3 check_figs.py
make_figs.py is run with its output function replaced, so that the plotted coordinates are collected and no file is written.  They are then
compared with the tables of the paper and with independent evaluations: ordinary Clenshaw recurrence for the maps, bisection for the inverse
branches, direct summation over preimages for L^k phi, the equation v = L(v + X h) for the functions v_X and v_Y, a simple quadrature for the
covariance matrix, and a Runge-Kutta integration of the Lorenz equations for the crossings of the plane z = 27.  About one minute."""
import json, os, pathlib, re
from math import gamma
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent; TOP = HERE.parent
if not (HERE/'lorenz_certified.tex').exists(): raise SystemExit('This program needs the LaTeX source of the paper, lorenz_certified.tex, in this folder.')
src = open(HERE/'make_figs.py').read(); REC = {}; bad = []
hook = '''def out(fig, name, **k):
    ax = fig.axes[0]; REC[name] = dict(lines=[np.array(l.get_xydata()) for l in ax.lines], stairs=[p.get_data() for p in ax.patches if hasattr(p, 'get_data')]); plt.close(fig); done.append(name)

'''
a = src.index('def out(fig, name, **k):'); b = src.index('# ---- the model f_L'); exec(compile(src[:a] + hook + src[b:], 'make_figs', 'exec'), {'__file__': str(HERE/'make_figs.py'), '__name__': 'check', 'REC': REC})
def ok(name, c):
    print('ok ' if c else 'BAD', name)
    if not c: bad.append(name)
val = lambda s: float(re.sub(r'\\cdot ?10\^\{(-?\d+)\}', r'e\1', s.replace('$', '')).replace(' ', '')); read = lambda f: re.sub(r'\s+', ' ', open(HERE/f).read()); tex = read('lorenz_certified.tex')

# the map, the roof and the integral of z, evaluated independently
mod = json.load(open(TOP/'model/model_28.00.json')); cf, cr, cz = [np.array([float(v) for v in mod[k + '_cheb']]) for k in 'frZ']; lu = (-11 + 1201 ** .5) / 2; al = 8 / (3 * lu)
def cl(c, t):
    b1 = b2 = 0 * t
    for ck in c[:0:-1]: b1, b2 = ck + 2 * t * b1 - b2, b1
    return c[0] + t * b1 - b2
f = lambda s: -1 + s ** al * cl(cf, 2 * s ** al - 1); rL = lambda s: -np.log(s) / lu + cl(cr, 2 * s ** al - 1); ZL = lambda s: cl(cz, 2 * s ** al - 1); f1 = f(np.array(1.0))
def df(s, h=1e-5): e = np.exp(h); t = np.minimum(s * e, 1.0); return (f(t) - f(s / e)) / (t - s / e)
def inv(y):
    lo = np.full_like(y, -160.0); hi = np.zeros_like(y)
    for _ in range(80): m = (lo + hi) / 2; u = f(np.exp(m)) < y; lo = np.where(u, m, lo); hi = np.where(u, hi, m)
    return np.exp((lo + hi) / 2)
def transfer(phi, y):
    o = np.zeros_like(y); m = y < f1; s = inv(y[m]); o[m] += phi(s) / df(s); m = -y < f1; s = inv(-y[m]); o[m] += phi(-s) / df(s); return o

# Figures 7.1 and 7.2
T = np.array([list(map(float, m)) for m in re.findall(r'(\d+) & (0\.\d{6}) & (0\.\d{6}) & (0\.\d{6}) & (\d+\.\d{4}) & \d+ \\\\', tex)]); L = REC['constants_a']['lines']
ok('7.1(a) against Table 7.1', len(T) == 12 and np.allclose(L[0][:, 1], T[:, 3], atol=1.1e-6) and np.allclose(L[1][:, 1], T[:, 1], atol=1.1e-6))
T = {int(k): val(v) for k, v in re.findall(r'(\d\d) & (\$[^$]*\$|1)', re.search(r'\\label\{tab:decay\}.*?\\end\{tabular\}', tex)[0])}; C = {int(x): y for x, y in REC['constants_b']['lines'][0]}
ok('7.1(b) against Table 7.2', len(T) == 17 and all(0 <= T[k] - C[k] <= 1.1e-3 * T[k] for k in T))
d = REC['density']['lines'][0]; W = lambda x: np.interp(x, d[:, 0], d[:, 1]); y = np.linspace(-.985, .985, 41); r = np.abs(transfer(W, y) - W(y)).max()
ok('7.2: integral %.7f, maximum %.7f, |Lw - w| <= %.1e' % (np.trapezoid(d[:, 1], d[:, 0]), d[:, 1].max(), r), abs(np.trapezoid(d[:, 1], d[:, 0]) - 1) < 1e-7 and abs(d[:, 1].max() - 1.1656845) < 1e-6 and r < 2e-6)

# Figure 8.1
push = lambda phi, k, y: phi(y) if k == 0 else transfer(lambda x: push(phi, k - 1, x), y); yy = (np.arange(4000) + .5) / 2000 - 1; e = 0
for nm, phi in (('mix_a', lambda x: np.abs(x) - .5), ('mix_b', lambda x: (x > 0) - .5)): e = max([e] + [abs(np.abs(push(phi, k, yy)).mean() * 2 / REC[nm]['lines'][1][k, 1] - 1) for k in (1, 2, 4, 7, 9)])
ok('8.1: actual norms against summation over preimages, relative difference <= %.1e' % e, e < 2e-3)
DC = np.loadtxt(TOP/'runs/rho28/decay_16384.txt'); Ck = {int(r[0]): r[1] for r in DC}; Ek = {int(r[0]): r[2] for r in DC}; Ck[0] = Ek[0] = 1.0; Ly = np.loadtxt(TOP/'runs/rho28/ly_12_1e-4.txt'); Lam = np.r_[1, Ly[:, 1]]; B = np.r_[0, Ly[:, 2]]; dc = 2 / 2 ** 14
aa = lambda j: Lam[j % 12] * Lam[12] ** (j // 12); bb = lambda j: B[j % 12] + Lam[j % 12] * B[12] * (1 - Lam[12] ** (j // 12)) / (1 - Lam[12])
th = lambda l: dc / 2 * (bb(l) + sum(Ck[l - 1 - i] * bb(i) for i in range(l))); ka = lambda l: Ek[l] + dc / 2 * (aa(l) + sum(Ck[l - 1 - i] * aa(i) for i in range(l))); e = 0
for nm, x0, y0 in (('mix_a', .5, 3.0), ('mix_b', 1.0, 2.0)):
    for k in range(len(REC[nm]['lines'][0])):
        j, l = divmod(k, 36)
        if l == 0 and j: x0, y0 = th(36) * x0 + ka(36) * y0, bb(36) * x0 + aa(36) * y0
        e = max(e, abs((min(x0, th(l) * x0 + ka(l) * y0) if l else x0) / REC[nm]['lines'][0][k, 1] - 1))
ok('8.1: bounds against the definitions, relative difference <= %.1e' % e, e < 1e-9)

# Figures 8.2 and 8.3
lg = lambda L: {int(round(np.log2(x))): y for x, y in L}; bnd, act = map(lg, REC['mesh_a']['lines'][2:4]); hw, mid = map(lg, REC['mesh_b']['lines'][1:3]); T = {int(l): [val(q) for q in r.split('&')] for l, r in re.findall(r'\$2\^\{(\d+)\}\$ & (.*?)\\\\', read('tab_mesh.tex'))}
ok('8.2 against Table 8.1', len(T) == 6 and all(abs(bnd[l] / T[l][2] - 1) < 6e-3 and abs(act[l] / T[l][3] - 1) < 8e-2 and abs(hw[l] / T[l][4] - 1) < 6e-3 for l in T) and all(act[l] < bnd[l] and mid[l] < hw[l] for l in bnd))
T = [list(map(float, r)) for r in re.findall(r'\$(2[78][.\d]*)\$ & \$\[([\d.]+),\\ ([\d.]+)\]\$ & \$([\d.]+)\\pm([\d.]+)\$ & \$\[([\d.]+),\\ ([\d.]+)\]\$ & \$([\d.]+)\\pm([\d.]+)\$', read('tab_five.tex'))]; p, q = REC['five_a']['lines'][1], REC['five_b']['lines'][1]
ok('8.3 against Table 8.3', len(T) == 5 and all(p[i, 0] == r[0] and abs(p[i, 1] - 1e6 * (r[3] - (r[1] + r[2]) / 2)) < .55 and abs(q[i, 1] - 1e5 * (r[7] - (r[5] + r[6]) / 2)) < .55 for i, r in enumerate(T)))

# Figures 8.4 and 8.5
X = lambda s: np.log(df(s)) - .90563255 * rL(s); Y = lambda s: ZL(s) - 23.5498964 * rL(s); vX, vY = REC['resolvent_a']['lines'][1], REC['resolvent_b']['lines'][1]
for nm, v, F in (('8.4(a)', vX, X), ('8.4(b)', vY, Y)):
    r = np.abs(transfer(lambda x: np.interp(x, v[:, 0], v[:, 1]) + F(np.abs(x)) * W(x), y) - np.interp(y, v[:, 0], v[:, 1])).max(); ok('%s: |v - L(v + Xh)| <= %.1e' % (nm, r), r < 2e-5 and abs(np.trapezoid(v[:, 1], v[:, 0])) < 1e-6)
q = np.linspace(-60, 0, 600001); s = np.exp(q); w = np.full_like(q, q[1] - q[0]); w[0] *= .5; w[-1] *= .5; I = lambda F: 2 * (F * s * w).sum(); h = W(s); a, b = np.interp(s, vX[:, 0], vX[:, 1]), np.interp(s, vY[:, 0], vY[:, 1]); x_, y_ = X(s), Y(s); rb = I(rL(s) * h)
S = (I(x_ ** 2 * h) + 2 * I(x_ * a)) / rb, (I(x_ * y_ * h) + I(x_ * b) + I(y_ * a)) / rb, (I(y_ ** 2 * h) + 2 * I(y_ * b)) / rb
ok('covariance matrix by a simple quadrature: %.5f %.5f %.4f, correlation %.4f' % (*S, S[1] / np.sqrt(S[0] * S[2])), .02126 <= S[0] <= .02130 and -.12636 <= S[1] <= -.12628 and .7524 <= S[2] <= .7527)
n = len(np.load(TOP/'simulations/sim_28.npy'))
for nm, mu, s2, chi in (('clt_a', .90563255, S[0] / 15000, 44), ('clt_b', 23.5498964, S[2] / 15000, 34)):
    st = REC[nm]['stairs'][0]; e = np.asarray(st.edges); c = (e[1:] + e[:-1]) / 2; cnt = np.asarray(st.values) * np.diff(e) * n; g = lambda t: np.exp(-(t - mu) ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2); ex = g(c) * np.diff(e) * n; m = ex > 20; x2 = ((cnt - ex)[m] ** 2 / ex[m]).sum(); cv = REC[nm]['lines'][0]
    ok('8.5 %s: area %.4f, Pearson statistic %.1f for %d classes' % (nm, cnt.sum() / n, x2, m.sum()), abs(cnt.sum() / n - 1) < 1e-3 and np.abs(cv[:, 1] / g(cv[:, 0]) - 1).max() < 5e-3 and round(x2) == chi and m.sum() == 44)

# Figure 9.1
xs, wx = np.polynomial.legendre.leggauss(20)
for i, k in enumerate((2, 3, 4)):
    c = gamma(k + 1.5) / (gamma(.5) * gamma(k + 1)); H = lambda x: np.array([(c * (1 - ((v + 1) / 2 * (xs + 1) - 1) ** 2) ** k * wx).sum() * (v + 1) / 2 for v in x]); cv = REC['tests_a']['lines'][1 + i][1:]; ok('9.1(a), beta = %d: H(f(x)) = 2H(x) - 1' % k, np.abs(H(cv[:, 1]) - 2 * H(cv[:, 0]) + 1).max() < 1e-9)
T = re.sub(r'\\\\(\[2pt\])?', '\n', read('tab_tests.tex')); T = [[val(q) for q in l.split('&')[-2:]] for l in T.split('\n') if re.search(r'2\^\{\d+\}', l)]; P = [REC['tests_b']['lines'][j] for j in range(6)]
ok('9.1(b) against Table 9.1', len(T) == 9 and all(abs(P[2 * i][2 * j, 1] / T[3 * i + j][0] - 1) < .08 and abs(P[2 * i + 1][2 * j, 1] / T[3 * i + j][1] - 1) < .08 for i in range(3) for j in range(3)))

# Figures 11.1, 11.2 and 11.3
D = np.load(TOP/'lorenz_numerics/section.npz'); cr_ = D['cross']; rhs = lambda u: np.array([10 * (u[1] - u[0]), 28 * u[0] - u[1] - u[0] * u[2], u[0] * u[1] - 8 / 3 * u[2]])
def step(u, h): k1 = rhs(u); k2 = rhs(u + h / 2 * k1); k3 = rhs(u + h / 2 * k2); k4 = rhs(u + h * k3); return u + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
def crossing(u, h=1e-3):
    v = step(u, h)
    while True:
        w_ = step(v, h)
        if v[2] > 27 >= w_[2]:
            lo, hi = 0., h
            for _ in range(50): m = (lo + hi) / 2; lo, hi = (m, hi) if step(v, m)[2] > 27 else (lo, m)
            return step(v, hi)
        v = w_
e = max(np.abs(crossing(np.r_[cr_[i], 27.])[:2] - cr_[i + 1]).max() for i in (0, 777, 5000, 12345, 19990)); ok('11.1: the plotted points are consecutive crossings, error %.1e' % e, e < 1e-5)
lam, V = np.linalg.eig(np.array([[-10, 10, 0], [28, -1, 0], [0, 0, -8 / 3]])); u = np.real(V[:, np.argmax(np.real(lam))]); E = crossing(1e-7 * u * np.sign(u[0]))[:2]; ok('11.1: E = (%.6f, %.6f)' % tuple(E), np.abs(np.abs(REC['section']['lines'][-1][0]) - np.abs(E)).max() < 2e-5)
Q = np.loadtxt(TOP/'lorenz_numerics/quot_data.txt'); O = np.loadtxt(TOP/'model/oos.txt'); m = REC['model_a']['lines']; ok('11.2(a) against an independent evaluation', np.abs(m[1][5:, 1] - f(m[1][5:, 0])).max() < 1e-13 and np.allclose(m[2], -m[1]))
r = REC['fit_a']['lines']; p = r[2][np.isfinite(r[2][:, 1])]; j = [int(np.argmin(np.abs(p[:, 0] - x))) for x in O[:, 0]]          # the line through the 400 other points is interrupted
ok('11.2(b): 1401 and %d deviations, largest %.2f' % (len(set(j)), np.abs(r[1][:, 1]).max()), len(r[1]) == 1401 and len(set(j)) == 400 and np.array_equal(p[j, 0], O[:, 0]) and np.abs(r[1][:, 1] - 1e7 * (f(Q[:, 0]) - Q[:, 1])).max() < 1e-6 and np.abs(p[j, 1] - 1e7 * (f(O[:, 0]) - O[:, 1])).max() < 1e-6)
for nm, F, c, dev in (('roof_a', rL, 2, 5.11e-7), ('roof_b', ZL, 3, 4.62e-6)):
    r = REC[nm]['lines']; i = [int(np.argmin(np.abs(Q[:, 0] - x))) for x in r[1][:, 0]]; ok('11.3 %s: 1401 computed values, distance from the curve <= %.1e' % (nm, np.abs(F(r[1][:, 0]) - r[1][:, 1]).max()), len(set(i)) == 1401 and np.allclose(Q[i, c], r[1][:, 1]) and np.abs(F(r[1][:, 0]) - r[1][:, 1]).max() < dev and np.abs(F(r[0][:, 0]) - r[0][:, 1]).max() < 1e-12)
print('BAD:', len(bad))
