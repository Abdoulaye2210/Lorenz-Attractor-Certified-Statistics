"""Figures of the paper, drawn from the data of the supplement (style and colours: plotstyle.py).  One file for every panel, with its legend
above the frame and short notes with arrows inside the frame, written to figs/.  Needs numpy, scipy, matplotlib and a LaTeX installation.
Blue: certified quantities and the explicit map; orange: actual errors and values, the Lorenz flow and its simulations; red and purple: special
curves; gray: reference lines.  The pale band behind a line is a line of slope -2 or the data to which a function was fitted.  There are no symbols
on the curves: a curve joins the computed values.  Every arrow ends on the curve that it names and has the colour of that curve.
In every panel the curves come first, in a fixed order; check_figs.py relies on it.
usage: python3 make_figs.py          python3 make_figs.py --test   also reports notes that touch a curve or another text, and measures all arrows"""
import json, os, pathlib, sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); TOP = HERE.parent
from plotstyle import *
os.chdir(HERE); os.makedirs('figs', exist_ok=True); done = []


def out(fig, name, **k):
    if '--test' in sys.argv: inspect(fig, name)
    if k: fig.savefig('figs/%s.pdf' % name, **k)
    else: save(fig, 'figs/%s.pdf' % name)
    plt.close(fig); done.append(name)


# ---- the model f_L, r_L, Z_L
C = {k: np.array([float(v) for v in json.load(open(TOP/'model/model.json'))[k + '_cheb']]) for k in 'frZ'}
lu = (-11 + 1201 ** .5) / 2; al = 8 / (3 * lu); ch = np.polynomial.chebyshev.chebval
fL = lambda s: -1 + s ** al * ch(2 * s ** al - 1, C['f'])
rL = lambda s: -np.log(s) / lu + ch(2 * s ** al - 1, C['r'])
ZL = lambda s: ch(2 * s ** al - 1, C['Z'])

# ---- Figure 7.1: Lasota-Yorke constants and decay of the coarse operator
LY = np.loadtxt(TOP/'runs/rho28/ly_12_1e-4.txt'); DC = np.loadtxt(TOP/'runs/rho28/decay_16384.txt'); m = DC[:, 0] > 0
fig, ax = panel(); a, = ax.plot(LY[:, 0], LY[:, 1], **main()); b, = ax.plot(LY[:, 0], LY[:, 3], **main(ORANGE)); ax.set_xlim(0, 13); ax.set_ylim(0.4, 1.1)
ticks(ax.xaxis, [0, 2, 4, 6, 8, 10, 12], '%d', 1); ticks(ax.yaxis, [0.4, 0.6, 0.8, 1.0], '%.1f', 0.05); ax.set_xlabel('$p$'); ax.set_ylabel(r'$\Lambda_p,\ \max\nolimits_J\,\sup\nolimits_J\,g_p$')
text(ax, r'$\Lambda_{12}\le0.571673$', (0.730, 0.600), c=BLUE); more(ax, 11.9, (11.9 / 13, 0.555), a); note(ax, 'largest value\nof $g_p$', 6.6, (0.25, 0.25), b)
legend(ax, [line(r'constant $\Lambda_p$'), line(r'$\max\nolimits_J\,\sup\nolimits_J\,g_p$', ORANGE)]); out(fig, 'constants_a')
fig, ax = panel(); a, = ax.semilogy(DC[m, 0], DC[m, 1], **main()); b, = ax.semilogy(DC[m, 0], DC[m, 2], **main(ORANGE)); ax.set_xlim(-2, 93); ax.set_ylim(1e-11, 1e1)
ticks(ax.xaxis, [0, 20, 40, 60, 80], '%d', 5); logticks(ax.yaxis, [-10, -8, -6, -4, -2, 0], minor=False); ax.set_xlabel('$k$'); ax.set_ylabel('$C_k,\\ E_k$')
note(ax, '$C_k$', 48, (0.70, 0.77), a); note(ax, '$E_k$', 30, (0.16, 0.50), b); note(ax, 'allowance for the error\nin the matrix entries', 60, (0.61, 0.090), b)
legend(ax, [line('bound $C_k$'), line('bound $E_k$', ORANGE)]); out(fig, 'constants_b')

# ---- Figure 7.2: the piecewise linear density, every 64th node
W = np.fromfile(TOP/'runs/rho28/w_1048576.bin', dtype=np.float64); N = len(W) - 1; W = W / (2.0 / N * W.sum()); x = np.linspace(-1, 1, N + 1)
fig, ax = panel(w=4.7, h=2.80); l, = ax.plot(x[::64], W[::64], **main(BLUE, 1.8)); ax.fill_between(x[::2048], W[::2048], facecolor=tint(BLUE, 0.16), edgecolor='none', zorder=0); ax.set_xlim(-1, 1); ax.set_ylim(0, 1.44)
ticks(ax.xaxis, [-1, -0.5, 0, 0.5, 1], '%.1f', 0.1); ticks(ax.yaxis, [0, 0.4, 0.8, 1.2], '%.1f', 0.1); ax.set_xlabel('$s$'); ax.set_ylabel('$w(s)$')
note(ax, 'maximum $w(0)=1.16568$', 0.0, (0.5, 0.940), l); note(ax, 'distance to the true\ndensity in $L^1$: at\nmost $2.65\\cdot10^{-9}$', -0.40, (0.175, 0.755), l)
note(ax, '$w(1)=0$', 0.975, (0.890, 0.29), l); text(ax, 'area $1$', (0.5, 0.30), c=BLUE)
legend(ax, [line('approximation $w$ of the invariant density, $2^{20}$ cells', lw=1.8)]); out(fig, 'density')

# ---- Figure 11.1: the plane z = 27
D = np.load(TOP/'lorenz_numerics/section.npz'); e = float(D['SE']) * D['dT']; c = D['cross']; s = D['s']; fig, ax = panel(w=4.6, h=4.4, left=0.60, right=0.14, bottom=0.47, rows=2); pale = mix(TEAL, '#FFFFFF', 0.72)
X, = ax.plot(c[:, 0], c[:, 1], ls='', marker='o', ms=2.2, mfc=BLUE, mec='none', zorder=2.5)          # the crossings are so close together that they form two arcs
L = [ax.plot(D['leaf%d' % i][:, 0], D['leaf%d' % i][:, 1], **(main(RED, 1.7, 2) if abs(s[i]) < 1e-9 else refer('-', 1.0, pale)))[0] for i in range(len(s))]
T, = ax.plot([-e[0], e[0]], [-e[1], e[1]], color=PURPLE, lw=1.7, zorder=3, solid_capstyle='butt')
ax.set_xlim(-14.5, 14.5); ax.set_ylim(-13.5, 13.5); ticks(ax.xaxis, [-10, -5, 0, 5, 10], '%d', 1); ticks(ax.yaxis, [-10, -5, 0, 5, 10], '%d', 1); ax.set_xlabel('$x$'); ax.set_ylabel('$y$')
leaf = lambda v: L[int(np.argmin(np.abs(s - v)))]; SECTION(ax, X, leaf(0.0), leaf(0.4), T, 'curve $\\Gamma$', '$E$', '$T$')
legend(ax, [line('crossings of $z=27$', lw=2.2), line('stable leaves', pale, lw=1.2)], [line('curve $\\Gamma$', RED), line('transversal $T$ from $E$ to $-E$', PURPLE)])
with plt.rc_context({'text.usetex': True, 'text.latex.preamble': ''}): out(fig, 'section', backend='pdf')          # too many dots for the pgf backend

# ---- Figure 11.2: the map, and its deviation from the computed quotient map
Q = np.loadtxt(TOP/'lorenz_numerics/quot_data.txt'); O = np.loadtxt(TOP/'model/oos.txt'); g = np.r_[0, np.geomspace(1e-14, 1e-3, 300), np.linspace(1e-3, 1, 1200)[1:]]; fg = np.r_[-1, fL(g[1:])]
fig, ax = panel(w=3.3, h=2.62); d, = ax.plot([-1, 1], [-1, 1], **refer()); r, = ax.plot(g, fg, **main()); l, = ax.plot(-g, -fg, **main()); ax.set_xlim(-1, 1); ax.set_ylim(-1, 1)
ticks(ax.xaxis, [-1, -0.5, 0, 0.5, 1], '%.1f', 0.1); ticks(ax.yaxis, [-1, -0.5, 0, 0.5, 1], '%.1f', 0.1); ax.set_xlabel('$s$'); ax.set_ylabel('$f_L(s)$'); MAP(ax, l, r, d)
legend(ax, [line('map $f_L$'), dash('diagonal')]); out(fig, 'model_a')
fig, ax = panel(w=5.7, h=2.50); v = 1e7 * (fL(Q[:, 0]) - Q[:, 1]); ax.plot([-1, 2], [0, 0], **refer('-', 0.8, z=1.0)); b, = ax.plot(Q[:, 0], v, **back(BLUE, 4.6)); o, = ax.plot(*pieces(O[:, 0], 1e7 * (fL(O[:, 0]) - O[:, 1]), 0.007, Q[:, 0], v), **main(BLUE, 1.5))
ax.set_xlim(-0.01, 1.01); ax.set_ylim(-4, 4); ticks(ax.xaxis, [0, 0.2, 0.4, 0.6, 0.8, 1], '%.1f', 0.05); ticks(ax.yaxis, [-4, -2, 0, 2, 4], '%d', 0.5); ax.set_xlabel('$s$'); ax.set_ylabel(r'$10^{7}\,(f_L(s)-f(s))$'); FIT(ax, b, o)
legend(ax, [wide('$1401$ points used in the fit'), line('$400$ other points', lw=1.5)]); out(fig, 'fit_a')

# ---- Figure 11.3: the roof and the integral of z, with the 1401 computed values
s = Q[:, 0]; g = np.geomspace(1e-10, 1, 400)
for n, F, c, lim, tk, mi, lab, l1, l2 in (('roof_a', rL, 2, (0.4, 2.9), [0.4, 0.8, 1.2, 1.6, 2.0, 2.4, 2.8], 0.1, '$r_L(s)$ (time units)', '$r_L$', '$r$'), ('roof_b', ZL, 3, (16, 23), [16, 18, 20, 22], 0.5, '$Z_L(s)$', '$Z_L$', r'$\widehat Z$')):
    fig, ax = panel(); l, = ax.semilogx(g, F(g), **main()); ax.semilogx(s, Q[:, c], **back(ORANGE)); ax.set_xlim(3e-11, 3.5); ax.set_ylim(*lim)
    logticks(ax.xaxis, [-10, -8, -6, -4, -2, 0], minor=False); ticks(ax.yaxis, tk, '%.1f' if c == 2 else '%d', mi); ax.set_xlabel('$s$'); ax.set_ylabel(lab)
    if c == 2: note(ax, 'grows like\n$-\\lambda_u^{-1}\\log s$', 3e-5, (0.75, 0.77), l); note(ax, 'fitted\nfunction $r_L$', 1.5e-7, (0.21, 0.31), l)
    else: note(ax, 'bounded near $s=0$', 2.4e-8, (0.305, 0.62), l); note(ax, 'fitted\nfunction $Z_L$', 1.6e-2, (0.46, 0.25), l)
    legend(ax, [line(l1), wide('computed values of ' + l2, ORANGE)]); out(fig, n)

# ---- Figure 8.1: certified bounds and actual norms of L^k phi
Y = json.load(open(TOP/'runs/rho28/decay_example.json'))
for nm, k in (('mix_a', 'abs'), ('mix_b', 'step')):
    fig, ax = panel(); b, a = Y[k]['certified'][:46], Y[k]['actual'][:46]; B, = ax.semilogy(range(46), b, **main()); A, = ax.semilogy(range(46), a, **main(ORANGE)); ax.set_xlim(-1.5, 46.5); ax.set_ylim(1e-10, 3e1)
    ticks(ax.xaxis, [0, 10, 20, 30, 40], '%d', 2); logticks(ax.yaxis, [-10, -8, -6, -4, -2, 0], minor=False); ax.set_xlabel('$k$'); ax.set_ylabel(r'$\|\mathcal{L}^k\varphi\|_1$'); note(ax, 'certified bound', 37, (0.72, 0.94), B)
    if nm == 'mix_a': note(ax, 'large drop: the\norbit of $1$ comes\nclose to $0$', (26, a[26]), (0.265, 0.375), A)
    else: note(ax, 'actual value', 31, (0.34, 0.38), A)
    legend(ax, [line('certified bound'), line('actual value', ORANGE)]); out(fig, nm)

# ---- Figures 8.2 to 8.5: dependence on N, five Rayleigh numbers, the functions v_X and v_Y, histograms
num = lambda t, i: float(str(t).strip('[]').split(',')[i])
E = json.load(open(TOP/'runs/mesh_errors.json')); ref = 0.90563255540757; T = []
for l in range(12, 23):
    c = json.load(open(TOP/('runs/rho28/certified_16384_%d.json' % 2 ** l))); a, b = num(c['lam1'][0], 0), num(c['lam1'][1], -1); T.append((2 ** l, num(c['eps'], -1), E[str(2 ** l)], (b - a) / 2, abs((a + b) / 2 - ref)))
T = np.array(T)
def loglog(ax, ex, ey, xl, yl): ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(*xl); ax.set_ylim(*yl); logticks(ax.xaxis, ex); logticks(ax.yaxis, ey, minor=False)
n = np.array([2.0 ** 11.6, 2.0 ** 22.4])
for nm, i, j, yl, ey, lab in (('mesh_a', 1, 2, (1e-14, 1e-1), [-14, -12, -10, -8, -6, -4, -2], 'error of the density'), ('mesh_b', 3, 4, (1e-13, 1e-1), [-12, -10, -8, -6, -4, -2], r'error of $\Lambda_L$')):
    fig, ax = panel(rows=2); loglog(ax, [4, 5, 6], ey, (2e3, 9e6), yl)
    for k, h in ((i, BLUE), (j, ORANGE))[:2 if nm == 'mesh_a' else 1]: ax.plot(n, T[5, k] * (n / T[5, 0]) ** -2, **back(h))
    B, = ax.plot(T[:, 0], T[:, i], **main()); A, = ax.plot(T[:, 0], T[:, j], **main(ORANGE)); ax.set_xlabel('$N$'); ax.set_ylabel(lab); slope = lambda k, x: T[5, k] * (x / T[5, 0]) ** -2
    q = 2.0 ** 17.4; triangle(ax, (q, slope(i, q) * 90), 2.0 ** 20.2, -2.0, '$1$', '$2$', below=False, c=BLUE)
    if nm == 'mesh_a':
        x = 2.0 ** 14.8; ax.annotate('', xy=(x, slope(i, x)), xytext=(x, slope(j, x)), zorder=8, arrowprops=dict(arrowstyle='<|-|>,head_length=0.46,head_width=0.19', mutation_scale=11.0, lw=1.0, color=INK, shrinkA=1.0, shrinkB=1.0, joinstyle='miter'))
        x = 2.0 ** 18.25; y = (slope(i, x) * slope(j, x)) ** 0.5; p, z = ax.transData.transform([(x, y), (4 * x, y / 16)]); text(ax, 'factor $149$ to $225$', (x, y), tc=ax.transData, rotation=float(np.degrees(np.arctan2(*(z - p)[::-1]))), rotation_mode='anchor')
        note(ax, 'certified bound', 2.0 ** 13.4, (0.42, 0.91), B); note(ax, 'actual error', 2.0 ** 15.2, (0.22, 0.19), A)
        legend(ax, [line('certified bound'), line('actual error', ORANGE)], [wide('lines of slope $-2$', [BLUE, ORANGE])])
    else:
        note(ax, 'half width of the enclosure', 2.0 ** 13.4, (0.54, 0.93), B); note(ax, 'error of the midpoint', 2.0 ** 16, (0.37, 0.24), A)
        legend(ax, [line('half width of the enclosure')], [line('error of the midpoint', ORANGE), wide('slope $-2$')])
    out(fig, nm)
F = json.load(open(TOP/'runs/five.json')); rh = np.array([float(r) for r in F])
for nm, k, q, sc, lim, tk, mi, lab in (('five_a', 'lam', 0, 1e6, (-20, 20), [-20, -10, 0, 10, 20], 2, r'$10^{6}\times$ difference'), ('five_b', 'nu', 1, 1e5, (-12, 12), [-10, -5, 0, 5, 10], 1, r'$10^{5}\times$ difference')):
    fig, ax = panel(); d = np.array([F[r]['sim'][q] - sum(F[r][k]) / 2 for r in F]) * sc; e = np.array([F[r]['se'][q] for r in F]) * sc
    l, = ax.plot([27, 29], [0, 0], **main(BLUE, 1.4, 1.5)); S = errors(ax, rh, d, e); ax.set_xlim(27.3, 28.7); ax.set_ylim(*lim)
    ticks(ax.xaxis, [27.5, 28, 28.5], '%.1f', 0.25); ticks(ax.yaxis, tk, '%d', mi); ax.set_xlabel(r'$\rho$'); ax.set_ylabel(lab); up = nm == 'five_a'
    note(ax, 'certified value', 27.62, (0.26, 0.13 if up else 0.90), l); note(ax, 'one standard\nerror', (28.5, d[4] + (0.6 if up else -0.6) * e[4]), (0.55, 0.89) if up else (0.58, 0.11), S); legend(ax, [bar('simulated minus certified value')]); out(fig, nm)
V = np.load(TOP/'runs/rho28/v_sub.npy'); x = np.linspace(-1, 1, V.shape[1])
for nm, q, lim, tk, fm, mi, lab in (('resolvent_a', 0, (-0.5, 0.45), [-0.4, -0.2, 0, 0.2, 0.4], '%.1f', 0.05, '$v_X(s)$'), ('resolvent_b', 1, (-0.9, 1.45), [-0.8, -0.4, 0, 0.4, 0.8, 1.2], '%.1f', 0.1, '$v_Y(s)$')):
    fig, ax = panel(h=2.52); ax.plot([-1, 1], [0, 0], **refer('-', 0.8)); l, = ax.plot(x, V[q], **main()); ax.set_xlim(-1, 1); ax.set_ylim(*lim); ticks(ax.xaxis, [-1, -0.5, 0, 0.5, 1], '%.1f', 0.1); ticks(ax.yaxis, tk, fm, mi); ax.set_xlabel('$s$'); ax.set_ylabel(lab)
    if q == 0: note(ax, 'exponent:\n$X=\\log f_L^{\\prime}-\\Lambda_Lr_L$', -0.36, (0.5, 0.900), l); text(ax, 'integral of\n$v_X$ is zero', (0.810, 0.20), c=BLUE)
    else: note(ax, 'mean of $z$:\n$Y=Z_L-\\nu_Lr_L$', 0.17, (0.765, 0.895), l); text(ax, 'integral of\n$v_Y$ is zero', (0.5, 0.17), c=BLUE)
    legend(ax, [line('function $v_%s$' % 'XY'[q])]); out(fig, nm)
sim = np.load(TOP/'simulations/sim_28.npy'); c = F['28.00']
for nm, q, k, kk, w, tk, fm, mi, lab, yl, yt, ym in (('clt_a', 0, 'lam', 'XX', 0.0052, [0.902, 0.904, 0.906, 0.908, 0.910], '%.3f', 0.0005, 'exponent over $15000$ time units', (0, 400), [0, 100, 200, 300, 400], 20), ('clt_b', 1, 'nu', 'YY', 0.031, [23.52, 23.54, 23.56, 23.58], '%.2f', 0.005, 'mean of $z$ over $15000$ time units', (0, 70), [0, 20, 40, 60], 5)):
    mu, s2 = sum(c[k]) / 2, sum(c['cov'][kk]) / 2 / 15000; fig, ax = panel(h=2.52, right=0.14); hh, b = np.histogram(sim[:, q], bins=np.linspace(mu - w, mu + w, 61)); y = hh / (len(sim) * (b[1] - b[0]))
    histogram(ax, y, b); g = np.linspace(mu - w, mu + w, 400); G = lambda t: np.exp(-(t - mu) ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2); l, = ax.plot(g, G(g), **main())
    ax.set_xlim(mu - w, mu + w); ax.set_ylim(*yl); ticks(ax.xaxis, tk, fm, mi); ticks(ax.yaxis, yt, '%d', ym); ax.set_xlabel(lab); ax.set_ylabel('density'); sg = s2 ** .5
    note(ax, 'certified\nnormal law', mu + 0.95 * sg, (0.82, 0.82), l); text(ax, 'simulation:\n$53376$ values', (0.5, 0.135), c=ORANGE)
    legend(ax, [area('simulation'), line('normal density')]); out(fig, nm)

# ---- Figure 9.1: the maps with a known density
from scipy.special import betainc, betaincinv
def ftest(x, b):                               # H(f) = 2H(x)-1, H = distribution function of c(1-x^2)^b, on (0,1]
    a = b + 1.0; p = 2 * betainc(a, a, (1 + x) / 2) - 1; q = 2 * betainc(a, a, (1 - x) / 2); return np.where(p < .5, 2 * betaincinv(a, a, np.clip(p, 0, 1)) - 1, 1 - 2 * betaincinv(a, a, np.clip(q, 0, 1)))
B3 = ((2, BLUE), (3, GREEN), (4, ORANGE)); H3 = [h for b, h in B3]
g = np.r_[np.geomspace(1e-9, 1e-2, 200), np.linspace(1e-2, 1, 500)[1:]]; fig, ax = panel(rows=2); d, = ax.plot([0, 1], [0, 1], **refer())
K = {b: ax.plot(np.r_[0, g], np.r_[-1, ftest(g, b)], **main(h))[0] for b, h in B3}
ax.set_xlim(0, 1); ax.set_ylim(-1, 1); ticks(ax.xaxis, [0, 0.2, 0.4, 0.6, 0.8, 1], '%.1f', 0.05); ticks(ax.yaxis, [-1, -0.5, 0, 0.5, 1], '%.1f', 0.1); ax.set_xlabel('$x$'); ax.set_ylabel(r'$f_\beta(x)$')
note(ax, 'diagonal', 0.42, (0.30, 0.905), d); text(ax, 'infinite slope\nat $x=0$ for all $\\beta$', (0.47, 0.115)); note(ax, 'fixed point $1$\nwith slope\n$2^{1/(\\beta+1)}$', (0.997, 0.99), (0.80, 0.515))
legend(ax, values(r'map $f_\beta$ with $\beta=$', (2, 3, 4), H3, line, 14.0), [dash('diagonal')]); out(fig, 'tests_a')
A = json.load(open(TOP/'runs/test_errors.json')); fig, ax = panel(rows=2); loglog(ax, [4, 5, 6], [-12, -10, -8, -6, -4, -2], (2e3, 2.2e6), (1e-12, 1e-1)); L = (12, 14, 16, 18, 20); R = {}; K = {}
for i, (b, h) in enumerate(B3):                  # certified bounds: solid lines; actual errors, which nearly coincide: alternating dashes
    R[b] = [num(json.load(open(TOP/('runs/exact_%d/certified_16384_%d.json' % (b, 2 ** l))))['eps'], -1) for l in L]; K[b], = ax.plot([2 ** l for l in L], R[b], **main(h)); K[-b], = ax.plot([2 ** l for l in L], [A['%d_%d' % (b, 2 ** l)] for l in L], **main(h, 1.9, ls=(3 * i, (3, 6))))
ax.set_xlabel('$N$'); ax.set_ylabel('error of the density'); note(ax, 'largest bound:\n$\\beta=4$', 2 ** 14.2, (0.58, 0.88), K[4]); note(ax, 'actual errors, which\nnearly coincide', 2 ** 16, (0.33, 0.14), K[-2], c=INK)
q = 2.0 ** 17.2; triangle(ax, (q, np.exp(np.interp(17.2, L, np.log(R[4]))) * 12), 2.0 ** 19.6, -2.0, '$1$', '$2$', below=False)
legend(ax, values(r'$\beta=$', (2, 3, 4), H3, line, 14.0), [line('certified bound', H3), line('actual error', H3, ls=SHORT, lw=1.9)]); out(fig, 'tests_b')
print(len(done), 'files written:', ', '.join(done))
if '--test' in sys.argv: aims()
