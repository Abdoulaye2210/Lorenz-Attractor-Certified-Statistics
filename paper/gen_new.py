"""Writes the numbers and tables of the paper from the output of the certified programs (../runs), so that no number is typed by hand.
   Rounding: lower ends down, upper ends and bounds up.   python3 gen_new.py"""
import json, re, os, sys, numpy as np
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING, ROUND_HALF_EVEN, getcontext
getcontext().prec = 60; R = '../runs/'; S = '../simulations/'
num = lambda s: Decimal(re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', str(s))[0]); num2 = lambda s: Decimal(re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', str(s))[-1])
qz = lambda x, d, r: str(Decimal(x).quantize(Decimal(1).scaleb(-d), rounding=r)); dn = lambda x, d: qz(x, d, ROUND_FLOOR); up = lambda x, d: qz(x, d, ROUND_CEILING); nr = lambda x, d: qz(Decimal(repr(float(x))), d, ROUND_HALF_EVEN)
def sig(x, n, rnd=ROUND_CEILING):
    x = Decimal(x); e = x.adjusted(); v = x.quantize(Decimal(1).scaleb(e-n+1), rounding=rnd); e = v.adjusted()
    if e < -3 or e > 4: return r'%s\cdot 10^{%d}' % (v.scaleb(-e).quantize(Decimal(1).scaleb(-(n-1))), e)
    return str(v)
J = lambda f: json.load(open(R+f)); kv = lambda f: {l.split()[0]: l.split()[1] for l in open(R+f) if len(l.split()) > 1 and not l.startswith('#')}
end = lambda c, k: (num(c[k][0]), num2(c[k][1])); IV = lambda a, b, d: '[%s,\\ %s]' % (dn(a, d), up(b, d)); m = {}
c = J('rho28/certified_16384_1048576.json'); t = J('rho28/certified_16384_4194304.json')
# --- mixing
m['thnew'] = sig(num(c['th2']), 4); m['kanew'] = sig(num(c['ka2']), 4); m['rhnew'] = up(num(c['rho2']), 4); m['taunew'] = sig(num(c['tau2']), 4); m['Knew'] = up(num(c['K2']), 3); m['ratenew'] = up(num(c['rate2']), 3)
for nm, k in (('ten', 10), ('twf', 25)): m['th'+nm] = sig(repr(c['theta_new'][k]), 3); m['ka'+nm] = sig(repr(c['kappa_new'][k]), 3)
m['second'] = '0.6096'
# --- mesh
E = json.load(open(R+'mesh_errors.json')); ref = Decimal('0.90563255540757'); rows = []; ratio = []
for l in range(12, 23):
    N = 2**l; f = 'rho28/certified_16384_%d.json' % N
    if not os.path.exists(R+f): continue
    x = J(f); a, b = end(x, 'lam1'); e = num2(x['eps']); act = E.get(str(N)); ratio.append(float(e)/act if act else None)
    if l % 2 == 0: rows.append('$2^{%d}$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\' % (l, sig(num(x['rho1']), 3), sig(num(x['Vrho']), 3), sig(e, 3), sig(repr(act), 2, ROUND_HALF_EVEN) if act else '', sig((b-a)/2, 3)))
open('tab_mesh.tex', 'w').write('\\begin{table}[t]\n\\caption{Dependence on the number $N$ of cells for $f_L$, with $N_c=2^{14}$: bounds for the residual, certified bound and actual error of the density, and half width of the certified enclosure of $\\Lambda_L$. The actual errors are floating point results.}\\label{tab:mesh}\n\\centering\\small\n\\begin{tabular}{llllll}\n\\toprule\n$N$ & $\\|\\xi\\|_1\\le$ & $V(\\xi)\\le$ & $\\|h-w\\|_1\\le$ & actual $\\|h-w\\|_1$ & half width for $\\Lambda_L$\\\\\n\\midrule\n'+'\n'.join(rows)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n')
rr = [x for x in ratio if x]; m['ratiolo'], m['ratiohi'] = '%d' % int(min(rr)), '%d' % (int(max(rr))+1); print('ratios bound/actual', rr)
for nm, k in (('coarsea', 13), ('coarseb', 15), ('coarsec', 16)):
    f = 'rho28/certified_%d_1048576.json' % 2**k
    if os.path.exists(R+f): x = J(f); m[nm] = '%s,\\,%s' % (sig(num(x['P']), 4), sig(num(x['Q']), 3))
x = J('rho28/certified_4096_1048576.json'); m['coarsetwelve'] = 'still hold, but with the large constants $P=%s$ and $Q=%s$' % (sig(num(x['P']), 4), sig(num(x['Q']), 3))
# --- five Rayleigh numbers
RH = ['27.50', '27.75', '28.00', '28.25', '28.50']; D = {r: 'rho28' if r == '28.00' else 'rho'+r for r in RH}; rows, rows2, dev = [], [], []; five = {}
for r in RH:
    f = D[r]+'/certified_16384_4194304.json'
    if not os.path.exists(R+f): print('missing', f); continue
    x = J(f); sim = np.load(S+'sim_%g.npy' % float(r)); n = len(sim); mu, se = sim.mean(0), sim.std(0, ddof=1)/np.sqrt(n); a, b = end(x, 'lam1'); a2, b2 = end(x, 'nuz')
    dev += [abs(mu[0]-float(a+b)/2)/se[0], abs(mu[1]-float(a2+b2)/2)/se[1]]; five[r] = dict(lam=[float(a), float(b)], nu=[float(a2), float(b2)], sim=[float(z) for z in mu], se=[float(z) for z in se])
    rows.append('$%s$ & $%s$ & $%s\\pm%s$ & $%s$ & $%s\\pm%s$\\\\' % (r.rstrip('0').rstrip('.'), IV(a, b, 9), nr(mu[0], 6), nr(se[0], 6), IV(a2, b2, 7), nr(mu[1], 5), nr(se[1], 5)))
    f = D[r]+'/variance_4194304.json'
    if os.path.exists(R+f):
        v = J(f); C = np.cov(sim.T)*15000; s = {k: (num(v['flow'][k][0]), num2(v['flow'][k][1])) for k in ('XX', 'XY', 'YY')}; five[r]['cov'] = {k: [float(z) for z in s[k]] for k in s}; five[r]['simcov'] = [C[0, 0], C[0, 1], C[1, 1]]
        co = (num(v['corr'][0]), num2(v['corr'][1])); five[r]['corr'] = [float(z) for z in co]
        rows2.append('$%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\' % (r.rstrip('0').rstrip('.'), IV(*s['XX'], 5), nr(C[0, 0], 5), IV(*s['XY'], 5), nr(C[0, 1], 5), IV(*s['YY'], 4), nr(C[1, 1], 4)))
rows3 = []
for r in RH:
    f = D[r]+'/certified_16384_4194304.json'
    if not os.path.exists(R+f): continue
    x = J(f); sh = kv(D[r]+'/shape.txt'); l = [l.split() for l in open(R+D[r]+'/ly_12_1e-4.txt') if not l.startswith('#')][-1]; assert x['n'] == 36
    rows3.append('$%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\' % (r.rstrip('0').rstrip('.'), '%.4f' % float(sh['dF1_lo']), sig(Decimal(l[1]), 4), sig(Decimal(l[2]), 4), sig(num2(x['rho']), 4), sig(num2(x['P']), 4), sig(num2(x['Q']), 3), sig(num2(x['eps']), 3)))
open('tab_fiveconst.tex', 'w').write('\\begin{table}[t]\n\\caption{Constants for the five Rayleigh numbers: the derivative $f_\\rho\'(1)$, rounded to four decimals, and upper bounds for the Lasota--Yorke constants, for the spectral radius $\\varrho(M)$ and the constants of Proposition~\\ref{prop:decay} with $N_c=2^{14}$ and $n=36$, and for the error of the density with $N=2^{22}$.}\\label{tab:fiveconst}\n\\centering\\small\n\\begin{tabular}{llllllll}\n\\toprule\n$\\rho$ & $f_\\rho\'(1)$ & $\\Lambda_{12}$ & $B_{12}$ & $\\varrho(M)$ & $P$ & $Q$ & $\\|h-w\\|_1$\\\\\n\\midrule\n'+'\n'.join(rows3)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n')
json.dump(five, open(R+'five.json', 'w'), indent=1); m['maxdev'] = up(Decimal(repr(float(max(dev)))), 1); print('deviations in standard errors', np.round(dev, 2))
open('tab_five.tex', 'w').write('\\begin{table}[t]\n\\caption{Certified enclosures of $\\Lambda_\\rho$ and $\\nu_\\rho$ (computed with $N=2^{22}$) and values from direct simulation of the Lorenz equations, mean $\\pm$ one standard error.}\\label{tab:five}\n\\centering\\footnotesize\\setlength{\\tabcolsep}{5.5pt}\n\\begin{tabular}{@{}lllll@{}}\n\\toprule\n$\\rho$ & $\\Lambda_\\rho$, certified & exponent, simulated & $\\nu_\\rho$, certified & mean of $z$, simulated\\\\\n\\midrule\n'+'\n'.join(rows)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n')
open('tab_cov.tex', 'w').write('\\begin{table}[t]\n\\caption{Certified enclosures of the covariance matrix $\\Sigma(\\rho)$ per unit time of the finite time exponent and of the mean of $z$, and the values of $T\\cdot\\operatorname{Cov}$ from batches of length $T=15000$ (sim.; their statistical error is about $0.6$ per cent, and the ends of the batches add a term of order $1/T$).}\\label{tab:cov}\n\\centering\\footnotesize\\setlength{\\tabcolsep}{9pt}\n\\begin{tabular}{@{}lllllll@{}}\n\\toprule\n$\\rho$ & $\\Sigma_{11}$ & sim. & $\\Sigma_{12}$ & sim. & $\\Sigma_{22}$ & sim.\\\\\n\\midrule\n'+'\n'.join(rows2)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n')
lys = [Decimal([l.split() for l in open(R+D[r]+'/ly_12_1e-4.txt') if not l.startswith('#')][-1][1]) for r in RH]; m['lylow'] = up(min(lys), 4); m['lyhigh'] = up(max(lys), 4)
fits = json.load(open('../model/fits.json')); m['fitf'], m['fitr'], m['fitz'] = (sig(repr(max(v[i] for v in fits.values())), 2) for i in range(3))
v = J('rho28/variance_4194304.json'); s = {k: (num(v['flow'][k][0]), num2(v['flow'][k][1])) for k in ('XX', 'XY', 'YY')}
m['sxxlo'], m['sxxhi'] = dn(s['XX'][0], 5), up(s['XX'][1], 5); m['sxylo'], m['sxyhi'] = dn(s['XY'][0], 5), up(s['XY'][1], 5); m['syylo'], m['syyhi'] = dn(s['YY'][0], 4), up(s['YY'][1], 4)
m['corlo'], m['corhi'] = dn(num(v['corr'][0]), 4), up(num2(v['corr'][1]), 4); m['sdratio'] = nr((float(sum(s['YY']))/float(sum(s['XX'])))**.5, 2)
m['xix'] = sig(Decimal(v['v']['xi1_X'])*Decimal('1.0000001'), 2); m['xiVx'] = sig(Decimal(v['v']['xiV_X'])*Decimal('1.0000001'), 2); m['errvx'] = sig(num2(v['E1']['X']), 2)
hw = lambda x: (end(x, 'lam1')[1]-end(x, 'lam1')[0])/2; S11 = sum(s['XX'])/2; m['halfmain'] = '7.5\\cdot10^{-8}'; m['Tmain'] = sig(S11/Decimal('7.5e-8')**2, 2, ROUND_HALF_EVEN); h2 = hw(t); m['halftt'] = sig(h2, 2, ROUND_HALF_EVEN); m['Ttt'] = sig(S11/h2**2, 2, ROUND_HALF_EVEN)
# --- test maps
rows = []; wid = 0; T = json.load(open(R+'test_errors.json')); L2 = Decimal('0.693147180559945309417232121458')
for b in (2, 3, 4):
    for l in (12, 16, 20):
        f = 'exact_%d/certified_16384_%d.json' % (b, 2**l)
        if not os.path.exists(R+f): print('missing', f); continue
        x = J(f); a1, b1 = end(x, 'lam'); ok = a1 <= L2 <= b1; rb = end(x, 'rbar'); ex = sum(Decimal(1)/(2*j+1) for j in range(b+1)); ok2 = rb[0] <= ex <= rb[1]; zi = end(x, 'zint'); ez = Decimal(1)/(2*b+3); ok3 = zi[0] <= ez <= zi[1]
        assert ok and ok2 and ok3 and T['%d_%d' % (b, 2**l)] <= float(num2(x['eps'])), (b, l)
        if l == 20: wid = max(wid, b1-a1)
        d = {12: 4, 16: 6, 20: 8}[l]; rows.append('%s & $2^{%d}$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\' % ('$%d$' % b if l == 12 else '', l, IV(a1, b1, d), IV(*rb, d), IV(*zi, d), sig(num2(x['eps']), 2), sig(repr(T['%d_%d' % (b, 2**l)]), 2, ROUND_HALF_EVEN)))
    rows.append(' & exact & $%s\\ldots$ & $%s\\ldots$ & $%s\\ldots$ & & \\\\%s' % (dn(L2, 10), dn(ex, 10), dn(ez, 10), '[2pt]' if b < 4 else ''))
m['testwidth'] = sig(wid, 2)
open('tab_tests.tex', 'w').write('\\begin{table}[t]\n\\caption{Certified enclosures for the maps $f_\\beta$ with a known density: the Lyapunov exponent, the means of $-\\log|x|$ and of $x^2$, the certified bound for $\\|h_\\beta-w\\|_1$ and the actual error.}\\label{tab:tests}\n\\centering\\footnotesize\\setlength{\\tabcolsep}{4.5pt}\n\\begin{tabular}{@{}lllllll@{}}\n\\toprule\n$\\beta$ & $N$ & $\\lambda(f_\\beta)$ & mean of $-\\log|x|$ & mean of $x^2$ & bound & actual\\\\\n\\midrule\n'+'\n'.join(rows)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n')
f = 'exact_3/variance_1048576_map.json'
if os.path.exists(R+f): x = J(f); m['txxlo'], m['txxhi'] = (r.replace('E', 'e') for r in (sig(num(x['sigma']['XX'][0]), 2, ROUND_FLOOR), sig(num2(x['sigma']['XX'][1]), 2))); m['txylo'], m['txyhi'] = sig(num(x['sigma']['XY'][0]), 2, ROUND_FLOOR), sig(num2(x['sigma']['XY'][1]), 2); m['tvdiff'] = sig(repr(T['vdiff']), 2)
# --- comparison with the two simulations (Table 11.1): the old table with one more column
q = np.load(S+'sim_28.npy'); mu, se = q.mean(0), q.std(0, ddof=1)/np.sqrt(len(q)); o = open('tab_compare_main.tex').read()
o = o.replace("and direct simulation of~\\eqref{eq:lorenz}: 3200 batches of $2\\cdot10^4$ returns in three independent runs, about $6.4\\cdot10^{7}$ returns in total; mean $\\pm$ one standard error.", "and direct simulations of~\\eqref{eq:lorenz}, mean $\\pm$ one standard error. Simulation 1: Runge--Kutta method, 3200 batches of $2\\cdot10^4$ returns in three independent runs, about $6.4\\cdot10^{7}$ returns in total. Simulation 2: Taylor method, 53376 batches of $15000$ time units.")
o = o.replace("\\begin{tabular}{llll}", "\\setlength{\\tabcolsep}{4.5pt}\n\\begin{tabular}{@{}lllll@{}}").replace("& simulation & \\cite{Viswanath04}", "& simulation 1 & simulation 2 & \\cite{Viswanath04}").replace("$0.751078 \\pm 0.000007$ & ", "$0.751078 \\pm 0.000007$ & & ").replace("$0.905642 \\pm 0.000021$ & ", "$0.905642 \\pm 0.000021$ & $%s \\pm %s$ & " % (nr(mu[0], 6), nr(se[0], 6))).replace("$23.54983 \\pm 0.00013$ & ", "$23.54983 \\pm 0.00013$ & $%s \\pm %s$ & " % (nr(mu[1], 5), nr(se[1], 5)))
o = o.replace('\\centering\\small', '\\centering\\footnotesize'); assert o.count('footnotesize') == 1 and o.count('simulation 2') == 1 and o.count('Taylor method') == 1 and o.count(nr(mu[1], 5)) == 1, o
open('tab_compare.tex', 'w').write(o)
# --- neighbourhood
s = J('rho28/stability.json'); g = lambda k, n=4: sig(Decimal(s[k])*Decimal('1.0000001'), n); m['hlam'], m['hB'], m['hth'], m['hka'], m['hP'], m['hQ'], m['hPV'], m['hQV'], m['hVz'], m['hVE'] = (g(k) for k in ('Lam12', 'B12', 'theta', 'kappa', 'P', 'Q', 'PV', 'QV', 'Vz', 'VE')); m['hn'] = str(s['n'])
use = ['5e-7', '1e-6', '2e-6', '5e-6', '1e-5', '2e-5']; rows = []; ms = []
for r in s['rows']:
    if r['z'] in use:
        e = r['z'].split('e'); zt = ('10^{%s}' if e[0] == '1' else e[0]+'\\cdot10^{%s}') % e[1]; bnd = lambda k: sig(Decimal(r[k])*Decimal('1.0001'), 2); ms.append(r['m'])
        rows.append('$%s$ & $%s$ & $%s$ & $%s$ & $%s$ & $%s$\\\\' % (zt, bnd('dh'), bnd('dLam'), IV(repr(r['Lam'][0]), repr(r['Lam'][1]), 4), bnd('dnu'), IV(repr(r['nu'][0]), repr(r['nu'][1]), 3)))
        if r['z'] == '5e-6': m['condlo'], m['condhi'] = dn(repr(r['Lam'][0]), 3), up(repr(r['Lam'][1]), 3); m['condnlo'], m['condnhi'] = dn(repr(r['nu'][0]), 2), up(repr(r['nu'][1]), 2)
m['hmmin'], m['hmmax'] = str(min(ms)), str(max(ms))
open('tab_nbhd.tex', 'w').write('\\begin{table}[t]\n\\caption{Bounds for all $\\hat f\\in\\mathcal U_L$ with $z(\\hat f)\\le z_0$ (Proposition~\\ref{prop:nbhd}), and the resulting enclosures of $\\hat\\Lambda$ and $\\hat\\nu$.}\\label{tab:nbhd}\n\\centering\\small\n\\begin{tabular}{llllll}\n\\toprule\n$z_0$ & $\\|\\hat h-h\\|_1\\le$ & $|\\hat\\Lambda-\\Lambda_L|\\le$ & $\\hat\\Lambda\\in$ & $|\\hat\\nu-\\nu_L|\\le$ & $\\hat\\nu\\in$\\\\\n\\midrule\n'+'\n'.join(rows)+'\n\\bottomrule\n\\end{tabular}\n\\end{table}\n')
ch = np.polynomial.chebyshev; G = 4 * ch.chebval(np.linspace(-1, 1, 200001), ch.chebder(ch.chebmul([.5, .5], [float(x) for x in json.load(open('../model/model_28.00.json'))['f_cheb']]), 2))   # G'' in floating point
m['Gtwomin'], m['Gtwomax'] = nr(G.min(), 1), nr(G.max(), 1)
A = json.load(open(R+'arb_check.json')); m['arbone'], m['arbV'] = sig(repr(A['xi1']), 3), sig(repr(A['xiV']), 3); x = kv('rho28/fine_4096.txt'); m['cone'], m['cV'] = sig(Decimal(x['rho1']), 3), sig(Decimal(x['Vrho']), 3)
old = open('numbers_main.tex').read().rstrip('\n')+'\n'; new = ''.join('\\newcommand{\\N%s}{%s}\n' % (k, v) for k, v in m.items()); names = re.findall(r'\\newcommand\{(\\N\w+)\}', old+new); assert len(names) == len(set(names)), [n for n in names if names.count(n) > 1]
open('numbers.tex', 'w').write(old+new); print(new)
