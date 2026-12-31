"""Checks the numbers that are typed in the text of the paper (all others are written by gen_tex.py and gen_new.py)."""
import json, os, re, sys, numpy as np
if not os.path.exists('lorenz_certified.tex'): sys.exit('This program needs the LaTeX source of the paper, lorenz_certified.tex, in this folder.')
R = '../runs/'; T = re.sub(r'\s+', ' ', open('lorenz_certified.tex').read()); bad = 0
num = lambda s, i=-1: float(re.findall(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', str(s))[i]); kv = lambda f: {l.split()[0]: float(l.split()[1]) for l in open(R+f)}; J = lambda f: json.load(open(R+f))
def ck(name, ok, *text):
    global bad; ok = bool(ok) and all(t in T for t in text); bad += not ok; print('ok ' if ok else 'BAD', name, '' if all(t in T for t in text) else [t for t in text if t not in T])
s = {r: kv('rho%s/shape.txt' % ('28' if r == '28.00' else r)) for r in ('27.50', '27.75', '28.00', '28.25', '28.50')}
ck('f_rho\'(1)', abs(s['27.50']['dF1_lo']-1.0345) < 5e-5 and abs(s['28.50']['dF1_lo']-1.0157) < 5e-5, 'decreases from $1.0345$', 'to $1.0157$')
D = np.loadtxt(R+'rho28/decay_16384.txt'); ck('E_20 about 0.06', abs(D[20, 2]-.06) < .005 and D[20, 1] == 1, '$E_{20}$ is about $0.06$')
c = J('rho28/certified_16384_1048576.json'); ck('Lambda_12^(1/12)', abs(num(c['LamR'])**(1/12)-.954) < 5e-4, 'approx0.954'); ck('n = 36', c['n'] == c['n2'] == 36); ck('m+P+Qb_m', abs(c['m']+num(c['P'])+num(c['Q'])*num(c['bm'])-233) < .6, 'approx233')
g = np.load('../simulations/sim_28.npy'); n = len(g)//8; b = g.reshape(n, 8, 2); co = []
for m in (1, 2, 4, 8, 16): k = n//m; a = b[:k*m].reshape(k, m, 8, 2).mean(1).reshape(-1, 2); co.append(np.corrcoef(a.T)[0, 1])
ck('correlations %s' % np.round(co, 4), np.all(np.abs(np.array(co)-[-.9960, -.9970, -.9976, -.9978, -.9979]) < 6e-5), '$-0.9960$', '$-0.9970$, $-0.9976$, $-0.9978$ and $-0.9979$'); ck('53376 batches', len(g) == 53376, '$53376$ batches')
v = kv('nbhd/shape.txt'); ck('shape in the neighbourhood', v['minG1'] >= 1.152880 and v['maxN'] <= -.4163, "\\hat G'\\ge1.152880", '\\le-0.4163')
v = s['28.00']; ck('Lemma 7.1 (i)-(iv)', v['minG1'] >= 1.153880 and v['maxN'] <= -.632366 and .98748511015590 <= v['F1_lo'] and v['F1_hi'] <= .98748511015591 and 1.02873566571441 <= v['dF1_lo'] and v['dF1_hi'] <= 1.02873566571442 and 1.268767301420 <= v['G10_lo'] and v['G10_hi'] <= 1.268767301421 and v['u0'] == .5625 and .5625**(3*(-11+1201**.5)/16) > .0779,
   "G'(u)\\ge1.153880$ and", 'G\'(u)\\le-0.632366$', '[0.98748511015590,\\,0.98748511015591]', '[1.02873566571441,\\,1.02873566571442]', '[1.268767301420,\\,1.268767301421]', 'increasing on $(0,0.0779]$', '10^{-3}/1.153880')
a = re.search(r'f\^R\(1\) in \[([\d.]+),.*f\^R\(F\(eta\)\) <= (-[\d.]+)', open(R+'rho28/logs/l.log').read()); ck('Lemma 7.1 (v)', float(a[1]) > .8005 and float(a[2]) < -.3907, 'f_L^{12}(1)>0.8005', '<-0.3907')
ck('pieces', '98110' in open(R+'nbhd/ly.log').read() and '91598' in open(R+'rho28/logs/l.log').read() and '529378' in open(R+'rho28/logs/o.log').read(), '$98110$ pieces', '$91598$ pieces', '$529378$ pieces')
S = J('rho28/stability.json'); ck('V_pm', float(S['Vpm']) <= 2.3963, 'z(\\hat f)=2.3963'); r5 = [r for r in S['rows'] if r['z'] == '5e-6'][0]; ck('1 per cent, factor 2000', float(r5['dLam'])/.9056 < .0105 and 1500 < float(r5['dLam'])/5e-6 < 2500, 'about one per cent', 'about $2\\cdot10^3$')
A = J('arb_check.json'); ck('Arb', A['minG1'] >= 1.15499 and A['maxN'] <= -.73993 and A['coarse_difference'] < 1.1e-10 and all(A['integrals_inside']) and max(A['radii']) < 1e-17, "G'\\ge1.15499", '\\le-0.73993', '$1.1\\cdot10^{-10}$', 'an error below $10^{-17}$')
ck('roofs above 0.6', all(float(l.split('>=')[1]) > .6 for l in open(R+'roofs.log')), 'bounded below by $0.6$'); ck('iterations', re.findall(r'(\d+) iterations', open(R+'rho28/logs/x.log').read()), 'about $65$ iterations'); print(re.findall(r'(\d+) iterations', open(R+'rho28/logs/x.log').read()))
q = np.loadtxt('../lorenz_numerics/quot_data.txt'); M = json.load(open('../model/model_28.00.json')); C = [np.array([float(x) for x in M[k+'_cheb']]) for k in 'frZ']; lu = (-11+1201**.5)/2; al = 8/(3*lu); u = q[:, 0]**al; ch = np.polynomial.chebyshev; dv = [np.abs(u*ch.chebval(2*u-1, C[0])-1-q[:, 1]).max(), np.abs(ch.chebval(2*u-1, C[1])-np.log(q[:, 0])/lu-q[:, 2]).max(), np.abs(ch.chebval(2*u-1, C[2])-q[:, 3]).max()]
ck('fit %s' % ['%.2e' % x for x in dv], dv[0] < 3.2e-7 and dv[1] < 5.1e-7+5e-10 and dv[2] < 4.7e-6, 'to within $3.2\\cdot10^{-7}$, $5.1\\cdot10^{-7}$ and $4.7\\cdot10^{-6}$'); h = J('five.json'); dG = lambda c, x, k: ch.chebval(2*x-1, ch.chebder(ch.chebmul([.5, .5], c), k))*2**k
W = np.fromfile(R+'rho28/w_1048576.bin'); w = lambda x: np.interp(x, np.linspace(-1, 1, len(W)), W); x = np.linspace(0, 1, 200001); X = x**(1/al); z = []; e = []; fr = []
for deg in (47, 55, 63, 71, 79):
    p = np.linalg.lstsq(u[:, None]*ch.chebvander(2*u-1, deg), q[:, 1]+1, rcond=None)[0]; fr.append(np.abs(u*ch.chebval(2*u-1, p)-1-q[:, 1]).max()); d = [np.abs(dG(p, x, k)-dG(C[0], x, k)).max() for k in (0, 1, 2)]; e.append(d); z.append(2.3963*d[0]+2*np.trapezoid(np.abs(dG(p, x, 1)/dG(C[0], x, 1)-1)*w(X), X))
e = np.array(e).max(0); ck('evidence: fits %.1e..%.1e, deviations %s, z %.2e..%.2e' % (fr[0], fr[-1], ['%.1e' % t for t in e], min(z), max(z)), e[0] < 3.2e-7 and e[1] < 4e-4 and e[2] < .6 and 3.8e-6 < min(z) and max(z) < 4.3e-6, 'between $3.8\\cdot10^{-6}$ and $4.3\\cdot10^{-6}$', 'from $1.0\\cdot10^{-7}$ to $2.5\\cdot10^{-8}$')
ly = {b: open(R+'exact_%d/logs/v.log' % b).read() for b in (2, 3, 4)}; ck('test maps verified', all('NOT' not in t and 'FAIL' not in t for t in ly.values())); ck('beta: slopes at 1', all(abs(kv('exact_%d/shape.txt' % b)['dF1_lo']-2**(1/(b+1))) < 1e-12 for b in (2, 3, 4)))
G = lambda t: t*ch.chebval(2*t-1, C[0]); H1 = lambda t: ch.chebval(2*t-1, C[0])+2*t*ch.chebval(2*t-1, ch.chebder(C[0])); x1 = 1.; orb = [x1]
for k in range(26): x1 = float(np.sign(x1)*(G(abs(x1)**al)-1)); orb.append(x1)
gd = abs(x1)/(al*abs(x1)**al*H1(abs(x1)**al)); ck('orbit of 1: f^26(1) = %.5f, 1/f\' = %.4f, min |f^k(1)| before = %.3f' % (x1, gd, min(map(abs, orb[:-1]))), abs(x1+.005) < 5e-4 and abs(gd-.056) < 5e-4 and min(map(abs, orb[:-1])) > .09, 'f_L^{26}(1)\\approx-0.005', "1/f_L'\\approx0.056")
ck('coarsest partition fails', 'decay lemma fails' in open(R+'rho28/logs/a_2048.log').read(), 'With $N_c=2^{11}$ cells'); print('BAD:', bad)
