"""Certified covariance matrix of (X, Y), X = log f' - Lambda r, Y = Z - nu r (flow), or X = log f' - lambda, Y = Z - int Z (map).
   python3 assemble_var.py ly_... certified_<N_c>_<N>.json var_<N>.txt [flow|map]   (interval arithmetic with mpmath.iv)
   Error terms: see the proof of the theorem on the variance in the paper.  Output: variance_<N>.json"""
import sys, json
from mpmath import iv
from outward import lo, hi
iv.dps = 30
LYF, CERTF, VARF = sys.argv[1:4]; kind = sys.argv[4] if len(sys.argv) > 4 else 'flow'
c = json.load(open(CERTF)); I = iv.mpf
def num(x): return I(str(x).strip('[]').split(',')[0]) if ',' in str(x) else I(str(x))
def pair(x): return I([str(x[0]).strip('[]').split(',')[0].strip(), str(x[1]).strip('[]').split(',')[1].strip()])
def up(x): return I(x.b)
v = {}
for line in open(VARF):
    k, z = line.split(); v[k] = z
Lam = {0: I(1)}; B = {0: I(0)}
for line in open(LYF):
    if line.startswith('#'): continue
    p, l, b = line.split()[:3]; Lam[int(p)] = I(l); B[int(p)] = I(b)
R = max(Lam); ab = lambda j: (up(Lam[j % R]*Lam[R]**(j//R)), up(B[j % R]+Lam[j % R]*B[R]*(1-Lam[R]**(j//R))/(1-Lam[R])))
JM = 900; A, BB = zip(*[ab(j) for j in range(JM+1)]); SA, SB = [I(0)], [I(0)]
for j in range(JM): SA.append(up(SA[-1]+A[j])); SB.append(up(SB[-1]+BB[j]))
P, Q, PV, QV = (up(num(c[k])) for k in ('P', 'Q', 'PV', 'QV')); eps, Veps = up(num(c['eps'])), up(num(c['Vdiff'])); suph = up(num(c['suph'])); Vw = I(c['Vw']); Vh = up(Vw+Veps); supw = I(c['supw'])
def S1(x, y): return min((up((m+P+Q*BB[m])*x+Q*A[m]*y) for m in range(0, JM, 5)), key=lambda z: z.b)          # sum_k ||L^k xi||_1
def SVar(x, y): return min((up((SB[m]+PV+Q*0+QV*BB[m])*x+(SA[m]+QV*A[m])*y) for m in range(0, JM, 5)), key=lambda z: z.b)   # sum_k V(L^k xi)
MG = {o: I(v['MG_'+o]) for o in 'XYr1'}; et = [I(10)**(-j) for j in range(2, 11)]; l1 = [1+abs(iv.log(e)) for e in et]
J1 = [e*(l+1) for e, l in zip(et, l1)]; J2 = [e*(l*l+2*l+2) for e, l in zip(et, l1)]               # int_0^eta (1+|log s|)^{1,2} ds
sup = lambda o, j: I(v['sup_%s_%d' % (o, j+2)])
def against(o, n, V): return min((up(sup(o, j)*n+V*MG[o]*J1[j]) for j in range(9)), key=lambda z: z.b)              # int |O E| for ||E||_1<=n, V(E)<=V
def against2(o, q, n, V): return min((up(sup(o, j)*sup(q, j)*n+V*MG[o]*MG[q]*J2[j]) for j in range(9)), key=lambda z: z.b)
ex = lambda k: I(float(v[k]))          # numbers that are doubles in var.c: read back exactly
E0 = ex('ETA0'); z1 = E0*(2+abs(iv.log(E0))); l0 = 1+abs(iv.log(E0)); z2 = E0*(l0*l0+2*l0+2); cinv = I(v['cinv'])
iq = lambda k: I([v[k+'_lo'], v[k+'_hi']]); sym = lambda x: I([-x.b, x.b])
LT, NT, CX, CY = (ex(k) for k in ('LT', 'NT', 'CX', 'CY'))
if kind == 'flow': eX = up(abs(LT-pair(c['lam1']))); eY = up(abs(NT-pair(c['nuz']))); rho = 'r'; assert float(v['CX']) == 0 == float(v['CY'])
else: eX = up(abs(CX-pair(c['lam']))); eY = up(abs(CY-pair(c['zint']))); rho = '1'; assert float(v['LT']) == 0 == float(v['NT'])
e = dict(X=eX, Y=eY)
rho2 = up(iq('rrw')+2*supw*MG['r']**2*z2+against2('r', 'r', eps, Veps)) if rho == 'r' else I(1); rho1 = up(iv.sqrt(rho2))      # int rho^2 h, int rho h
E1, EV, tot = {}, {}, {}
# better bounds for e = LT - Lambda etc.: e int rho h = int O~ h, hence |e| int rho h <= |int O~ w| + ||O~ (h-w)||_1
rlo = I(pair(c['rbar']).a) if rho == 'r' else I(1)
for o in 'XY': e[o] = min(e[o], up((abs(iq(o+'w'))+against(o, eps, Veps))/rlo), key=lambda z: z.b)
for o in 'XY':
    m = up(abs(ex('m_'+o))); n = up(against(o, eps, Veps)+e[o]*rho1+m); y = up(I(v['La_'+o])*Veps+I(v['B_'+o])*eps+e[o]*(I(v['La_'+rho])*Vh+I(v['B_'+rho]))+m*Vw)
    x, yy = up(cinv*I(v['xi1_'+o])+n), up(cinv*I(v['xiV_'+o])+y); mv = up(cinv*I(v['mv_'+o]))
    E1[o] = up(mv+S1(x, yy)); EV[o] = up(mv*Vh+SVar(x, yy)); tot[o] = (n, y)
def var(o, q):
    s = iq({'XX': 'XXw', 'XY': 'XYw', 'YY': 'YYw'}[o+q]); err = 2*supw*MG[o]*MG[q]*z2+against2(o, q, eps, Veps)
    sq = {a: up(iv.sqrt(up(iq(a+a+'w')+2*supw*MG[a]**2*z2+against2(a, a, eps, Veps)))) for a in 'XY'}
    err += e[o]*rho1*sq[q]+e[q]*rho1*sq[o]+e[o]*e[q]*rho2
    for a, b in ((q, o), (o, q)):              # int a v_b
        s += cinv*iq(a+'v'+b); sv = I(v['supv_'+b]); err += 2*sv*cinv*MG[a]*z1+against(a, E1[b], EV[b])+e[a]*(up(2*sv*cinv*(1 if rho == '1' else 1)*(sup('r', 0)+MG['r']*J1[0]) if rho == 'r' else 2*sv*cinv)+against(rho, E1[b], EV[b]))
    return s+sym(up(err))
s = {k: var(*k) for k in ('XX', 'XY', 'YY')}; rb = pair(c['rbar']) if kind == 'flow' else I(1); f = {k: s[k]/rb for k in s}; cor = f['XY']/iv.sqrt(f['XX']*f['YY']) if f['XX'].a > 0 and f['YY'].a > 0 else I([-1, 1])
rec = dict(kind=kind, N=c['N'], e={k: hi(e[k]) for k in e}, E1={k: hi(E1[k]) for k in E1}, EV={k: hi(EV[k]) for k in EV}, sigma={k: [lo(s[k]), hi(s[k])] for k in s}, flow={k: [lo(f[k]), hi(f[k])] for k in f}, corr=[lo(cor), hi(cor)], v={k: v[k] for k in v})
json.dump(rec, open('variance_%d%s.json' % (c['N'], '' if kind == 'flow' else '_map'), 'w'), indent=1)
g = lambda x: '[%.9f, %.9f] width %.1e' % (float(x.a), float(x.b), float(x.b)-float(x.a))
print(kind, 'N', c['N'], 'e_X %.1e e_Y %.1e  E1 %.2e %.2e  EV %.2e %.2e' % tuple(float(z.b) for z in (e['X'], e['Y'], E1['X'], E1['Y'], EV['X'], EV['Y'])))
for k in s: print('sigma_'+k, g(s[k]), ' per unit time', g(f[k]))
print('correlation', g(cor))
