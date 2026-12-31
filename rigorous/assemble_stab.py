"""Constants valid for every map f^ = -1+H(s^alpha) (odd) with |H-G|<=E0, |H'-G'|<=E1, |H''-G''|<=E2, and the resulting bounds for the statistics.
   python3 assemble_stab.py run_rho28 ly_nbhd.txt E0 E1   (interval arithmetic with mpmath.iv; ranges of the observables with Arb)"""
import sys, json
from mpmath import iv
from flint import arb, arb_poly, fmpq, fmpq_poly, ctx
iv.dps = 30; ctx.prec = 200; I = iv.mpf; RUN, LYN, E0s, E1s = sys.argv[1:5]; up = lambda x: I(x.b)
def lyf(fn):
    L, B = {0: I(1)}, {0: I(0)}
    for l in open(fn):
        if not l.startswith('#'): p, a, b = l.split()[:3]; L[int(p)] = I(a); B[int(p)] = I(b)
    R = max(L); return L, B, (lambda j: (up(L[j % R]*L[R]**(j//R)), up(B[j % R]+L[j % R]*B[R]*(1-L[R]**(j//R))/(1-L[R]))))
L0, B0, _ = lyf(RUN+'/ly_12_1e-4.txt'); Lh, Bh, abh = lyf(LYN); L1, B1 = L0[1], B0[1]
shape = {l.split()[0]: l.split()[1] for l in open(RUN+'/shape.txt')}; e0 = I(E0s); e1 = up(I(E1s)/I(shape['minG1']))
C = {int(l.split()[0]): I(l.split()[1]) for l in open(RUN+'/decay_16384.txt') if not l.startswith('#')}; dc = I(2)/16384; nm = max(C); JM = 1500
a, b = zip(*[abh(j) for j in range(JM+1)])
def th(l):
    s, k = I(0), I(0)
    for i in range(l): s += C[l-1-i]*(dc/2*b[i]+e0*(L1*b[i]+B1)+e1); k += C[l-1-i]*a[i]
    return up(C[l]+dc/2*(L1*b[l-1]+B1)+s), up(dc/2*L1*a[l-1]+(dc/2+e0*L1)*k)
T = {l: th(l) for l in range(1, nm+1)}; best = None
for n in range(20, nm+1):
    t, k = T[n]; det = (1-t)*(1-a[n])-k*b[n]
    if not (t.b < 1 and det.a > 0): continue
    m11, m12, m21, m22 = (1-a[n])/det, k/det, b[n]/det, (1-t)/det; S1, S2, S3, S4 = I(1), I(0), b[0], a[0]
    for l in range(1, n):
        if T[l][0].b < 1: S1 += T[l][0]; S2 += T[l][1]
        else: S1 += 1
        S3 += b[l]; S4 += a[l]
    P, Q, PV, QV = (up(x) for x in (S1*m11+S2*m21, S1*m12+S2*m22, S3*m11+S4*m21, S3*m12+S4*m22)); rho = up((t+a[n])/2+((t-a[n])**2/4+k*b[n])**0.5)
    if best is None or P.b+Q.b < best[1].b+best[2].b: best = (n, P, Q, PV, QV, t, k, rho)
n, P, Q, PV, QV, tn, kn, rho = best
f = lambda x, d=6: ('%%.%dg' % d) % float(x.b)
print('uniform constants: e1=%s Lam12=%s B12=%s; n=%d theta=%s kappa=%s rho=%s; P=%s Q=%s PV=%s QV=%s' % (f(e1), f(Lh[12]), f(Bh[12]), n, f(tn), f(kn), f(rho), f(P), f(Q), f(PV), f(QV)))
c = json.load(open(RUN+'/certified_16384_4194304.json')); num = lambda x: I(str(x).strip('[]').split(',')[-1].strip()); pair = lambda x: I([str(x[0]).strip('[]').split(',')[0].strip(), str(x[1]).strip('[]').split(',')[1].strip()])
eps, eV = up(num(c['eps'])), up(num(c['Vdiff'])); Vh = up(I(c['Vw'])+eV); Vpm = up(I(open(RUN+'/vpm_1048576.txt').read().split()[1])+0)
c20 = json.load(open(RUN+'/certified_16384_1048576.json')); Vpm = up(Vpm+L1*num(c20['Vdiff'])+B1*num(c20['eps']))
binf = up(Bh[12]/(1-Lh[12])); VE = up(binf+Vh); Vz = up((1+Lh[1])*Vh+Bh[1])          # V(h^-h) <= VE,  V(L^h-h) <= Vz
Lam, nu, rbar, lam = pair(c['lam1']), pair(c['nuz']), pair(c['rbar']), pair(c['lam'])
# ranges of X = log f' - Lam r, Y = Z - nu r, r on [eta1,1]
M = json.load(open(RUN+'/../../model/model_28.00.json'))
def q(s):
    m, e = s.split('e'); p, _, r = m.partition('.'); e = int(e)-len(r); k = int(p+r); return fmpq(k*10**e) if e >= 0 else fmpq(k, 10**(-e))
def poly(c):
    x = fmpq_poly([-1, 2]); T0, T1 = fmpq_poly([1]), x; s = fmpq_poly([0])
    for z in c: s += q(z)*T0; T0, T1 = T1, 2*x*T1-T0
    return s
G1 = arb_poly((fmpq_poly([0, 1])*poly(M['f_cheb'])).derivative()); Rp = arb_poly(poly(M['r_cheb'])); Zp = arb_poly(poly(M['Z_cheb'])); lu = (arb(1201).sqrt()-11)/2; al = arb(8)/3/lu
A = lambda x: arb((float(x.a)+float(x.b))/2, float(x.b-x.a)); Lm, Nu = A(Lam), A(nu)
def ranges(e1_):
    u0 = arb(e1_)**al; n1 = 600; X, Y, R = [], [], []
    for i in range(n1):
        a_, b_ = u0+(1-u0)*i/n1, u0+(1-u0)*(i+1)/n1; m, r = ((a_+b_)/2).mid(), ((b_-a_)/2).upper()*arb('1.0001'); x = arb(0, r); g, rr, z = (p(arb_poly([m, 1]))(x) for p in (G1, Rp, Zp)); ls = arb(m, r).log()/al
        rv = rr-ls/lu; X.append(al.log()+g.log()+(al-1)*ls-Lm*rv); Y.append(z-Nu*rv); R.append(rv)
    f1 = lambda l: (min(float(z.lower()) for z in l)-1e-12, max(float(z.upper()) for z in l)+1e-12); return f1(X), f1(Y), f1(R)      # 1e-12 covers the conversion to double
etas = ['1e-%d' % j for j in range(4, 13)]; rg = {e: ranges(e) for e in etas}; print('ranges on [1e-8,1]:', rg['1e-8'])
v = {l.split()[0]: l.split()[1] for l in open(RUN+'/var_4194304.txt')}; MG = {o: I(v['MG_'+o])*I('1.00001') for o in 'XYr'}       # the bounds were computed with Lambda, nu replaced by nearby numbers
def pairing(o, x):                              # |int O (h^-h)| for ||h^-h||_1 <= x, V <= VE, int = 0
    i = 'XYr'.index(o); out = []
    for e in etas:
        lo, hi = rg[e][i]; cc = I(max(abs(lo), abs(hi))); l = 1+abs(iv.log(I(e))); out.append(up((I(hi)-I(lo))/2*x+VE*I(e)*(MG[o]*(l+1)+cc)))
    return min(out, key=lambda z: z.b)
res = dict(E0=E0s, E1=E1s, n=n, P=f(P, 8), Q=f(Q, 8), PV=f(PV, 8), QV=f(QV, 8), theta=f(tn, 8), kappa=f(kn, 8), rho=f(rho, 8), Lam12=f(Lh[12], 8), B12=f(Bh[12], 8), Vpm=f(Vpm, 8), VE=f(VE, 8), Vz=f(Vz, 8), rows=[])
for z in ('0', '1e-7', '5e-7', '1e-6', '2e-6', '4e-6', '5e-6', '1e-5', '2e-5', '5e-5', '1e-4'):
    zz = I(z); x, m = min(((up((m+P+Q*b[m])*zz+Q*a[m]*Vz), m) for m in range(0, JM, 5)), key=lambda t: t[0].b)
    er = I('1e-6'); eZ = I('1e-5'); rl = I(rbar.a)-er-pairing('r', x); el = up((zz+e1*x)/(1-e1))
    dL = up((el+Lam*er+pairing('X', x))/rl); dN = up((eZ+nu*er+pairing('Y', x))/rl); dr = up(er+pairing('r', x))
    res['rows'].append(dict(z=z, m=m, dh=f(x, 5), dLam=f(dL, 5), dnu=f(dN, 5), dr=f(dr, 5), Lam=[float(Lam.a)-float(dL.b), float(Lam.b)+float(dL.b)], nu=[float(nu.a)-float(dN.b), float(nu.b)+float(dN.b)]))
    print('z=%s m=%d ||h^-h||_1<=%s  |dLam|<=%s  |dnu|<=%s |dr|<=%s' % (z, m, f(x, 4), f(dL, 4), f(dN, 4), f(dr, 4)))
json.dump(res, open(RUN+'/stability.json', 'w'), indent=1); print('V_pm(h)<=%s V(h^-h)<=%s V(L^h-h)<=%s' % (f(Vpm), f(VE), f(Vz)))
