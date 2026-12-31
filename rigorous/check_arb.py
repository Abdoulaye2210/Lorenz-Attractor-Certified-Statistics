"""Independent check of the certified programs in a second arithmetic: ball arithmetic (Arb, through python-flint), other formulas, other code.
   python3 check_arb.py model.json run_folder [result.json]    (needs w_4096.bin, fine_4096.txt, obs_4096.txt and decay_256.txt in the run folder)
   Part 1: shape of the map.  Part 2: coarse operator with 256 cells.  Part 3: residuals and D for 4096 cells.  Part 4: the integrals for 4096 cells."""
import sys, json, struct, time
from flint import arb, arb_poly, arb_mat, fmpq, fmpq_poly, ctx
ctx.prec = 260
M = json.load(open(sys.argv[1])); RUN = sys.argv[2]; t0 = time.time()
def q(s):                                     # decimal string -> exact rational
    m, e = s.split('e'); a, _, b = m.partition('.'); e = int(e)-len(b); n = int(a+b); return fmpq(n*10**e) if e >= 0 else fmpq(n, 10**(-e))
def poly(c):                                  # sum c_k T_k(2u-1) as an exact polynomial in u
    x = fmpq_poly([-1, 2]); T0, T1 = fmpq_poly([1]), x; s = fmpq_poly([0])
    for k, a in enumerate(c):
        s += q(a)*T0; T0, T1 = T1, 2*x*T1-T0
    return s
disc = int(M.get('disc', 1201)); lu = (arb(disc).sqrt()-11)/2; al = arb(8)/3/lu
G = fmpq_poly([0, 1])*poly(M['f_cheb']); Rp, Zp = poly(M['r_cheb']), poly(M['Z_cheb']); G1, G2, G3 = G.derivative(), G.derivative().derivative(), G.derivative().derivative().derivative()
P = {k: arb_poly(v) for k, v in dict(G=G, G1=G1, G2=G2, G3=G3, R=Rp, Z=Zp).items()}
shift = lambda p, c: p(arb_poly([c, 1]))
def rng(ps, a, b):                            # enclosure of polynomials on [a,b] by the Taylor expansion at the midpoint
    c, r = (a+b)/2, (b-a)/2; x = arb(0, r); return [p(x) for p in (shift(p, c) for p in ps)]
def ev(p, x): return p(arb_poly([x.mid(), 1]))(arb(0, x.rad())) if x.rad() > 0 else p(x)     # value at a ball: Taylor expansion at its midpoint
up = lambda x: float(x.upper()); lo = lambda x: float(x.lower())
def maxup(l): return max(up(x) for x in l)
# --- part 1
n1 = 1500; mn, mx = 1e9, -1e9
for i in range(n1):
    a, b = arb(i)/n1, arb(i+1)/n1; g1, g2 = rng([P['G1'], P['G2']], a, b); u = arb((a+b)/2, (b-a)/2); mn = min(mn, lo(g1)); mx = max(mx, up(al*u*g2+(al-1)*g1))
f = lambda s: ev(P['G'], s**al)-1                 # s > 0
fo = lambda x: f(x) if x > 0 else -f(-x)
print('min G\' >= %.7f   max(alpha u G\'\'+(alpha-1)G\') <= %.7f' % (mn, mx)); print('f(1) =', f(arb(1)).str(18), '  f\'(1) =', (al*P['G1'](arb(1))).str(18), '  G\'(0) =', P['G1'](arb(0)).str(18))
o1, oe = [arb(1)], [f(arb('1e-4'))]
for m in range(13): o1.append(fo(o1[-1])); oe.append(fo(oe[-1]))
print('f^12(1) =', o1[12].str(12), ' f^12(f(1e-4)) =', oe[12].str(12), ' signs ok:', all(bool(x > 0) for x in o1), all(bool(x < 0) for x in oe[:13]))
# --- inverse branch by bisection and Newton in ball arithmetic
def psi(y):                                   # y exact dyadic arb in (-1, f(1)):  u with G(u) = y+1, then s = u^(1/alpha)
    Y = y+1; a, b = arb(0), arb(1)
    for _ in range(12):
        c = (a+b)/2
        if P['G'](c) < Y: a = c
        else: b = c
    u = (a+b)/2
    for _ in range(60):
        un = (u-(P['G'](u)-Y)/P['G1'](u)).mid(); e = abs(float(un-u)); u = un
        if e < 1e-52*max(float(u), 1e-300): break
    r = arb(2)**(-150)*max(float(u), 1e-12)
    assert P['G'](u-r) < Y < P['G'](u+r); return arb(u, r)
f1 = f(arb(1))
# --- part 2
Nc = 256; d = arb(2)/Nc; nodes = [arb(-1)+j*d for j in range(Nc+1)]
pre = [arb(0) if j == 0 else (psi(nodes[j])**(1/al) if nodes[j] < f1 else arb(1)) for j in range(Nc+1)]
def clip(a, b, c, e):                          # length of [a,b] cap [c,e]
    x = (b.min(e)-a.max(c)); return x.max(arb(0))
A = [[arb(0)]*Nc for _ in range(Nc)]
for j in range(Nc):
    for (a, b) in ((pre[j], pre[j+1]), (-pre[Nc-j], -pre[Nc-j-1])):
        i0, i1 = max(0, int((lo(a)+1)*Nc/2)-1), min(Nc-1, int((up(b)+1)*Nc/2)+1)
        for i in range(i0, i1+1): A[j][i] = A[j][i]+clip(a, b, nodes[i], nodes[i+1])/d
A = arb_mat(A); X = arb_mat(Nc, Nc, [1 if i == j else 0 for i in range(Nc) for j in range(Nc)]); S = arb_mat(Nc, Nc+1, [(d if i >= j else -d) for i in range(Nc) for j in range(Nc+1)])
p = [arb(1)/Nc]*Nc; pm = arb_mat(Nc, 1, p)
for _ in range(200): pm = A*pm; pm = arb_mat(Nc, 1, [pm[i, 0].mid() for i in range(Nc)])
old = {int(l.split()[0]): [float(x) for x in l.split()[1:]] for l in open(RUN+'/decay_256.txt') if not l.startswith('#')}; worst = 0
for k in range(1, 41):
    X, S = A*X, A*S; C = max(up(sum((abs(X[i, j]-pm[i, 0]) for i in range(Nc)), arb(0))) for j in range(Nc)); E = max(up(sum((abs(S[i, j]+2*nodes[j]*pm[i, 0]) for i in range(Nc)), arb(0))) for j in range(Nc+1))/2
    C, E = min(C, 1), min(E, 1); worst = max(worst, abs(C-old[k][0]), abs(E-old[k][1]))
    if k % 10 == 0: print('N_c=256 k=%d  C_k %.10f (C program %.10f)  E_k %.10f (%.10f)' % (k, C, old[k][0], E, old[k][1]))
print('coarse operator: largest difference of the bounds, k <= 40: %.1e   time %.0f s' % (worst, time.time()-t0))
# --- part 3
N = 4096; d = arb(2)/N; W = struct.unpack('%dd' % (N+1), open(RUN+'/w_4096.bin', 'rb').read()); w = [arb(x) for x in W]; c = d*sum(w, arb(0))
kv = lambda fn: {l.split()[0]: float(l.split()[1]) for l in open(RUN+'/'+fn)}
fi, ob = kv('fine_4096.txt'), kv('obs_4096.txt'); x = [arb(-1)+j*d for j in range(N+1)]
def wat(s):                                    # value of w at a ball s
    k = min(N-1, max(0, int((float(s.mid())+1)*N/2))); ks = {k, min(N-1, max(0, int((lo(s)+1)*N/2))), min(N-1, max(0, int((up(s)+1)*N/2)))}; v = [w[i]+(w[i+1]-w[i])*(s-x[i])/d for i in ks]; r = v[0]
    for z in v[1:]: r = r.union(z)
    return r
gfun = lambda u: u**(1/al-1)/(al*ev(P['G1'], u)); Tn = []
for j in range(N+1):
    if j == 0 or not (x[j] < f1): Tn.append((arb(0), arb(0))); continue
    u = psi(x[j]); s = u**(1/al); g = gfun(u); Tn.append((g*wat(s), g*wat(-s)))        # right branch at x_j; by symmetry the left branch at -x_j
res = [abs(Tn[j][0]+Tn[N-j][1]-w[j]) for j in range(N+1)]; h = N//2; us = [arb(0)]+[x[k]**al for k in range(h+1, N+1)]
g2 = [arb(0)]+[gfun(u)**2 for u in us[1:]]
def q_and_dq(u):                               # q and dq/ds as functions of u
    g1, gg2, g3 = ev(P['G1'], u), ev(P['G2'], u), ev(P['G3'], u); n = -(al*u*gg2+(al-1)*g1); n1 = -(al*gg2+al*u*g3+(al-1)*gg2); return n, n1, g1, gg2
V1 = V2 = arb(0); e = 1/al-2
for k in range(h):
    sl = abs(w[h+k+1]-w[h+k])/d; V1 += sl*(g2[k+1]-g2[k])
    if k: V1 += abs(w[h+k+1]-2*w[h+k]+w[h+k-1])/d*g2[k]
    a, b = us[k], us[k+1]; Q = lambda u: u**e*q_and_dq(u)[0]/(al**2*ev(P['G1'], u)**3); qb = Q(b); qa = Q(a) if k else arb(0)
    if b < arb(9)/16: var, sq = qb-qa, qb                 # q increasing (part 1 of the C programs); here only used as in the paper
    else:
        n, n1, g1, gg2 = (lambda z: (-(al*arb((a+b)/2, (b-a)/2)*z[1]+(al-1)*z[0]), -((2*al-1)*z[1]+al*arb((a+b)/2, (b-a)/2)*z[2]), z[0], z[1]))(rng([P['G1'], P['G2'], P['G3']], a, b)); u = arb((a+b)/2, (b-a)/2)
        dQ = (e*n/u+n1-3*n*gg2/g1)*u**e/(al**2*g1**3); var = abs(dQ)*(b-a); sq = abs(u**e*n/(al**2*g1**3))
    V2 += w[h+k].max(w[h+k+1])*var+abs(w[h+k+1]-w[h+k])*sq
D = 2*(V1+V2+w[N-1]/d*g2[h])/c; sr = sum((res[j]+res[j+1] for j in range(N)), arb(0))/c; r1, rV = d*d/4*D+d/2*sr, d/2*D+sr
print('N=4096: D %.8f (C program %.8f)  ||xi||_1 %.8e (%.8e)  V(xi) %.8e (%.8e)  time %.0f s' % (up(D), fi['VarD'], up(r1), fi['rho1'], up(rV), fi['Vrho'], time.time()-t0))
# --- part 4: rigorous integration of phi w on every cell by Taylor expansion of order n0, the remainder from the coefficient over the whole piece
from flint import arb_series
ctx.prec = 200; n0 = 9; ctx.cap = n0+1; tot = [arb(0)]*3; eta0 = arb('1e-10')
def comp(p, S):                                # p(S(x)) for a power series S whose constant term may be a ball
    c = S[0].mid(); q = p(arb_poly([c, 1])); X = S-c; r = arb_series([q[q.degree()]])
    for k in range(q.degree()-1, -1, -1): r = r*X+q[k]
    return r
def series(m):                                 # Taylor coefficients of the three observables at the ball m
    s = arb_series([m, 1]); ls = s.log(); u = (ls*al).exp()
    return [comp(P['G1'], u).log()+ls*(al-1)+al.log(), comp(P['R'], u)-ls/lu, comp(P['Z'], u)]
def pieces(k):
    if k >= 200: return [(x[h+k], x[h+k+1])]
    a, b = (eta0 if k == 0 else x[h+k]), x[h+k+1]; l = []
    while a < b:
        c = (a*arb('1.04')).mid(); c = b if not (c < b*arb('0.999')) else c; l.append((a, c)); a = c
    return l
for k in range(h):
    for a, b in pieces(k):
        m, r = (a+b)/2, (b-a)/2; r = r.upper(); m = m.mid(); S0, S1 = series(m), series(arb(m, r)); sl = (w[h+k+1]-w[h+k])/d; l0 = w[h+k]+sl*(m-x[h+k])
        for i in range(3):
            c0 = [l0*S0[i][j]+(sl*S0[i][j-1] if j else 0) for j in range(n0)]; cn = arb(m, r)
            rem = abs((w[h+k]+sl*(cn-x[h+k]))*S1[i][n0]+sl*S1[i][n0-1])*r**n0*2*r
            aa, bb = a-m, b-m; tot[i] = tot[i]+sum((c0[j]*(bb**(j+1)-aa**(j+1))/(j+1) for j in range(n0)), arb(0))+arb(0, rem.upper())
ok = []
for i, nm in enumerate(('logFp', 'r', 'Z')):
    T = 2*tot[i]; ok.append(ob[nm+'_lo'] <= lo(T) and up(T) <= ob[nm+'_hi']); print('%-5s Arb %s   C program [%.12f, %.12f]  inside: %s' % (nm, T.str(15), ob[nm+'_lo'], ob[nm+'_hi'], ob[nm+'_lo'] <= lo(T) and up(T) <= ob[nm+'_hi']))
print('time %.0f s' % (time.time()-t0))
if len(sys.argv) > 3: json.dump(dict(minG1=mn, maxN=mx, coarse_difference=worst, D=up(D), xi1=up(r1), xiV=up(rV), integrals_inside=ok, integrals=[(2*x).str(15) for x in tot], radii=[float((2*x).rad()) for x in tot]), open(sys.argv[3], 'w'), indent=1)
