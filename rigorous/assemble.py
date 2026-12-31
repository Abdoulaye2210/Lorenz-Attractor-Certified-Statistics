"""Rigorous assembly of the a posteriori bounds (interval arithmetic with mpmath.iv, outward rounding).
   python3 assemble.py ly_... decay_... fine_... obs_...   -> certified.json and certified_<N_c>_<N>.json"""
import sys, json
from mpmath import iv, mp, mpf
from outward import lo, hi
iv.dps = 30
def up(x):   # an interval's upper end as interval point
    return iv.mpf(x).b
def readkv(fn):
    d={}
    for line in open(fn):
        if line.strip() and not line.startswith('#'):
            k,v=line.split()[:2]; d[k]=v
    return d
LYF, DECF, FINEF, OBSF = sys.argv[1:5]
Nc=int(DECF.split('_')[1].split('.')[0])
# --- Lasota-Yorke constants (upper bounds) ---
Lam={0:iv.mpf(1)}; B={0:iv.mpf(0)}
for line in open(LYF):
    if line.startswith('#'): continue
    p,lam,bb=line.split()[:3]; Lam[int(p)]=iv.mpf(lam); B[int(p)]=iv.mpf(bb)
R=max(Lam)
def ab(j):
    q,p=divmod(j,R)
    a=Lam[p]*Lam[R]**q
    b=B[p]+Lam[p]*B[R]*(1-Lam[R]**q)/(1-Lam[R])
    return iv.mpf(a.b), iv.mpf(b.b)
JM=4000
A=[None]*(JM+1); Bv=[None]*(JM+1)
for j in range(JM+1): A[j],Bv[j]=ab(j)
# --- coarse decay ---
C={}; E={}
for line in open(DECF):
    if line.startswith('#'): continue
    k,c,e=line.split(); C[int(k)]=iv.mpf(c); E[int(k)]=iv.mpf(e)
nmaxC=max(C)
dc=iv.mpf(2)/Nc
def Al_Bl(l):
    if l==0: return iv.mpf(1), iv.mpf(0)
    sA=iv.mpf(0); sB=iv.mpf(0)
    for j in range(l):
        sA+=C[l-1-j]*(Bv[j]+Bv[j+1]); sB+=C[l-1-j]*(A[j]+A[j+1])
    return C[l]+dc/2*sA, dc/2*sB
# sharper bounds for functions of bounded variation: theta'_l, kappa'_l
def Al_Bl_new(l):
    if l==0: return iv.mpf(0), iv.mpf(1)
    sA=Bv[l]; sB=A[l]
    for j in range(l): sA+=C[l-1-j]*Bv[j]; sB+=C[l-1-j]*A[j]
    return dc/2*sA, E[l]+dc/2*sB
def upi(x): return iv.mpf(x.b)
def weighted(th,ka,n):      # norm |.|_1+tau V with M^T (1,tau)^T <= rho (1,tau)^T, and K0 = max_{l<n} max(1+tau b_l, a_l)
    an,bn=A[n],Bv[n]; rho=upi((th+an)/2+((th-an)**2/4+ka*bn)**0.5); tau=upi((rho-iv.mpf(th.a))/iv.mpf(bn.a))
    r=upi(iv.mpf([max((th+tau*bn).b,(ka/tau+an).b)]*2)); K0=max(max((1+tau*Bv[l]).b,A[l].b) for l in range(n))
    return r,tau,iv.mpf(K0)
best=None
for n in range(4, nmaxC+1):
    An,Bn=Al_Bl(n); an,bn=A[n],Bv[n]
    det=(1-An)*(1-an)-Bn*bn
    if not (An.b<1 and an.b<1 and det.a>0): continue
    m11=(1-an)/det; m12=Bn/det; m21=bn/det; m22=(1-An)/det
    SA=iv.mpf(0); SB=iv.mpf(0); Sa=iv.mpf(0); Sb=iv.mpf(0)
    for l in range(n):
        Al,Bl=Al_Bl(l)
        if Al.b>=1: Al,Bl=iv.mpf(1),iv.mpf(0)
        SA+=Al; SB+=Bl; Sa+=A[l]; Sb+=Bv[l]
    P=SA*m11+SB*m21; Q=SA*m12+SB*m22
    PV=Sb*m11+Sa*m21; QV=Sb*m12+Sa*m22
    rho=(An+an)/2+((An-an)**2/4+Bn*bn)**0.5
    rec=dict(n=n,An=An,Bn=Bn,an=an,bn=bn,rho=rho,P=P,Q=Q,PV=PV,QV=QV)
    if best is None or P.b+Q.b < best['P'].b+best['Q'].b: best=rec
if best is None: print("decay lemma fails"); sys.exit(1)
P,Q,PV,QV=best['P'],best['Q'],best['PV'],best['QV']
fine=readkv(FINEF); obs=readkv(OBSF)
rho1=iv.mpf(fine['rho1']); Vrho=iv.mpf(fine['Vrho']); supw=iv.mpf(fine['supw']); Vw=iv.mpf(fine['Vw'])
c=iv.mpf([fine['c_lo'],fine['c_hi']])
# --- epsilon: choose smoothing length m ---
bestm=None
for m in range(0,JM+1,5):
    eps=(m+P+Q*Bv[m])*rho1+Q*A[m]*Vrho
    if bestm is None or eps.b<bestm[1].b: bestm=(m,eps)
m,eps=bestm
# --- decay in the weighted norm, old and sharper version; sums for functions of bounded variation
n=best['n']; rho_w,tau_w,K_w=weighted(best['An'],best['Bn'],n)
bn2=None
for nn in range(4,nmaxC+1):
    th,ka=Al_Bl_new(nn); det=(1-th)*(1-A[nn])-ka*Bv[nn]
    if not (th.b<1 and A[nn].b<1 and det.a>0): continue
    r,t,K=weighted(upi(th),upi(ka),nn); rate=upi(r**(iv.mpf(1)/nn))
    if r.b<1 and (bn2 is None or rate.b<bn2['rate'].b): bn2=dict(n=nn,th=upi(th),ka=upi(ka),r=r,tau=t,K=K,rate=rate)
n2=bn2['n']; new=[Al_Bl_new(l) for l in range(n2+1)]
Ps=sum((x[0] for x in new[:n2]),iv.mpf(0))+P*new[n2][0]+Q*Bv[n2]; Qs=sum((x[1] for x in new[:n2]),iv.mpf(0))+P*new[n2][1]+Q*A[n2]
# V(h-w~) and sup h
Sa_m=sum((A[k] for k in range(m)), iv.mpf(0)); Sb_m=sum((Bv[k] for k in range(m)), iv.mpf(0))
psiL1=rho1; psiV=A[m]*Vrho+Bv[m]*rho1
Vdiff=Sa_m*Vrho+Sb_m*rho1+PV*psiL1+QV*psiV
supdiff=Vdiff/2; suph=supw+supdiff
eta=iv.mpf(obs['eta'])
out={}
def obsint(name,S,positive):
    I=iv.mpf([obs[name+'_lo'],obs[name+'_hi']])/c
    Phi=iv.mpf(obs[name+'_sup'])
    err=Phi*eps
    x0=I.a-err.b; x1=I.b+err.b+(2*suph*S).b
    if not positive: x0=x0-(2*suph*S).b
    return iv.mpf([x0.a,x1.b])
lam=obsint('logFp',iv.mpf(obs['S1']),True)
rbar=obsint('r',iv.mpf(obs['S2']),True)
zint=obsint('Z',iv.mpf(obs['S3']),False)
lam1=lam/rbar; nuz=zint/rbar
lam3=-iv.mpf(41)/3-lam1; dky=2+lam1/(-lam3)
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
from mpmath.libmp import to_str
def _lo(x): return to_str(x._mpi_[0],40)
def _hi(x): return to_str(x._mpi_[1],40)
def s(x,d=12):
    q=Decimal(1).scaleb(-d)
    return "[%s, %s]"%(Decimal(_lo(x)).quantize(q,rounding=ROUND_FLOOR),Decimal(_hi(x)).quantize(q,rounding=ROUND_CEILING))
def u(x,sig=7):
    v=Decimal(_hi(x)); e=v.adjusted(); return str(v.quantize(Decimal(1).scaleb(e-sig+1),rounding=ROUND_CEILING))
print("LY: R=%d Lambda_R<=%s B_R<=%s"%(R,u(Lam[R]),u(B[R])))
print("decay lemma: N_c=%d n=%d theta_n<=%s kappa_n<=%s a_n<=%s b_n<=%s rho(M)<=%s"%(Nc,best['n'],u(best['An']),u(best['Bn']),u(best['an']),u(best['bn']),u(best['rho'])))
print("P<=%s Q<=%s P_V<=%s Q_V<=%s"%(u(P),u(Q),u(PV),u(QV)))
print("weighted norm: rho<=%s per %d steps, tau=%s K0<=%s ; sharper: n=%d theta'<=%s kappa'<=%s rho<=%s tau=%s K0<=%s rate per step<=%s ; P*<=%s Q*<=%s"%(u(rho_w),n,u(tau_w),u(K_w),n2,u(bn2['th']),u(bn2['ka']),u(bn2['r']),u(bn2['tau']),u(bn2['K']),u(bn2['rate']),u(Ps),u(Qs)))
print("||xi||_1<=%s V(xi)<=%s ; smoothing m=%d a_m<=%s b_m<=%s"%(u(rho1),u(Vrho),m,u(A[m]),u(Bv[m])))
print("||h - w||_1 <= eps = %s"%u(eps))
print("V(h - w) <= %s ; sup h <= %s"%(u(Vdiff),u(suph,10)))
print("lambda(f)        in", s(lam))
print("rbar             in", s(rbar))
print("int Z h          in", s(zint))
print("lambda1=lam/rbar in", s(lam1))
print("nu(z)=intZh/rbar in", s(nuz))
print("lambda3          in", s(lam3))
print("Kaplan-Yorke     in", s(dky))
upstr=hi       # upper ends rounded up, lower ends rounded down
res=dict(rho_w=upstr(rho_w),tau_w=upstr(tau_w),K_w=upstr(K_w),n2=n2,th2=upstr(bn2['th']),ka2=upstr(bn2['ka']),rho2=upstr(bn2['r']),tau2=upstr(bn2['tau']),K2=upstr(bn2['K']),rate2=upstr(bn2['rate']),Ps=upstr(Ps),Qs=upstr(Qs),
  theta_new=[float(x[0].b) for x in new],kappa_new=[float(x[1].b) for x in new],N=int(FINEF.split('_')[1].split('.')[0]),LamR=hi(Lam[R]),BR=hi(B[R]),Lam1=hi(Lam[1]),B1=hi(B[1]),VarD=fine['VarD'],maxres=fine['maxres'],supw=fine['supw'],Vw=fine['Vw'],obs={k:obs[k] for k in obs},R=R,Nc=Nc,n=best['n'],An=hi(best['An']),Bn=hi(best['Bn']),an=hi(best['an']),bn=hi(best['bn']),rho=hi(best['rho']),P=hi(P),Q=hi(Q),PV=hi(PV),QV=hi(QV),
  rho1=hi(rho1),Vrho=hi(Vrho),m=m,am=hi(A[m]),bm=hi(Bv[m]),eps=hi(eps),Vdiff=hi(Vdiff),suph=hi(suph),
  lam=[lo(lam),hi(lam)],rbar=[lo(rbar),hi(rbar)],zint=[lo(zint),hi(zint)],lam1=[lo(lam1),hi(lam1)],nuz=[lo(nuz),hi(nuz)],lam3=[lo(lam3),hi(lam3)],dky=[lo(dky),hi(dky)])
for fn in ('certified.json','certified_%d_%d.json'%(Nc,res['N'])): json.dump(res,open(fn,'w'),indent=1)
