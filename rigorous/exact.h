/* Test maps with a known density.  Let b >= 2 be an integer, m = b+1, alpha = 1/m, and let f be the odd map with
   H(f(s)) = 2 H(s) - 1 for s > 0, where H is the distribution function of the density c (1-s^2)^b on [-1,1].
   Then f preserves this density, f(0+) = -1, f(1) = 1, and the Lyapunov exponent of f is log 2.  With
     int_0^y (t(2-t))^b dt = y^m P(y),   2 int_0^s (1-t^2)^b dt = s Q(s^2),
   G(u) = 1 + f(u^m) =: y solves  y^m P(y) = s Q(s^2), s = u^m.
   Chart 1 (s <= 1/2): y = u Y,   Y^m P(y) = Q(s^2),          G' = 2m A^b, A = (1-s^2)/(Y (2-y)).
   Chart 2 (s > 1/2):  2-y = w = t X, t = 1-s, X^m P(w) = 2 P(t),  G' = 2m A^b, A = u(1+s)/(X y).
   Observables: r(s) = -log s (exact mean sum_{j<=b} 1/(2j+1)) and Z(s) = s^2 (exact mean 1/(2b+3)). */
#ifndef EXACT_H
#define EXACT_H
static int XM; static I XP[16], XQ[16]; static double XPf[16], XQf[16];
static I iq(long a,long b){ return idiv(ipt((double)a),ipt((double)b)); }          /* a/b, small integers */
static double binom(int n,int k){ double r=1; for(int i=1;i<=k;i++) r=r*(n-k+i)/i; return r; }   /* exact for the sizes used */
static I ipoly(const I*c,int n,I x,int d){ /* d-th derivative of sum_{k<=n} c_k x^k */
  I r=ipt(0); for(int k=n;k>=d;k--){ double f=1; for(int i=0;i<d;i++) f*=k-i; r=iadd(imul(r,x),imuld(c[k],f)); } return r; }
static double fpoly(const double*c,int n,double x){ double r=0; for(int k=n;k>=0;k--) r=r*x+c[k]; return r; }
static double fpolyd(const double*c,int n,double x){ double r=0; for(int k=n;k>=1;k--) r=r*x+k*c[k]; return r; }
static I iroot(I a,int m){ mp_init(); I r; if(!(a.lo>=0)){fprintf(stderr,"iroot\n"); exit(40);}
  mpfr_set_d(M1,a.lo,MPFR_RNDN); mpfr_rootn_ui(M2,M1,m,MPFR_RNDD); r.lo=mpfr_get_d(M2,MPFR_RNDD);
  mpfr_set_d(M1,a.hi,MPFR_RNDN); mpfr_rootn_ui(M2,M1,m,MPFR_RNDU); r.hi=mpfr_get_d(M2,MPFR_RNDU); return r; }
static I ipown(I a,int n){ /* a >= 0 */ I r; double h=1,l=-1; for(int i=0;i<n;i++){ h=h*a.hi; l=l*a.lo; } r.hi=h; r.lo=-l; return r; }
static void exact_setup(void){ int b=XB; XM=b+1; fesetround(FE_UPWARD);
  for(int k=0;k<NC;k++) CF[k]=CR[k]=CZ[k]=ipt(0);
  for(int j=0;j<=b;j++){ long c=(long)binom(b,j); long p2=1L<<(b-j); long sg=(j%2)?-1:1; XP[j]=iq(sg*c*p2,b+1+j); XQ[j]=iq(2*sg*c,2*j+1);
    XPf[j]=(double)(sg*c*p2)/(b+1+j); XQf[j]=(double)(2*sg*c)/(2*j+1); }
  ALPHA=iq(1,XM); INVALPHA=ipt(XM); LU=ipt(1); INVLU=ipt(1);
  int n=2*XM; if(n>=NC){ fprintf(stderr,"beta too large\n"); exit(41);}                 /* Z = u^{2m} = s^2 in Chebyshev polynomials of 2u-1 */
  double sc=1; for(int i=0;i<2*n;i++) sc*=0.5; for(int k=0;k<=n;k++) CZ[k]=ipt((k?2:1)*binom(2*n,n-k)*sc); }
/* sign tests: is y < G(u) (return -1), y > G(u) (return 1), or undecided (0), for y = uY or y = 2-tX */
static int side1(I u,I z,double Y){ I y=imuld(u,Y); if(y.hi>2) return 1; I r=idiv(imul(ipown(ipt(Y),XM),ipoly(XP,XB,y,0)),ipoly(XQ,XB,z,0)); return r.hi<1?-1:(r.lo>1?1:0); }
static int side2(I t,double X){ I w=imuld(t,X); if(w.hi>1.9) return 1; I r=idiv(imul(ipown(ipt(X),XM),ipoly(XP,XB,w,0)),imuld(ipoly(XP,XB,t,0),2.0)); return r.hi<1?-1:(r.lo>1?1:0); }
typedef struct { int chart; I y, YX; } XPT;                          /* y = G(u) and Y (chart 1) or X (chart 2) at a point u */
static XPT exact_pt(double u){ XPT r; I U=ipt(u); I s=ipown(U,XM); r.chart = (s.hi<=0.5)?1:2; int m=XM;
  if(r.chart==1){ I z=imul(s,s); double c=fpoly(XQf,XB,0.5*(z.lo+z.hi)), Y=pow(c/XPf[0],1.0/m);
    for(int it=0;it<100;it++){ double p=fpoly(XPf,XB,u*Y), d=(m*log(Y)+log(p)-log(c))/(m/Y+u*fpolyd(XPf,XB,u*Y)/p); Y-=d; if(fabs(d)<1e-15*Y) break; }   /* Newton, floating point */
    double lo=Y,hi=Y,st=4e-16*Y; int k; for(k=0;k<60;k++){ if(side1(U,z,lo)==-1) break; lo-=st; st*=2; } if(k==60){fprintf(stderr,"exact_pt lo\n");exit(42);}
    st=4e-16*Y; for(k=0;k<60;k++){ if(side1(U,z,hi)==1) break; hi+=st; st*=2; } if(k==60){fprintf(stderr,"exact_pt hi\n");exit(43);}
    r.YX=iv(lo,hi); r.y=imul(U,r.YX); }
  else { I t=isub(ipt(1.0),s); if(t.lo<0) t.lo=0; if(u==1.0) t=ipt(0.0); double tf=0.5*(t.lo+t.hi); double c=2*fpoly(XPf,XB,tf), X=pow(2.0,1.0/m);
    for(int it=0;it<100;it++){ double p=fpoly(XPf,XB,tf*X), d=(m*log(X)+log(p)-log(c))/(m/X+tf*fpolyd(XPf,XB,tf*X)/p); X-=d; if(fabs(d)<1e-15*X) break; }
    double lo=X,hi=X,st=4e-16*X; int k; for(k=0;k<60;k++){ if(side2(t,lo)==-1) break; lo-=st; st*=2; } if(k==60){fprintf(stderr,"exact_pt lo2\n");exit(44);}
    st=4e-16*X; for(k=0;k<60;k++){ if(side2(t,hi)==1) break; hi+=st; st*=2; } if(k==60){fprintf(stderr,"exact_pt hi2\n");exit(45);}
    r.YX=iv(lo,hi); r.y=isub(ipt(2.0),imul(t,r.YX)); if(r.y.hi>2) r.y.hi=2; if(u==1.0) r.y=ipt(2.0); }
  return r; }
static GV exact_eval(I u){ GV v; memset(&v,0,sizeof(v)); v.u=u; int m=XM, b=XB;
  if(u.lo<0) u.lo=0; if(u.hi>1) u.hi=1;
  XPT pa=exact_pt(u.lo), pb=(u.lo==u.hi)?pa:exact_pt(u.hi); I y=iv(pa.y.lo,pb.y.hi); v.G0=y; double md=m;
  I s=ipown(u,m), sp=imuld(ipown(u,m-1),md), spp=imuld(ipown(u,m-2),md*(m-1)), z=imul(s,s), ssp=imuld(imul(s,sp),2.0), s2=imuld(iadd(imul(sp,sp),imul(s,spp)),2.0);  /* ssp=(s^2)', s2=(s^2)'' */
  if(s.hi<=0.75){ I Q0=ipoly(XQ,b,z,0),Q1=idiv(ipoly(XQ,b,z,1),Q0),Q2=idiv(ipoly(XQ,b,z,2),Q0); I P0=ipoly(XP,b,y,0),P1=idiv(ipoly(XP,b,y,1),P0),P2=isub(idiv(ipoly(XP,b,y,2),P0),imul(P1,P1));
    I Y=iroot(idiv(Q0,P0),m); if(pa.chart==1&&u.lo==u.hi) Y=pa.YX; I w=isub(ipt(2.0),y), oz=isub(ipt(1.0),z); I A=idiv(oz,imul(Y,w)); I im=iq(1,m);
    v.G1=imuld(ipown(A,b),2.0*m);
    I L1=imul(Q1,ssp), YY1=imul(im,isub(L1,imul(P1,v.G1))); I LA1=iadd(isub(ineg(idiv(ssp,oz)),YY1),idiv(v.G1,w)); v.G2=imuld(imul(v.G1,LA1),b);
    I L2=iadd(imul(isub(Q2,imul(Q1,Q1)),imul(ssp,ssp)),imul(Q1,s2)); I YY2=imul(im,isub(isub(L2,imul(P2,imul(v.G1,v.G1))),imul(P1,v.G2))); I q=idiv(ssp,oz), g=idiv(v.G1,w);
    I LA2=iadd(iadd(isub(isub(ineg(idiv(s2,oz)),imul(q,q)),YY2),idiv(v.G2,w)),imul(g,g)); I bl=imuld(LA1,b); v.G3=imul(v.G1,iadd(imul(bl,bl),imuld(LA2,b))); }
  else { I t=isub(ipt(1.0),s); if(t.lo<0) t.lo=0; I w=isub(ipt(2.0),y); if(w.lo<0) w.lo=0; I Pt=ipoly(XP,b,t,0),Pt1=idiv(ipoly(XP,b,t,1),Pt),Pt2=isub(idiv(ipoly(XP,b,t,2),Pt),imul(Pt1,Pt1));
    I Pw=ipoly(XP,b,w,0),Pw1=idiv(ipoly(XP,b,w,1),Pw),Pw2=isub(idiv(ipoly(XP,b,w,2),Pw),imul(Pw1,Pw1)); I X=iroot(idiv(imuld(Pt,2.0),Pw),m); if(pa.chart==2&&u.lo==u.hi) X=pa.YX;
    I os=iadd(ipt(1.0),s), im=iq(1,m); I A=idiv(imul(u,os),imul(X,y)); v.G1=imuld(ipown(A,b),2.0*m);
    I iu=iinv_pos(u), e=idiv(sp,os), g=idiv(v.G1,y); I XX1=imul(im,isub(imul(Pw1,v.G1),imul(Pt1,sp))); I LA1=isub(isub(iadd(iu,e),XX1),g); v.G2=imuld(imul(v.G1,LA1),b);
    I XX2=imul(im,iadd(isub(isub(imul(Pt2,imul(sp,sp)),imul(Pt1,spp)),imul(Pw2,imul(v.G1,v.G1))),imul(Pw1,v.G2)));
    I LA2=iadd(isub(isub(isub(iadd(ineg(imul(iu,iu)),idiv(spp,os)),imul(e,e)),XX2),idiv(v.G2,y)),imul(g,g)); I bl=imuld(LA1,b); v.G3=imul(v.G1,iadd(imul(bl,bl),imuld(LA2,b))); }
  return v; }
static double exact_G_float(double u){ if(u>=1) return 2; XPT r=exact_pt(u); return 0.5*r.y.lo+0.5*r.y.hi; }
static double exact_G1_float(double u){ if(u>1) u=1; GV v=exact_eval(ipt(u)); return 0.5*v.G1.lo+0.5*v.G1.hi; }
#endif
