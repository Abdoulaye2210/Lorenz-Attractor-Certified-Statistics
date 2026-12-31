/* The explicit Lorenz-like maps of the paper, with rigorous enclosures.  The file named by the environment variable MODEL
   (default ../model/model_28.00.json) contains either
     f_cheb, r_cheb, Z_cheb, disc : the fitted maps; lambda_u = (-11+sqrt(disc))/2, disc = 81+40 rho (1201 for rho = 28), or
     exact_beta                   : the test map with density proportional to (1-s^2)^beta, see exact.h.
   The environment variable INFLATE="e0 e1 e2" widens the enclosures of G, G', G'' by e0, e1, e2: the bounds then hold for
   every map -1+H(s^alpha) with |H-G|<=e0, |H'-G'|<=e1, |H''-G''|<=e2.
   s in (0,1]:  u = s^alpha,  t = 2u-1,
   f(s) = -1 + u*S(t),  S(t)=sum_{k<N} c_k T_k(t)
   r(s) = -(1/lambda_u) log s + R(t),  R(t)=sum_{k<N} d_k T_k(t)
   lambda_u = (-11+sqrt(1201))/2, alpha = (8/3)/lambda_u.  f odd, r even. */
#ifndef MODEL_H
#define MODEL_H
#include "dia.h"
#define NC 32
static I CF[NC], CR[NC], CZ[NC], CFd[NC], CFdd[NC], CFddd[NC], CFdddd[NC], CRd[NC], CRdd[NC], CRddd[NC], CZd[NC], CZdd[NC], CZddd[NC];
static I ALPHA, INVALPHA, INVLU, LU;
static int XB=0;                       /* beta of the test map, 0 for the fitted maps */
static double INF0=0,INF1=0,INF2=0;   /* inflation of the enclosures of G, G', G'' */
static double MS0,MS1,MS2,MS3,MS4, MR0,MR1,MR2,MR3, MZ0,MZ1,MZ2,MZ3;  /* sup over [-1,1] of |S^(k)|,|R^(k)|,|Z^(k)| (d/dt), via sum of |Chebyshev coefficients| */
/* Chebyshev derivative coefficients (rigorous, interval arithmetic): if S=sum c_k T_k then S'=sum c'_k T_k */
static void cheb_der(const I*c, I*d, int n){
  for(int k=0;k<n;k++) d[k]=ipt(0);
  if(n<2) return;
  d[n-1]=ipt(0); if(n>=2) d[n-2]=imuld(c[n-1],2.0*(n-1));
  for(int k=n-3;k>=0;k--) d[k]=iadd(d[k+2], imuld(c[k+1],2.0*(k+1)));
  d[0]=imuld(d[0],0.5);
}
static I clen(const I*c,int n,I t){ I b1=ipt(0),b2=ipt(0),t2=imuld(t,2.0);
  for(int k=n-1;k>=1;k--){ I b0=isub(iadd(c[k],imul(t2,b1)),b2); b2=b1; b1=b0; }
  return isub(iadd(c[0],imul(t,b1)),b2); }

/* Floating-point Clenshaw at a point t (double, |t|<=1) with a rigorous running error bound.
   For the computed recurrence b_k = c_k + 2t b_{k+1} - b_{k+2} + eta_k, the error of the final value is
   sum_{k>=1} T_k(t) eta_k + eta_0, hence bounded by sum |eta_k| (|T_k|<=1). Coefficient uncertainty
   (interval coefficients) adds sum_k wid(c_k). All operations run in FE_UPWARD; each has error <= ulp <= 2^-52 |result|. */
static const double ULPF=2.220446049250313e-16*1.0000001; /* 2^-52, slightly inflated */
static I clen_pt(const I*c,int n,double t){
  double b1=0,b2=0,E=0,cw=0;
  for(int k=n-1;k>=1;k--){ double ck=0.5*c[k].lo+0.5*c[k].hi; cw+=c[k].hi-c[k].lo;
    double p=(2.0*t)*b1; double q=ck+p; double b0=q-b2;
    E+= ULPF*(fabs(p)+fabs(q)+fabs(b0)) + 1e-300; b2=b1; b1=b0; }
  double c0=0.5*c[0].lo+0.5*c[0].hi; cw+=c[0].hi-c[0].lo;
  double p=t*b1, q=c0+p, S=q-b2; E+= ULPF*(fabs(p)+fabs(q)+fabs(S)) + 1e-300;
  /* midpoint rounding of coefficients: |ck - mid| <= wid, included in cw */
  E=E+cw; E=E*1.0000001;
  I r; r.hi=S+E; r.lo=-((-S)+E); return r; }
/* enclosure of S over interval T: midpoint value (running error) +- radius*sup|S'| */
static I S_iv(const I*c,double Mder,I T){
  double m=0.5*T.lo+0.5*T.hi; if(m<-1)m=-1; if(m>1)m=1;
  I cm=clen_pt(c,NC,m); double rad=fmax(T.hi-m,m-T.lo); if(rad<0) rad=0;
  return iwiden(cm, rad*Mder); }
static void exact_setup(void);          /* exact.h */
static void model_load(const char*unused){ (void)unused;
  const char*path=getenv("MODEL"); if(!path) path="../model/model_28.00.json";
  { const char*e=getenv("INFLATE"); if(e){ int m=fegetround(); fesetround(FE_UPWARD); if(sscanf(e,"%lf %lf %lf",&INF0,&INF1,&INF2)!=3){ fprintf(stderr,"INFLATE\n"); exit(1);} fesetround(m); printf("inflated enclosures: %g %g %g\n",INF0,INF1,INF2); } }
  FILE*fp=fopen(path,"r"); if(!fp){perror(path); exit(1);} char buf[200000]; size_t n=fread(buf,1,sizeof(buf)-1,fp); buf[n]=0; fclose(fp);
  { char*x=strstr(buf,"\"exact_beta\""); if(x){ x=strchr(x,':'); XB=atoi(x+1); } }
  long disc=1201; { char*x=strstr(buf,"\"disc\""); if(x){ x=strchr(x,':'); disc=atol(x+1); } }
  if(!XB){
  const char* keys[3]={"\"f_cheb\"","\"r_cheb\"","\"Z_cheb\""}; I* dst[3]={CF,CR,CZ};
  for(int q=0;q<3;q++){ char*p=strstr(buf,keys[q]); p=strchr(p,'[');
    for(int k=0;k<NC;k++){ p=strchr(p,'"')+1; char*e=strchr(p,'"'); char tmp[64]; memcpy(tmp,p,e-p); tmp[e-p]=0; dst[q][k]=istr(tmp); p=e+1; } } }
  /* constants: lambda_u=(-11+sqrt(1201))/2 and alpha=(8/3)/lambda_u, enclosed with directed rounding */
  mpfr_t a,b,c; mpfr_inits2(300,a,b,c,(mpfr_ptr)0);
  mpfr_set_ui(a,disc,MPFR_RNDN); mpfr_sqrt(a,a,MPFR_RNDD); mpfr_sub_ui(a,a,11,MPFR_RNDD); mpfr_div_ui(a,a,2,MPFR_RNDD); /* lambda_u lower */
  mpfr_set_ui(b,disc,MPFR_RNDN); mpfr_sqrt(b,b,MPFR_RNDU); mpfr_sub_ui(b,b,11,MPFR_RNDU); mpfr_div_ui(b,b,2,MPFR_RNDU); /* lambda_u upper */
  LU.lo=mpfr_get_d(a,MPFR_RNDD); LU.hi=mpfr_get_d(b,MPFR_RNDU);
  mpfr_ui_div(c,1,b,MPFR_RNDD); INVLU.lo=mpfr_get_d(c,MPFR_RNDD); mpfr_ui_div(c,1,a,MPFR_RNDU); INVLU.hi=mpfr_get_d(c,MPFR_RNDU);
  mpfr_set_ui(c,8,MPFR_RNDN); mpfr_div_ui(c,c,3,MPFR_RNDD); mpfr_div(c,c,b,MPFR_RNDD); ALPHA.lo=mpfr_get_d(c,MPFR_RNDD);   /* alpha lower */
  mpfr_set_ui(c,8,MPFR_RNDN); mpfr_div_ui(c,c,3,MPFR_RNDU); mpfr_div(c,c,a,MPFR_RNDU); ALPHA.hi=mpfr_get_d(c,MPFR_RNDU);   /* alpha upper */
  mpfr_set_ui(c,3,MPFR_RNDN); mpfr_mul(c,c,a,MPFR_RNDD); mpfr_div_ui(c,c,8,MPFR_RNDD); INVALPHA.lo=mpfr_get_d(c,MPFR_RNDD); /* 1/alpha = 3 lambda_u/8 */
  mpfr_set_ui(c,3,MPFR_RNDN); mpfr_mul(c,c,b,MPFR_RNDU); mpfr_div_ui(c,c,8,MPFR_RNDU); INVALPHA.hi=mpfr_get_d(c,MPFR_RNDU);
  mpfr_clears(a,b,c,(mpfr_ptr)0);
  if(XB) exact_setup();
  cheb_der(CF,CFd,NC); cheb_der(CFd,CFdd,NC); cheb_der(CFdd,CFddd,NC); cheb_der(CFddd,CFdddd,NC);
  cheb_der(CR,CRd,NC); cheb_der(CRd,CRdd,NC); cheb_der(CRdd,CRddd,NC);
  cheb_der(CZ,CZd,NC); cheb_der(CZd,CZdd,NC); cheb_der(CZdd,CZddd,NC);
  /* sup over [-1,1] of |sum a_k T_k| <= sum |a_k| (rounded upward) */
  MS0=MS1=MS2=MS3=MS4=MR0=MR1=MR2=MR3=MZ0=MZ1=MZ2=MZ3=0;
  for(int k=0;k<NC;k++){ MS0+=imag(CF[k]); MS1+=imag(CFd[k]); MS2+=imag(CFdd[k]); MS3+=imag(CFddd[k]); MS4+=imag(CFdddd[k]);
    MR0+=imag(CR[k]); MR1+=imag(CRd[k]); MR2+=imag(CRdd[k]); MR3+=imag(CRddd[k]);
    MZ0+=imag(CZ[k]); MZ1+=imag(CZd[k]); MZ2+=imag(CZdd[k]); MZ3+=imag(CZddd[k]); }
}
/* ---------------- evaluation in the variable u = s^alpha in [0,1] ---------------- */
static inline I t_of_u(I u){ I t=isub(imuld(u,2.0),ipt(1.0)); if(t.lo<-1)t.lo=-1; if(t.hi>1)t.hi=1; return t; }
typedef struct { I u, S, St, Stt, Sttt, G0, G1, G2, G3; } GV;
/* G(u)=u S(2u-1) and derivatives, enclosed over an interval u (subset of [0,1]) */
static GV exact_eval(I u);            /* exact.h */
static GV Geval(I u){ GV v; if(XB) return exact_eval(u); v.u=u; I t=t_of_u(u);
  v.S=S_iv(CF,MS1,t); v.St=S_iv(CFd,MS2,t); v.Stt=S_iv(CFdd,MS3,t); v.Sttt=S_iv(CFddd,MS4,t);
  I u2=imuld(u,2.0);
  v.G0=imul(u,v.S);
  v.G1=iadd(v.S, imul(u2,v.St));                              /* S + 2u S_t        */
  v.G2=iadd(imuld(v.St,4.0), imul(imuld(u,4.0),v.Stt));       /* 4S_t + 4u S_tt    */
  v.G3=iadd(imuld(v.Stt,12.0), imul(imuld(u,8.0),v.Sttt));    /* 12S_tt + 8u S_ttt */
  if(INF0>0 || INF1>0 || INF2>0){ /* every H with H(0)=0 in the neighbourhood: |H(u)-G(u)| <= min(e0, e1 u) */
    double w=fmin(INF0,INF1*u.hi); v.G0=iwiden(v.G0,w); if(v.G0.lo<0) v.G0.lo=0; v.G1=iwiden(v.G1,INF1); v.G2=iwiden(v.G2,INF2); }
  return v; }
/* u = s^alpha and s = u^(1/alpha) for intervals in [0,1] */
static inline I u_of_s(I s){ return ipow01(s,ALPHA); }
static inline I s_of_u(I u){ return ipow01(u,INVALPHA); }
/* F(s) = -1 + G(u) for s in (0,1]: point/interval enclosure (F increasing, so use endpoints) */
static inline I Fpt(double s){ if(s==0) return ipt(-1.0); GV v=Geval(u_of_s(ipt(s))); return iadd(ipt(-1.0),v.G0); }
static inline I Fiv(I s){ I a=Fpt(s.lo), b=Fpt(s.hi); I r={a.lo,b.hi}; return r; }
/* odd extension f on [-1,1]\{0}: x>0 -> F(x); x<0 -> -F(-x). Interval must not contain 0. */
static inline I fiv(I x){ if(x.lo>0) return Fiv(x); if(x.hi<0) return ineg(Fiv(ineg(x)));
  fprintf(stderr,"fiv: interval contains 0 [%g,%g]\n",x.lo,x.hi); exit(7); }
/* g = 1/F' on (0,1] as a function of (s,u):  g = s/(alpha u G1(u)); at s=0 the limit is 0 */
static inline I g_su(I s, I u, I G1){ return idiv(s, imul(imul(ALPHA,u),G1)); }
static inline I g_point(double s){ if(s==0) return ipt(0.0); I S=ipt(s); I u=u_of_s(S); GV v=Geval(u); return g_su(S,u,v.G1); }
/* g is increasing on (0,1] (verified separately: F''<0). For |y| in an interval: sup and inf via endpoints. */
static inline double gsup_abs(I y){ double a=fmax(fabs(y.lo),fabs(y.hi)); return g_point(a).hi; }
static inline double ginf_abs(I y){ double a = (y.lo>0)? y.lo : ((y.hi<0)? -y.hi : 0.0); return g_point(a).lo; }
/* g'(s) = -(alpha u G2 + (alpha-1) G1)/(alpha u G1^2), a function of u only; odd extension in y */
static inline I gprime_u(I u, GV v){ I num=iadd(imul(imul(ALPHA,u),v.G2), imul(isub(ALPHA,ipt(1.0)),v.G1));
  return ineg(idiv(num, imul(imul(ALPHA,u),imul(v.G1,v.G1)))); }
/* sup of |g'| over |y| in [a,b] subset (0,1], subdividing in u */
static double gprime_abs_sup(double a, double b, int nsub){
  I ua=u_of_s(ipt(a)), ub=u_of_s(ipt(b)); double lo=ua.lo, hi=ub.hi, m=0;
  for(int i=0;i<nsub;i++){ double x0=lo+(hi-lo)*i/nsub, x1=(i==nsub-1)?hi:lo+(hi-lo)*(i+1)/nsub; if(x1>1)x1=1; if(x0<0)x0=0;
    I u=iv(x0,x1); if(u.lo<=0){ fprintf(stderr,"gprime_abs_sup near 0\n"); exit(8);} GV v=Geval(u); m=fmax(m,imag(gprime_u(u,v))); }
  return m; }
/* ---------------- verified inverse of the right branch ----------------
   For Y=y+1 in (0, G(1)], solve G(u)=Y. Returns enclosure of s=u^(1/alpha). */
static double exact_G_float(double u), exact_G1_float(double u);
static double G_float(double u){ if(XB) return exact_G_float(u); double t=2*u-1; double b1=0,b2=0; for(int k=NC-1;k>=1;k--){ double c=0.5*CF[k].lo+0.5*CF[k].hi; double b0=c+2*t*b1-b2; b2=b1; b1=b0; }
  double c0=0.5*CF[0].lo+0.5*CF[0].hi; return u*(c0+t*b1-b2); }
static double G1_float(double u){ if(XB) return exact_G1_float(u); double t=2*u-1; double b1=0,b2=0; for(int k=NC-1;k>=1;k--){ double c=0.5*CFd[k].lo+0.5*CFd[k].hi; double b0=c+2*t*b1-b2; b2=b1; b1=b0; }
  double c0=0.5*CFd[0].lo+0.5*CFd[0].hi; double St=c0+t*b1-b2; return G_float(u)/u + 2*u*St; }
static inline I G_point(double u){ GV v=Geval(ipt(u)); return v.G0; }
static I u_solve(I Y){ /* enclosure of u with G(u) in Y (Y subset (0,G(1)]) */
  double target=0.5*Y.lo+0.5*Y.hi; double u=target/1.2; if(u>1)u=1; if(u<1e-300) u=1e-300;
  for(int it=0;it<200;it++){ double gu=G_float(u)-target; double d=G1_float(u); double un=u-gu/d; if(un<=0) un=u*0.5; if(un>1) un=1; if(fabs(un-u)<=1e-17*u){u=un;break;} u=un; }
  double ul=u, uh=u, step=fmax(u*4e-16,1e-300);
  for(int k=0;k<200;k++){ I gl=G_point(ul); if(gl.hi<Y.lo) break; ul-=step; step*=2; if(ul<=0){ul=0;break;} }
  step=fmax(u*4e-16,1e-300);
  for(int k=0;k<200;k++){ if(uh>=1){uh=1;break;} I gh=G_point(uh); if(gh.lo>Y.hi) break; uh+=step; step*=2; if(uh>1) uh=1; }
  if(uh>=1){ I g1=G_point(1.0); if(!(g1.lo>=Y.hi)) { /* Y may reach G(1): only allowed if Y<=G(1) */ if(g1.hi<Y.lo){fprintf(stderr,"u_solve: Y above range\n"); exit(9);} } }
  return iv(ul,uh); }
/* psi_+ : y in (-1, F(1)] -> s in (0,1]; interval version (monotone). Values y<=-1 map to 0, y>=F(1) clamp to 1. */
static I psi_plus(I y){
  I r; I f1=Fpt(1.0);
  if(y.lo<=-1) r.lo=0; else if(y.lo>=f1.hi) r.lo=1; else { I Y=iadd(ipt(y.lo),ipt(1.0)); if(Y.lo<=0) r.lo=0; else { I u=u_solve(Y); r.lo=s_of_u(ipt(u.lo)).lo; } }
  if(y.hi<=-1) r.hi=0; else if(y.hi>=f1.lo) r.hi=1; else { I Y=iadd(ipt(y.hi),ipt(1.0)); I u=u_solve(Y); r.hi=s_of_u(ipt(u.hi)).hi; if(r.hi>1) r.hi=1; }
  if(r.lo>r.hi){ fprintf(stderr,"psi_plus order\n"); exit(10);} return r; }
static I psi_minus(I y){ return ineg(psi_plus(ineg(y))); }
static I psi_b(int b, I y){ return b>0 ? psi_plus(y) : psi_minus(y); }
#include "exact.h"
#endif
