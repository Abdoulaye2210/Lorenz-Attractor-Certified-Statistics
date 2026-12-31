/* Rigorous data for the asymptotic covariance of  X~ = log f' - LT r - CX,  Y~ = Z - NT r - CY  (LT, NT, CX, CY: exact doubles).
   Reads the density w~ (w_<N>.bin, normalised by its integral c) and computes, for O in {X~, Y~}:
     int O w,   the approximate solution v_O (even, piecewise linear, v_O(+-1) = 0) of  v = L v + L(O w) - m_O w  with a number m_O close to int O w,
     ||xi_O||_1, V(xi_O) for xi_O = L v_O + L(O w) - m_O w - v_O   (as in Lemma 4.2 of the paper),
     int X~^2 w, int X~Y~ w, int Y~^2 w, int r^2 w, int X~ v_X, int Y~ v_X, int X~ v_Y, int Y~ v_Y  (over (eta0,1), doubled),
     one-step constants La_O, B_O with V(L(O psi)) <= La_O V(psi) + B_O ||psi||_1  for O = X~, Y~, r, 1 (collar ETA).
   Usage: ./var logN LT NT CX CY  -> var_<N>.txt, v_<N>.bin */
#include "common.h"
#include <omp.h>
#define ETA0 1e-14      /* lower end of the quadrature */
#define ETAA 1e-20      /* lower end of the pieces used for the variations */
#define ETA  1e-5       /* collar */
#define NB 512          /* blocks: the sums do not depend on the number of threads */
static double LT,NT,CX,CY; static double MF[2]; static double *W,*V[2]; static int N; static double D; static I CINV;
typedef struct { I O[4], O1[4], O2[4], g, g2, q, qp, gp; } PV;      /* O = X~, Y~, r, 1 and derivatives; g, g^2, q = g g', q', g' */
static I sq(I a){ I r=imul(a,a); if(r.lo<0) r.lo=0; return r; }
static void vals(I S,I u,GV v,I*O){ I t=t_of_u(u), ls=ilog(S);
  I r=iadd(ineg(imul(INVLU,ls)),S_iv(CR,MR1,t)), Z=S_iv(CZ,MZ1,t);
  I lf=iadd(iadd(ilog(ALPHA),ilog(v.G1)),imul(isub(ALPHA,ipt(1.0)),ls));
  O[0]=isub(isub(lf,imuld(r,LT)),ipt(CX)); O[1]=isub(isub(Z,imuld(r,NT)),ipt(CY)); O[2]=r; O[3]=ipt(1.0); }
static I u2qprime(I u, GV v){                       /* u^2 q'(s), as in fine.c */
  I a=ALPHA, am1=isub(ALPHA,ipt(1.0)); I Nn=ineg(iadd(imul(imul(a,u),v.G2), imul(am1,v.G1)));
  I Np=ineg(iadd(imul(imul(a,u),v.G3), imul(isub(imuld(a,2.0),ipt(1.0)),v.G2)));
  I G13=imul(v.G1,imul(v.G1,v.G1)), G12=imul(v.G1,v.G1), a2=imul(a,a); I t1=idiv(Nn, imul(a2,G13));
  I num=isub(imul(imul(u,Np),G13), imul(Nn, iadd(imuld(G13,2.0), imul(imuld(u,3.0),imul(G12,v.G2)))));
  return iadd(t1, imul(a, idiv(num, imul(a2,imul(G13,G13))))); }
/* s O'(s) and s^2 O''(s) as functions of u */
static void scaled(I u,GV v,I*k1,I*k2){ I t=t_of_u(u), au=imul(ALPHA,u), am1=isub(ALPHA,ipt(1.0)); I r21=idiv(v.G2,v.G1), r31=idiv(v.G3,v.G1);
  I l1=iadd(imul(r21,au),am1), l2=isub(iadd(imul(isub(r31,sq(r21)),sq(au)),imul(imul(r21,au),am1)),am1);
  I Rt=S_iv(CRd,MR2,t),Rtt=S_iv(CRdd,MR3,t),Zt=S_iv(CZd,MZ2,t),Ztt=S_iv(CZdd,MZ3,t), a2=imuld(au,2.0);
  I r1=iadd(ineg(INVLU),imul(a2,Rt)), r2=iadd(INVLU,imul(a2,iadd(imul(a2,Rtt),imul(am1,Rt))));
  I z1=imul(a2,Zt), z2=imul(a2,iadd(imul(a2,Ztt),imul(am1,Zt)));
  k1[0]=isub(l1,imuld(r1,LT)); k2[0]=isub(l2,imuld(r2,LT)); k1[1]=isub(z1,imuld(r1,NT)); k2[1]=isub(z2,imuld(r2,NT)); k1[2]=r1; k2[2]=r2; k1[3]=k2[3]=ipt(0.0); }
static PV pvals(double a,double b){ PV p; I S=iv(a,b), u=iv(u_of_s(ipt(a)).lo,u_of_s(ipt(b)).hi); GV v=Geval(u); vals(S,u,v,p.O);
  I k1[4],k2[4]; scaled(u,v,k1,k2); I is=iinv_pos(S), is2=sq(is); for(int i=0;i<4;i++){ p.O1[i]=imul(is,k1[i]); p.O2[i]=imul(is2,k2[i]); }
  I ga=g_point(a), gb=g_point(b); p.g=iv(ga.lo,gb.hi); p.g2=sq(p.g); p.gp=gprime_u(u,v); p.q=imul(p.g,p.gp); p.qp=idiv(u2qprime(u,v),sq(u)); return p; }
static void point(double s,I*O){ I S=ipt(s), u=u_of_s(S); GV v=Geval(u); vals(S,u,v,O); }
static I slope(const double*w,int k){ return idiv(isub(ipt(w[k+1]),ipt(w[k])),ipt(D)); }
static I lin(const double*w,int k,double x){ return iadd(ipt(w[k]),imul(slope(w,k),isub(ipt(x),ipt(-1.0+k*D)))); }
static I range(const double*w,I x){ if(x.lo<-1)x.lo=-1; if(x.hi>1)x.hi=1; int ka=(int)floor((x.lo+1.0)/D)-1,kb=(int)floor((x.hi+1.0)/D)+1; if(ka>N-1)ka=N-1; if(kb>N-1)kb=N-1; if(ka<0)ka=0; if(kb<0)kb=0;
  I r={1e300,-1e300}; for(int k=ka;k<=kb;k++){ double xl=-1.0+k*D,lo=fmax(x.lo,xl),hi=fmin(x.hi,xl+D); if(lo>hi) continue; r=ihull(r,ihull(lin(w,k,lo),lin(w,k,hi))); } if(r.lo>r.hi){fprintf(stderr,"range\n");exit(5);} return r; }
#define NQ 10
static const char*QN[NQ]={"XXw","XYw","YYw","rrw","Xw","Yw","XvX","YvX","XvY","YvY"};
/* integrals over [a,b] in cell k: product P1 P2 times a linear function z (trapezoidal rule with its remainder) */
static void quad_piece(double a,double b,int k,const I*Oa,const I*Ob,const PV*p,I*acc){ static const int i1[NQ]={0,0,1,2,0,1,0,1,0,1}, i2[NQ]={0,1,1,2,3,3,3,3,3,3}, zz[NQ]={0,0,0,0,0,0,1,1,2,2};
  const double*Z[3]={W,V[0],V[1]}; I za[3],zb[3]; double zs[3],zd[3]; for(int j=0;j<3;j++){ za[j]=lin(Z[j],k,a); zb[j]=lin(Z[j],k,b); zs[j]=fmax(imag(za[j]),imag(zb[j])); zd[j]=imag(slope(Z[j],k)); }
  I h=isub(ipt(b),ipt(a)); double h3=h.hi*h.hi*h.hi/12;
  for(int i=0;i<NQ;i++){ int m=i1[i],n=i2[i],j=zz[i]; I Fa=imul(imul(Oa[m],Oa[n]),za[j]),Fb=imul(imul(Ob[m],Ob[n]),zb[j]);
    double d1=imag(iadd(imul(p->O1[m],p->O[n]),imul(p->O[m],p->O1[n]))), d2=imag(iadd(iadd(imul(p->O2[m],p->O[n]),imuld(imul(p->O1[m],p->O1[n]),2.0)),imul(p->O[m],p->O2[n])));
    acc[i]=iadd(acc[i],iwiden(imul(imuld(h,0.5),iadd(Fa,Fb)),h3*(d2*zs[j]+2*d1*zd[j]))); } }
static double tail(double be,double eta){ /* upper bound of int_0^eta s^{-be} (1+|log s|) ds, be < 1 */ I e=ipt(eta), o=isub(ipt(1.0),ipt(be)); I l=isub(ipt(1.0),ilog(e)); I pw=ipow01(e,o); return imul(pw,iadd(idiv(l,o),iinv_pos(sq(o)))).hi; }
int main(int argc,char**argv){ if(argc<6){fprintf(stderr,"usage\n");return 1;} fesetround(FE_TONEAREST); LT=strtod(argv[2],0); NT=strtod(argv[3],0); CX=strtod(argv[4],0); CY=strtod(argv[5],0); dia_init(); model_load("");
  N=1<<atoi(argv[1]); D=2.0/N; int h=N/2; char fn[64]; W=malloc(8L*(N+1)); sprintf(fn,"w_%d.bin",N); FILE*fb=fopen(fn,"rb"); if(!fb||fread(W,8,N+1,fb)!=(size_t)(N+1)){fprintf(stderr,"w file\n");return 1;} fclose(fb);
  { fesetround(FE_UPWARD); long double s=0; for(int j=0;j<=N;j++) s+=W[j]; double su=(double)s; fesetround(FE_DOWNWARD); s=0; for(int j=0;j<=N;j++) s+=W[j]; double sd=(double)s; fesetround(FE_UPWARD); CINV=iinv_pos(imul(iv(sd,su),ipt(D))); }
  /* preimages of the nodes under the right branch, values of g and of the observables there */
  double *plo=malloc(8L*(N+1)),*phi=malloc(8L*(N+1)),*glo=malloc(8L*(N+1)),*ghi=malloc(8L*(N+1)); I *OX=malloc(sizeof(I)*(N+1)),*OY=malloc(sizeof(I)*(N+1)); char*valid=malloc(N+1); I f1=Fpt(1.0);
  #pragma omp parallel
  { fesetround(FE_UPWARD);
  #pragma omp for schedule(dynamic,1024)
  for(int j=0;j<=N;j++){ double y=-1.0+j*D; valid[j]=(y>-1.0&&y<f1.lo); if(!valid[j]){ plo[j]=phi[j]=(j==0)?0:1; glo[j]=ghi[j]=0; OX[j]=OY[j]=ipt(0.0); continue; }
    I s=psi_plus(ipt(y)); plo[j]=s.lo; phi[j]=s.hi; glo[j]=g_point(s.lo).lo; ghi[j]=g_point(s.hi).hi; I u=iv(u_of_s(ipt(s.lo)).lo,u_of_s(ipt(s.hi)).hi); I O[4]; vals(s,u,Geval(u),O); OX[j]=O[0]; OY[j]=O[1]; } }
  fprintf(stderr,"preimages done\n");
  /* approximate solution of v = L v + L(O w) - m w at the nodes (floating point, round to nearest); all functions are even */
  fesetround(FE_TONEAREST);
  for(int o=0;o<2;o++){ I*OO=o?OY:OX; double*src=malloc(8L*(N+1)),*v=calloc(N+1,8),*vn=malloc(8L*(N+1)),*th=malloc(8L*(N+1)),*gm=malloc(8L*(N+1)); int*kr=malloc(4L*(N+1));
    for(int j=0;j<=N;j++){ double p=0.5*(plo[j]+phi[j]),t=(p+1.0)/D; int k=(int)floor(t); if(k>N-1)k=N-1; kr[j]=k; th[j]=t-k; gm[j]=valid[j]?0.5*(glo[j]+ghi[j]):0; }
    #define EVP(w,j) (gm[j]*((1-th[j])*(w)[kr[j]]+th[j]*(w)[kr[j]+1]))
    for(int j=0;j<=N;j++) src[j]=EVP(W,j)*0.5*(OO[j].lo+OO[j].hi)+EVP(W,N-j)*0.5*(OO[N-j].lo+OO[N-j].hi);
    double sw=0,ss=0; for(int j=0;j<=N;j++){ sw+=W[j]; ss+=src[j]; } double m=ss/sw; MF[o]=m; for(int j=0;j<=N;j++) src[j]-=m*W[j];
    int it; for(it=0;it<600;it++){ double s=0; for(int j=0;j<=N;j++){ vn[j]=EVP(v,j)+EVP(v,N-j)+src[j]; s+=vn[j]; } s/=sw; double e=0; for(int j=0;j<=N;j++){ vn[j]-=s*W[j]; double t=fabs(vn[j]-v[j]); if(t>e)e=t; } double*tmp=v;v=vn;vn=tmp; if(e<3e-15&&it>20) break; }
    for(int j=0;j<=h;j++){ double a=0.5*(v[j]+v[N-j]); v[j]=v[N-j]=a; } v[0]=v[N]=0; V[o]=v; fprintf(stderr,"observable %d: %d iterations, m=%.3e\n",o,it,m*sw*D); free(src);free(vn);free(th);free(gm);free(kr); }
  fesetround(FE_UPWARD);
  sprintf(fn,"v_%d.bin",N); fb=fopen(fn,"wb"); fwrite(V[0],8,N+1,fb); fwrite(V[1],8,N+1,fb); fclose(fb);
  /* list of pieces of (ETAA,1): geometric near 0, cells further on */
  int K=1024; if(K>h/4)K=h/4; double s1=K*D; long cap=200000+2*(long)h, np=0; double*pa=malloc(8*cap),*pb=malloc(8*cap); int*pk=malloc(4*cap);
  for(int k=h;k<h+K;k++){ double xl=(k-h)*D,xr=(k+1-h)*D,a=fmax(xl,ETAA); while(a<xr){ double ra=(a>=ETA0)?1.003:1.01, b=a*ra; if(a<ETA0&&b>ETA0) b=ETA0; if(b>xr||(xr-b)<1e-3*(xr-xl)&&a>=ETA0) b=xr; pa[np]=a;pb[np]=b;pk[np]=k;np++; if(np>=cap){fprintf(stderr,"pieces\n");return 1;} a=b; } }
  (void)s1; for(int k=h+K;k<N;k++){ pa[np]=(k-h)*D; pb[np]=(k+1-h)*D; pk[np]=k; np++; }
  static I Q[NB][NQ]; static double VV[NB][2],VQ[NB][2],SUPO[NB][4][9],SG[NB][4],VC[NB][4],SB[NB][4],GM[NB];
  #pragma omp parallel
  { fesetround(FE_UPWARD);
  #pragma omp for schedule(dynamic,1)
  for(int bl=0;bl<NB;bl++){ long i0=np*bl/NB,i1=np*(bl+1)/NB; for(int i=0;i<NQ;i++) Q[bl][i]=ipt(0.0); for(int o=0;o<2;o++) VV[bl][o]=VQ[bl][o]=0; for(int o=0;o<4;o++){ SG[bl][o]=VC[bl][o]=SB[bl][o]=0; for(int e=0;e<9;e++) SUPO[bl][o][e]=0; }
    I Oa[4],Ob[4]; int have=0;
    for(long i=i0;i<i1;i++){ double a=pa[i],b=pb[i]; int k=pk[i]; PV p=pvals(a,b); double len=isub(ipt(b),ipt(a)).hi;
      if(a>=ETA0){ if(!have) point(a,Oa); point(b,Ob); quad_piece(a,b,k,Oa,Ob,&p,Q[bl]); memcpy(Oa,Ob,sizeof(Oa)); have=1; }
      double wsup=fmax(imag(lin(W,k,a)),imag(lin(W,k,b))), wd=imag(slope(W,k)), dw=wd*len;
      double dg2=imag(p.q)*2*len;
      for(int o=0;o<2;o++){ I X=p.O[o],X1=p.O1[o],X2=p.O2[o];
        double Ap=imag(iadd(imul(X1,p.g2),imuld(imul(X,p.q),2.0))), B=imag(iadd(imul(X1,p.g2),imul(X,p.q))), Bp=imag(iadd(iadd(imul(X2,p.g2),imuld(imul(X1,p.q),3.0)),imul(X,p.qp)));
        double vs=imag(slope(V[o],k)), vsup=fmax(imag(lin(V[o],k,a)),imag(lin(V[o],k,b)));
        VV[bl][o]+= wd*Ap*len + wsup*Bp*len + dw*B + vs*dg2 + vsup*imag(p.qp)*len + vs*len*imag(p.q); }
      for(int o=0;o<4;o++){ double sg=imag(imul(p.g,p.O[o])), dp=imag(iadd(imul(p.gp,p.O[o]),imul(p.g,p.O1[o]))); if(sg>SG[bl][o]) SG[bl][o]=sg; if(b<=ETA*1.02) VC[bl][o]+=dp*len; if(b>=ETA) { if(dp>SB[bl][o]) SB[bl][o]=dp; }
        double e=1e-2*(1-1e-12); for(int j=0;j<9;j++)      /* e stays below 10^-(j+2), whatever the rounding of e/10 */
         { if(b>=e&&imag(p.O[o])>SUPO[bl][o][j]) SUPO[bl][o][j]=imag(p.O[o]); e/=10; } } } } }
  I q[NQ]; double vv[2]={0,0},sg[4]={0},vc[4]={0},sb[4]={0},so[4][9]; for(int o=0;o<4;o++) for(int j=0;j<9;j++) so[o][j]=0; for(int i=0;i<NQ;i++) q[i]=ipt(0.0);
  for(int bl=0;bl<NB;bl++){ for(int i=0;i<NQ;i++) q[i]=iadd(q[i],Q[bl][i]); for(int o=0;o<2;o++) vv[o]+=VV[bl][o]; for(int o=0;o<4;o++){ if(SG[bl][o]>sg[o])sg[o]=SG[bl][o]; vc[o]+=VC[bl][o]; if(SB[bl][o]>sb[o])sb[o]=SB[bl][o]; for(int j=0;j<9;j++) if(SUPO[bl][o][j]>so[o][j]) so[o][j]=SUPO[bl][o][j]; } }
  for(int i=0;i<NQ;i++) q[i]=imul(imuld(q[i],2.0),(i<6)?CINV:ipt(1.0));       /* both halves; the integrals with w refer to the normalised density */
  /* the part (0,ETAA): |O| <= MO (1+|log s|) */
  I ue=iv(0.0,u_of_s(ipt(ETA0)).hi);      /* the constants hold on (0,ETA0) */ GV ve=Geval(ue); I te=t_of_u(ue); I k1[4],k2[4]; scaled(ue,ve,k1,k2); I am1=isub(ALPHA,ipt(1.0)); I Rn=S_iv(CR,MR1,te),Zn=S_iv(CZ,MZ1,te);
  double MO[4]; MO[0]=fmax(imag(isub(isub(iadd(ilog(ALPHA),ilog(ve.G1)),imuld(Rn,LT)),ipt(CX))),imag(iadd(am1,imuld(INVLU,LT)))); MO[1]=fmax(imag(isub(isub(Zn,imuld(Rn,NT)),ipt(CY))),imag(imuld(INVLU,NT))); MO[2]=fmax(imag(Rn),INVLU.hi); MO[3]=1;
  I Nn=ineg(iadd(imul(imul(ALPHA,ue),ve.G2),imul(am1,ve.G1))); I a2G2=imul(sq(ALPHA),sq(ve.G1)); double ig2=iinv_pos(a2G2).hi, nq=idiv(Nn,imul(a2G2,ve.G1)).hi, uq=imag(u2qprime(ue,ve)); double ta=imuld(ALPHA,2.0).hi;
  double tailA=tail(ta-1,ETAA), tailB=tail(ta,ETAA), tailG=tail(ALPHA.hi,ETAA); double w0=imag(ipt(W[h]))*1.01, wd0=imag(slope(W,h));
  double al=ALPHA.lo; double igs=1/(-((-al)*ve.G1.lo)), ngp=idiv(Nn,imul(ALPHA,sq(ve.G1))).hi;            /* g <= igs s^{1-alpha}, g' <= ngp s^{-alpha} */
  for(int o=0;o<2;o++){ double CA=ig2*imag(k1[o])+2*nq*MO[o], CB=ig2*imag(k2[o])+3*imag(k1[o])*nq+MO[o]*uq; vv[o]+= wd0*CA*tailA + w0*CB*tailB + (imag(slope(V[o],h)) + (fabs(V[o][h])+1)*uq)*tailB + 1e-15; }
  for(int o=0;o<4;o++){ double t0=(ngp*MO[o]+igs*imag(k1[o]))*tailG; vc[o]+=t0; if(t0>sg[o]) sg[o]=t0; }      /* t0: variation, hence also supremum, of g O on (0,ETAA) */
  /* jumps of w' and v' at the nodes, and the ends s = 1 */
  double ju[2]={0,0}; for(int k=h+1;k<N;k++){ double x=(k-h)*D; I g=g_point(x),O[4]; point(x,O); double g2=g.hi*g.hi, jw=imag(isub(slope(W,k),slope(W,k-1))); for(int o=0;o<2;o++) ju[o]+=jw*imag(O[o])*g2+imag(isub(slope(V[o],k),slope(V[o],k-1)))*g2; }
  { I g=g_point(1.0),O[4]; point(1.0,O); double g2=g.hi*g.hi; for(int o=0;o<2;o++) ju[o]+=imag(slope(W,N-1))*imag(O[o])*g2+imag(slope(V[o],N-1))*g2; }
  double jw=0; for(int k=1;k<N;k++) jw+=imag(isub(slope(W,k),slope(W,k-1)));
  /* residuals at the nodes */
  I mO[2]; double L1[2],VX[2],mv[2],mxr[2]; double c=CINV.hi;
  for(int o=0;o<2;o++){ I*OO=o?OY:OX; { I e=ipt(ETA0); I t0=imul(e,isub(ipt(2.0),ilog(e))); mO[o]=iwiden(q[4+o],2*w0*c*MO[o]*t0.hi); q[4+o]=mO[o]; }      /* the part over |s|<ETA0 is bounded */ double*rm=malloc(8L*(N+1)); double mx=0; I mc=ipt(MF[o]);
    #pragma omp parallel
    { fesetround(FE_UPWARD);
    #pragma omp for schedule(static)
    for(int j=0;j<=N;j++){ I F=ipt(0.0); if(valid[j]){ I x=iv(plo[j],phi[j]); F=iadd(F,imul(iv(glo[j],ghi[j]),iadd(range(V[o],x),imul(OO[j],range(W,x))))); } int jj=N-j; if(valid[jj]){ I x=iv(-phi[jj],-plo[jj]); F=iadd(F,imul(iv(glo[jj],ghi[jj]),iadd(range(V[o],x),imul(OO[jj],range(W,x))))); }
      rm[j]=imag(isub(isub(F,imul(mc,ipt(W[j]))),ipt(V[o][j]))); } }
    double s=0; for(int j=0;j<N;j++) s+=rm[j]+rm[j+1]; for(int j=0;j<=N;j++) if(rm[j]>mx) mx=rm[j]; mxr[o]=mx; double DD=2*(vv[o]+ju[o])+imag(mc)*jw; VQ[0][o]=DD;
    L1[o]=D*D/4*DD+D/2*s; VX[o]=D/2*DD+s; free(rm);
    fesetround(FE_UPWARD); long double sv=0; for(int j=0;j<=N;j++) sv+=V[o][j]; double u1=(double)sv; fesetround(FE_DOWNWARD); sv=0; for(int j=0;j<=N;j++) sv+=V[o][j]; double d1=(double)sv; fesetround(FE_UPWARD); mv[o]=fmax(fabs(u1),fabs(d1))*D; }
  sprintf(fn,"var_%d.txt",N); FILE*out=fopen(fn,"w"); fprintf(out,"N %d\n",N); fex(out,"LT",LT); fex(out,"NT",NT); fex(out,"CX",CX); fex(out,"CY",CY); fex(out,"ETA0",ETA0); fex(out,"ETA",ETA); fhi(out,"cinv",c); char key[32];
  for(int i=0;i<NQ;i++){ sprintf(key,"%s_lo",QN[i]); flo(out,key,q[i].lo); sprintf(key,"%s_hi",QN[i]); fhi(out,key,q[i].hi); }
  const char*on[4]={"X","Y","r","1"}; for(int o=0;o<2;o++){ sprintf(key,"m_%s",on[o]); fex(out,key,MF[o]); fprintf(out,"D_%s %.17g\nxi1_%s %.17g\nxiV_%s %.17g\nmv_%s %.17g\nmaxres_%s %.17g\n",on[o],VQ[0][o],on[o],L1[o],on[o],VX[o],on[o],mv[o],on[o],mxr[o]); }
  /* |O| <= MG (1 + |log s|) on (0,1/100): used for the integrals near 0 */
  for(int o=0;o<4;o++){ fprintf(out,"La_%s %.17g\nB_%s %.17g\n",on[o],sg[o]+vc[o],on[o],sb[o]); for(int j=0;j<9;j++) fprintf(out,"sup_%s_%d %.17g\n",on[o],j+2,so[o][j]); }
  { I uu=iv(0.0,u_of_s(ipt(0.01)).hi); int M=64; double mg[4]={0}; for(int i=0;i<M;i++){ I ux=iv(uu.hi*i/M*(1-1e-15),fmin(uu.hi*(i+1)/M,1)); GV vv_=Geval(ux); I tt=t_of_u(ux); I R=S_iv(CR,MR1,tt),Z=S_iv(CZ,MZ1,tt); double e0=fmax(imag(isub(isub(iadd(ilog(ALPHA),ilog(vv_.G1)),imuld(R,LT)),ipt(CX))),imag(iadd(am1,imuld(INVLU,LT)))),e1=fmax(imag(isub(isub(Z,imuld(R,NT)),ipt(CY))),imag(imuld(INVLU,NT))),e2=fmax(imag(R),INVLU.hi);
      if(e0>mg[0])mg[0]=e0; if(e1>mg[1])mg[1]=e1; if(e2>mg[2])mg[2]=e2; } mg[3]=1; for(int o=0;o<4;o++) fprintf(out,"MG_%s %.17g\n",on[o],mg[o]); }
  double sv[2]={0,0},vvv[2]={0,0}; for(int o=0;o<2;o++){ for(int j=0;j<=N;j++) if(fabs(V[o][j])>sv[o]) sv[o]=fabs(V[o][j]); for(int j=0;j<N;j++) vvv[o]+=fabs(V[o][j+1]-V[o][j]); fprintf(out,"supv_%s %.17g\nVv_%s %.17g\n",on[o],sv[o],on[o],vvv[o]*1.000001); }
  fclose(out); for(int o=0;o<2;o++) printf("%s: D=%.4f max residual %.2e ||xi||_1<=%.3e V(xi)<=%.3e |int v|<=%.1e sup v %.4f V(v) %.4f\n",on[o],VQ[0][o],mxr[o],L1[o],VX[o],mv[o],sv[o],vvv[o]);
  for(int i=0;i<NQ;i++){ printf("%s [",QN[i]); prlo("%.12f",q[i].lo); printf(",%.12f] width %.1e\n",q[i].hi,iwid(q[i])); } for(int o=0;o<4;o++) printf("La_%s=%.5f B_%s=%.4f\n",on[o],sg[o]+vc[o],on[o],sb[o]);
  return 0; }
