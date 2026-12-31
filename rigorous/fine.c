/* Fine piecewise-linear approximate invariant density and rigorous a posteriori residual bounds.
   Nodes x_j=-1+j*d, d=2/N. w = node values (w_0=w_N=0), w~ = w / int(w).
   Outputs (for w~): node residuals, VarD >= Var_[-1,1]((L w~)'), ||rho||_1, V(rho), sup w~, V(w~).
   Usage: ./fine logN */
#include "common.h"
static double S0_MONO;   /* q increasing on (0,S0_MONO] (from verify) */
static I q_point(double s){ if(s==0) return ipt(0.0); I S=ipt(s); I u=u_of_s(S); GV v=Geval(u);
  I N=ineg(iadd(imul(imul(ALPHA,u),v.G2), imul(isub(ALPHA,ipt(1.0)),v.G1)));
  return imul(S, idiv(N, imul(imul(imul(ALPHA,ALPHA),imul(u,u)), imul(v.G1,imul(v.G1,v.G1))))); }
static I u2qprime(I u, GV v){
  I a=ALPHA, am1=isub(ALPHA,ipt(1.0));
  I Nn=ineg(iadd(imul(imul(a,u),v.G2), imul(am1,v.G1)));
  I Np=ineg(iadd(imul(imul(a,u),v.G3), imul(isub(imuld(a,2.0),ipt(1.0)),v.G2)));
  I G13=imul(v.G1,imul(v.G1,v.G1)), G12=imul(v.G1,v.G1); I a2=imul(a,a);
  I t1=idiv(Nn, imul(a2,G13));
  I num=isub(imul(imul(u,Np),G13), imul(Nn, iadd(imuld(G13,2.0), imul(imuld(u,3.0),imul(G12,v.G2)))));
  I t2=imul(a, idiv(num, imul(a2,imul(G13,G13))));
  return iadd(t1,t2); }
/* sup over the cell [a,b] of |q'| and of q (interval evaluation in u) */
static void q_cell(double a,double b,double*qsup,double*qpsup){
  I u=iv(u_of_s(ipt(a)).lo, u_of_s(ipt(b)).hi); GV v=Geval(u);
  I N=ineg(iadd(imul(imul(ALPHA,u),v.G2), imul(isub(ALPHA,ipt(1.0)),v.G1)));
  I Q=idiv(N, imul(imul(imul(ALPHA,ALPHA),imul(u,u)), imul(v.G1,imul(v.G1,v.G1))));
  I qq=imul(iv(a,b),Q); *qsup=imag(qq);
  I qp=idiv(u2qprime(u,v), imul(u,u)); *qpsup=imag(qp); }
/* range of the piecewise-linear w~ over an interval x (subset [-1,1]) */
static double *W; static int NN; static double DD;
static I wrange(I x){
  if(x.lo<-1) x.lo=-1; if(x.hi>1) x.hi=1;
  int ka=(int)floor((x.lo+1.0)/DD)-1, kb=(int)floor((x.hi+1.0)/DD)+1; if(ka>NN-1)ka=NN-1; if(kb>NN-1)kb=NN-1; if(ka<0)ka=0; if(kb<0)kb=0;
  I r={1e300,-1e300};
  for(int k=ka;k<=kb;k++){ double xl=-1.0+k*DD; double lo=fmax(x.lo,xl), hi=fmin(x.hi,xl+DD); if(lo>hi) continue;
    I sl=idiv(isub(ipt(W[k+1]),ipt(W[k])),ipt(DD));
    I v1=iadd(ipt(W[k]),imul(sl,isub(ipt(lo),ipt(xl)))), v2=iadd(ipt(W[k]),imul(sl,isub(ipt(hi),ipt(xl))));
    r=ihull(r,ihull(v1,v2)); }
  if(r.lo>r.hi){ fprintf(stderr,"wrange: empty for [%.17g,%.17g]\n",x.lo,x.hi); exit(5);} 
  return r; }
int main(int argc,char**argv){ dia_init(); model_load("");
  int lg=atoi(argv[1]); int N=1<<lg; double d=2.0/N; NN=N; DD=d;
  { FILE*fp=fopen("shape.txt","r"); char nm[64]; double v,u0=0; if(!fp){ fprintf(stderr,"run verify first\n"); exit(1);} while(fscanf(fp,"%63s %lf",nm,&v)==2) if(!strcmp(nm,"u0")) u0=v; fclose(fp);
    if(!(u0>0)){ fprintf(stderr,"no interval of monotonicity\n"); exit(1);} S0_MONO=s_of_u(ipt(u0)).lo; }      /* verified in verify.c: q is increasing for u <= u0 */
  /* rigorous right-branch preimages of all nodes */
  double *plo=malloc(sizeof(double)*(N+1)), *phi=malloc(sizeof(double)*(N+1)), *glo=malloc(sizeof(double)*(N+1)), *ghi=malloc(sizeof(double)*(N+1));
  char *valid=malloc(N+1); I f1=Fpt(1.0);
  for(int j=0;j<=N;j++){ double y=-1.0+j*d; valid[j]= (y>-1.0 && y<f1.lo) ? 1 : 0;
    if(y==1.0 && f1.lo==1.0){ plo[j]=phi[j]=1; glo[j]=ghi[j]=0; continue; }   /* f(1)=1: the branch value w(1)g(1) is 0 */
    if(y>-1.0 && y<=f1.hi && !(y<f1.lo)){ fprintf(stderr,"node too close to F(1)\n"); exit(2);} 
    if(j==0){ plo[j]=phi[j]=0; glo[j]=ghi[j]=0; continue; }
    if(!valid[j]){ plo[j]=phi[j]=1; glo[j]=ghi[j]=0; continue; }
    I s=psi_plus(ipt(y)); plo[j]=s.lo; phi[j]=s.hi; glo[j]=g_point(s.lo).lo; ghi[j]=g_point(s.hi).hi; }
  fprintf(stderr,"preimages done\n");
  /* float collocation iteration (round to nearest) */
  fesetround(FE_TONEAREST);
  int *kr=malloc(sizeof(int)*(N+1)); double *th=malloc(sizeof(double)*(N+1)), *gm=malloc(sizeof(double)*(N+1));
  for(int j=0;j<=N;j++){ double p=0.5*(plo[j]+phi[j]); double t=(p+1.0)/d; int k=(int)floor(t); if(k>N-1)k=N-1; kr[j]=k; th[j]=t-k; gm[j]=valid[j]? 0.5*(glo[j]+ghi[j]) : 0.0; }
  W=malloc(sizeof(double)*(N+1)); double *Wn=malloc(sizeof(double)*(N+1));
  for(int j=0;j<=N;j++) W[j]=(j==0||j==N)?0:1;
  for(int it=0;it<400;it++){ double s=0;
    for(int j=0;j<=N;j++){ /* right branch at node j, left branch: psi_-(x_j) = -psi_+(x_{N-j}) */
      double vr = gm[j]*((1-th[j])*W[kr[j]]+th[j]*W[kr[j]+1]);
      int jj=N-j; double vl=0; if(valid[jj]){ double p=-(0.5*(plo[jj]+phi[jj])); double t=(p+1.0)/d; int k=(int)floor(t); if(k>N-1)k=N-1; double tt=t-k; vl=gm[jj]*((1-tt)*W[k]+tt*W[k+1]); }
      Wn[j]=vr+vl; s+=Wn[j]; }
    s=d*(s-0.5*(Wn[0]+Wn[N])); double e=0; for(int j=0;j<=N;j++){ Wn[j]/=s; double t=fabs(Wn[j]-W[j]); if(t>e)e=t; } double*tmp=W;W=Wn;Wn=tmp;
    if(it%20==0) fprintf(stderr,"it %d change %.2e\n",it,e); if(e<2e-16 && it>20) break; }
  { double asym=0; int ja=0; for(int j=0;j<=N;j++){ double t=fabs(W[j]-W[N-j]); if(t>asym){asym=t;ja=j;} } fprintf(stderr,"asymmetry before symmetrization: %.3e at x=%.6f\n",asym,-1.0+ja*d); }
  for(int j=0;j<=N/2;j++){ double a=0.5*(W[j]+W[N-j]); W[j]=W[N-j]=a; } W[0]=W[N]=0;
  fesetround(FE_UPWARD);
  /* rigorous integral of w (piecewise linear): c = d*(sum w_j) since w_0=w_N=0 */
  double sup_=0, sdn=0; { fesetround(FE_UPWARD); long double s=0; for(int j=0;j<=N;j++) s+=W[j]; sup_=(double)s; fesetround(FE_DOWNWARD); s=0; for(int j=0;j<=N;j++) s+=W[j]; sdn=(double)s; fesetround(FE_UPWARD); }
  I c=imul(iv(sdn,sup_),ipt(d)); I cinv=iinv_pos(c);
  /* rigorous node residuals rho_j = (L w)(x_j) - w_j (unnormalized w) */
  double *rmag=malloc(sizeof(double)*(N+1)); double maxr=0; int jmax=-1;
  for(int j=0;j<=N;j++){ I Lw=ipt(0.0);
    if(valid[j] && j>0){ I x=iv(plo[j],phi[j]); Lw=iadd(Lw, imul(wrange(x), iv(glo[j],ghi[j]))); }
    int jj=N-j; if(valid[jj] && jj>0){ I x=iv(-phi[jj],-plo[jj]); Lw=iadd(Lw, imul(wrange(x), iv(glo[jj],ghi[jj]))); }
    I r=isub(Lw,ipt(W[j])); rmag[j]=imag(r); if(rmag[j]>maxr){ maxr=rmag[j]; jmax=j; } }
  fprintf(stderr,"max residual at node %d (x=%.6f) w=%.6g\n",jmax,-1.0+jmax*d,W[jmax]);
  { int j=jmax, jj=N-j; I x1=iv(plo[j],phi[j]), x2=iv(-phi[jj],-plo[jj]); I w1=wrange(x1), w2=wrange(x2);
    fprintf(stderr," right: p=[%.17g,%.17g] g=[%.17g,%.17g] w=[%.17g,%.17g]\n",plo[j],phi[j],glo[j],ghi[j],w1.lo,w1.hi);
    fprintf(stderr," left : p=[%.17g,%.17g] g=[%.17g,%.17g] w=[%.17g,%.17g]\n",x2.lo,x2.hi,glo[jj],ghi[jj],w2.lo,w2.hi);
    fesetround(FE_TONEAREST); double t=(0.5*(plo[j]+phi[j])+1.0)/d; int k=(int)floor(t); double tt=t-k; double fr=0.5*(glo[j]+ghi[j])*((1-tt)*W[k]+tt*W[k+1]);
    double p2=-(0.5*(plo[jj]+phi[jj])); double t2=(p2+1.0)/d; int k2=(int)floor(t2); double tt2=t2-k2; double fl=0.5*(glo[jj]+ghi[jj])*((1-tt2)*W[k2]+tt2*W[k2+1]);
    fprintf(stderr," float: right %.17g left %.17g sum %.17g  W_j %.17g  diff %.3e\n",fr,fl,fr+fl,W[j],fr+fl-W[j]); fesetround(FE_UPWARD); }
  double sumr=0, sumdr=0; for(int j=0;j<N;j++){ sumr+=rmag[j]+rmag[j+1]; sumdr+=rmag[j]+rmag[j+1]; }
  /* VarD bound on (0,1]: nodes k=N/2..N */
  int h=N/2; double V1=0,V2=0,V3=0; double *gk=malloc(sizeof(double)*(N+1)), *gklo=malloc(sizeof(double)*(N+1));
  for(int k=h;k<=N;k++){ double x=-1.0+k*d; if(k==h){ gk[k]=0; gklo[k]=0; } else { I g=g_point(x); gk[k]=g.hi; gklo[k]=g.lo; } }
  double prevslope=0; int first=1;
  for(int k=h;k<N;k++){ double slope=imag(idiv(isub(ipt(W[k+1]),ipt(W[k])),ipt(d)));  /* |w'_k| upper bound */
    I sl=idiv(isub(ipt(W[k+1]),ipt(W[k])),ipt(d));
    double dg2 = gk[k+1]*gk[k+1] + (-gklo[k])*gklo[k]; if(dg2<0) dg2=0;   /* both products rounded upward: an upper bound */
    V1 += slope*dg2;
    if(!first){ I slprev=idiv(isub(ipt(W[k]),ipt(W[k-1])),ipt(d)); double jump=imag(isub(sl,slprev)); V1 += jump*gk[k]*gk[k]; }
    first=0; (void)prevslope; }
  V3 = imag(idiv(isub(ipt(W[N]),ipt(W[N-1])),ipt(d))) * gk[N]*gk[N];
  /* V2 = Var(w q) */
  double qprev_hi=0, qprev_lo=0; 
  for(int k=h;k<N;k++){ double a=-1.0+k*d, b=-1.0+(k+1)*d; double wmax=fmax(fabs(W[k]),fabs(W[k+1])); double dw=imag(isub(ipt(W[k+1]),ipt(W[k])));
    double varq, qsup;
    if(b<=S0_MONO){ I qb=q_point(b); I qa = (k==h)? ipt(0.0) : q_point(a); varq=qb.hi-qa.lo; if(varq<0)varq=0; qsup=qb.hi; }
    else { double qp; q_cell(a,b,&qsup,&qp); varq=qp*d; }
    V2 += wmax*varq + qsup*dw; }
  (void)qprev_hi; (void)qprev_lo;
  double VarD = 2*(V1+V2+V3);
  /* normalized quantities */
  double ci=cinv.hi;
  double VarDn=VarD*ci, sumrn=sumr*ci, sumdrn=sumdr*ci;
  double rho1 = d*d/4*VarDn + d/2*sumrn;
  double Vrho = d/2*VarDn + sumdrn;
  double supw=0, Vw=0; for(int j=0;j<=N;j++) if(W[j]>supw) supw=W[j]; for(int j=0;j<N;j++) Vw+=fabs(W[j+1]-W[j]); supw*=ci; Vw*=ci*1.000001;
  printf("N_f=%d  int(w) in [",N); prlo("%.17g",c.lo); printf(",%.17g]\n",c.hi);
  printf("max node residual %.3e ; sum |rho_j| terms %.3e\n",maxr,sumr);
  printf("V1=%.6f V2=%.6f V3=%.6f  VarD<=%.6f (normalized %.6f)\n",V1,V2,V3,VarD,VarDn);
  printf("||rho||_1 <= %.6e   V(rho) <= %.6e   sup w~ <= %.9f   V(w~) <= %.9f\n",rho1,Vrho,supw,Vw);
  char fn[64]; sprintf(fn,"fine_%d.txt",N); FILE*out=fopen(fn,"w");
  fprintf(out,"N %d\n",N); flo(out,"c_lo",c.lo); fhi(out,"c_hi",c.hi); fhi(out,"rho1",rho1); fhi(out,"Vrho",Vrho); fhi(out,"supw",supw); fhi(out,"Vw",Vw); fhi(out,"VarD",VarDn); fhi(out,"maxres",maxr);
  fclose(out);
  sprintf(fn,"w_%d.bin",N); FILE*fb=fopen(fn,"wb"); fwrite(W,sizeof(double),N+1,fb); fclose(fb);
  return 0; }
