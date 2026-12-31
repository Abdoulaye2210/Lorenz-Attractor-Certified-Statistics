/* Rigorous Lasota-Yorke constants for L^p, p=1..R, on BV with the variation V of the zero extension:
     V(L^p phi) <= Lam_p V(phi) + B_p ||phi||_1,
   Lam_p = max_J sup_J g_p + (1/2) sum_J sum_collars Var_C g_p ,  B_p = max_J sup_{core J} |g_p'|,
   where g_p = 1/(f^p)' on the branch J, collars C = {x in J : |f^j x| < eta} next to endpoints with f^j(c)=0.
   Usage: ./ly R eta   -> writes ly_R_eta.txt */
#include "common.h"
#define RMAX 16
static int R; static double ETA;
static I O1[RMAX+2];      /* O1[m] = f^m(1) */
static I EF[RMAX+2];      /* EF[m] = f^m(F(eta)) */
static double GETA;       /* upper bound for g(eta) */
/* range-max table for sup|g'| over u-bins covering [UMIN,1] */
#define NBIN 16384
#define LOGB 15
static double UMIN, UW; static double ST[LOGB][NBIN];
static void build_gp_table(void){
  UMIN=u_of_s(ipt(ETA*0.5)).lo; UW=(1.0-UMIN)/NBIN;
  for(int k=0;k<NBIN;k++){ double a=UMIN+UW*k, b=(k==NBIN-1)?1.0:UMIN+UW*(k+1); a=-((-UMIN)-UW*k); /* round down */
    if(a<UMIN) a=UMIN; I u=iv(a,b); GV v=Geval(u); ST[0][k]=imag(gprime_u(u,v)); }
  for(int l=1;l<LOGB;l++) for(int k=0;k+(1<<l)<=NBIN;k++) ST[l][k]=fmax(ST[l-1][k],ST[l-1][k+(1<<(l-1))]); }
static double gp_range(double lo,double hi){ /* sup |g'(y)| for |y| in [lo,hi] */
  if(lo<ETA*0.5){ fprintf(stderr,"gp_range below table: %g\n",lo); exit(30);} 
  double ua=u_of_s(ipt(lo)).lo, ub=u_of_s(ipt(hi)).hi; if(ub>1) ub=1;
  int ka=(int)floor((ua-UMIN)/UW)-1, kb=(int)floor((ub-UMIN)/UW)+1; if(ka<0)ka=0; if(kb>NBIN-1)kb=NBIN-1;
  int len=kb-ka+1, l=0; while((1<<(l+1))<=len) l++;
  return fmax(ST[l][ka], ST[l][kb-(1<<l)+1]); }
typedef struct { int order; int bsign; I y[RMAX+1]; } Endpt;   /* order<0: boundary point bsign=+-1 */
typedef struct { int L,Rr; signed char b[RMAX+1]; } Branch;
static Endpt *EP; static int nEP=0, capEP=0;
static int newEP(void){ if(nEP==capEP){ capEP=capEP?2*capEP:1024; EP=realloc(EP,capEP*sizeof(Endpt)); } return nEP++; }
/* one-sided value of y_k at endpoint e, from inside a branch with itinerary b */
static I endval(int e, const signed char*b, int k){
  Endpt*E=&EP[e];
  if(E->order<0) return E->bsign>0 ? O1[k] : ineg(O1[k]);
  if(k<=E->order) return E->y[k];
  int s=b[E->order];                 /* side of y_order near this endpoint */
  /* y_{order+1} -> f(0^s) = -s ; then orbit of -s */
  I o=O1[k-E->order-1]; return (s>0)? ineg(o) : o; }
static int sgnI(I a){ if(a.lo>0) return 1; if(a.hi<0) return -1; return 0; }
/* forward orbit of a point enclosure x (inside a branch with itinerary b) */
static void orbit(I x, const signed char*b, int p, I*y){
  y[0]=x; for(int k=1;k<p;k++){ if(sgnI(y[k-1])!=b[k-1]){ fprintf(stderr,"orbit: side mismatch k=%d [%g,%g] b=%d\n",k-1,y[k-1].lo,y[k-1].hi,b[k-1]); exit(20);} y[k]=fiv(y[k-1]); }
  if(sgnI(y[p-1])!=b[p-1]){ fprintf(stderr,"orbit: side mismatch at end\n"); exit(21);} }
/* bounds on a piece with endpoint orbits ya, yb (k<p) */
static void piece_bounds(const I*ya,const I*yb,int p,double*gsup,double*dsup){
  double gs[RMAX], lo[RMAX], hi[RMAX];
  for(int k=0;k<p;k++){ I h=ihull(ya[k],yb[k]); gs[k]=gsup_abs(h);
    double a=fmin(fabs(h.lo),fabs(h.hi)), c=fmax(fabs(h.lo),fabs(h.hi)); lo[k]=a; hi[k]=c; }
  double prod=1; for(int k=0;k<p;k++) prod*=gs[k]; *gsup=prod;
  double tail=1, d=0;   /* sum_j sup|g'(y_j)| prod_{k>j} sup g(y_k) */
  for(int j=p-1;j>=0;j--){ double gp=gp_range(lo[j],hi[j]); d+=gp*tail; tail*=gs[j]; }
  *dsup=d; }
static double GT, BT;  /* targets for refinement */
static long npieces=0;
/* For a whole neighbourhood of maps (INFLATE) the forward orbit of a point is known badly where (f^p)' is large.  The interior points
   are then chosen in the last coordinate y_{p-1} = f^{p-1}(x), and the others follow by the inverse branches, which contract. */
static int BACK=0;
static void interior(const I*ya,const I*yb,const signed char*b,int p,double t,I*y){ double lo=ya[p-1].hi,hi=yb[p-1].lo; double m=(t==0.5)?0.5*lo+0.5*hi:lo+(hi-lo)*t; I z=ipt(m); y[p-1]=z; for(int k=p-2;k>=0;k--){ z=psi_b(b[k],z); y[k]=z; } }
static void refine_back(const I*ya,const I*yb,const signed char*b,int p,int depth,double*gmax,double*dmax){
  double gs,ds; piece_bounds(ya,yb,p,&gs,&ds); int need=(ds>BT||gs>GT)&&depth<40&&(yb[p-1].lo-ya[p-1].hi)>1e-13;
  if(!need){ npieces++; if(gs>*gmax)*gmax=gs; if(ds>*dmax)*dmax=ds; return; }
  I ym[RMAX]; interior(ya,yb,b,p,0.5,ym); refine_back(ya,ym,b,p,depth+1,gmax,dmax); refine_back(ym,yb,b,p,depth+1,gmax,dmax); }
static void refine(I xa,I xb,const I*ya,const I*yb,const signed char*b,int p,int depth,double*gmax,double*dmax){
  if(BACK){ refine_back(ya,yb,b,p,0,gmax,dmax); return; }
  double gs,ds; piece_bounds(ya,yb,p,&gs,&ds);
  int need = (ds>BT || gs>GT) && depth<40 && (xb.lo-xa.hi)>1e-15;
  if(!need){ npieces++; if(gs>*gmax)*gmax=gs; if(ds>*dmax)*dmax=ds; return; }
  double m=0.5*xa.hi+0.5*xb.lo; if(!(m>xa.hi && m<xb.lo)){ npieces++; if(gs>*gmax)*gmax=gs; if(ds>*dmax)*dmax=ds; return; }
  I ym[RMAX]; orbit(ipt(m),b,p,ym);
  refine(xa,ipt(m),ya,ym,b,p,depth+1,gmax,dmax); refine(ipt(m),xb,ym,yb,b,p,depth+1,gmax,dmax); }
/* collar point: x in branch with y_j(x) = s*eta, s=b[j]; returns orbit y[0..p-1] */
static void collar_point(const signed char*b,int j,int p,I*y){
  I z=ipt(b[j]>0?ETA:-ETA); y[j]=z;
  for(int k=j-1;k>=0;k--){ z=psi_b(b[k],z); y[k]=z; }
  for(int k=j+1;k<p;k++){ I e=EF[k-j-1]; y[k]= (b[j]>0)? e : ineg(e); }   /* f(+eta)=F(eta), f(-eta)=-F(eta) */
}
int main(int argc,char**argv){ dia_init(); model_load("");
  R=atoi(argv[1]); fesetround(FE_TONEAREST); ETA=atof(argv[2]); fesetround(FE_UPWARD); if(R>RMAX) R=RMAX;
  /* orbits */
  O1[0]=ipt(1.0); for(int m=1;m<=R+1;m++){ O1[m]=fiv(O1[m-1]); if(!(O1[m].lo>0)){ fprintf(stderr,"orbit of 1 reaches 0 at m=%d\n",m); exit(1);} }
  EF[0]=Fpt(ETA); for(int m=1;m<=R+1;m++){ EF[m]=fiv(EF[m-1]); }
  for(int m=0;m<=R;m++) if(!(EF[m].hi<0)){ fprintf(stderr,"orbit of F(eta) reaches 0 at m=%d\n",m); exit(2);} 
  GETA=g_point(ETA).hi; build_gp_table();
  printf("eta=%s  g(eta)<=%.6g  F(eta) in [",argv[2],GETA); prlo("%.6f",EF[0].lo); printf(",%.6f]  f^R(1) in [",EF[0].hi); prlo("%.6f",O1[R].lo); printf(",%.6f]  f^R(F(eta)) <= %.6f\n",O1[R].hi,EF[R].hi);
  /* level 1 */
  int e0=newEP(); EP[e0].order=-1; EP[e0].bsign=-1;
  int e1=newEP(); EP[e1].order=0; EP[e1].bsign=0; EP[e1].y[0]=ipt(0.0);
  int e2=newEP(); EP[e2].order=-1; EP[e2].bsign=1;
  Branch*br=malloc(sizeof(Branch)*2); int nb=2;
  br[0].L=e0; br[0].Rr=e1; br[0].b[0]=-1; br[1].L=e1; br[1].Rr=e2; br[1].b[0]=1;
  BACK=(INF0>0||INF1>0||INF2>0); char fn[64]; sprintf(fn,"ly_%d_%s%s.txt",R,argv[2],BACK?"_nbhd":""); FILE*out=fopen(fn,"w");
  fprintf(out,"# p Lambda_p B_p  (max sup g_p, collar sum W_p, #branches)\n");
  for(int p=1;p<=R;p++){
    if(p>1){ /* refine branches of level p-1 into level p */
      Branch*nbr=malloc(sizeof(Branch)*2*nb); int nn=0;
      for(int i=0;i<nb;i++){ Branch B=br[i]; I A=endval(B.L,B.b,p-1), C=endval(B.Rr,B.b,p-1);
        int sa=sgnI(A), sc=sgnI(C); if(sa==0||sc==0){ fprintf(stderr,"ambiguous sign p=%d\n",p); exit(3);} 
        if(sa==sc){ B.b[p-1]=sa; nbr[nn++]=B; }
        else { int e=newEP(); EP[e].order=p-1; EP[e].bsign=0; I z=ipt(0.0); EP[e].y[p-1]=z;
          for(int k=p-2;k>=0;k--){ z=psi_b(B.b[k],z); EP[e].y[k]=z; }
          Branch B1=B, B2=B; B1.Rr=e; B1.b[p-1]=-1; B2.L=e; B2.b[p-1]=1; nbr[nn++]=B1; nbr[nn++]=B2; } }
      free(br); br=nbr; nb=nn; }
    /* pass 1: point estimates (targets) at the core ends and midpoints */
    double gmax=0, dmax=0, W=0; GT=0; BT=0;
    /* first compute collar data and rigorous collar contributions */
    for(int i=0;i<nb;i++){ Branch*B=&br[i]; int ends[2]={B->L,B->Rr};
      for(int q=0;q<2;q++){ Endpt*E=&EP[ends[q]]; if(E->order<0 || E->order>=p) continue;
        int j=E->order; I yc[RMAX]; collar_point(B->b,j,p,yc);
        double supB=1, gsk[RMAX], vark[RMAX];
        for(int k=0;k<p;k++){ if(k==j) continue; I a=endval(ends[q],B->b,k), c=yc[k];
          double aa=fabs(sgnI(a)>=0? a.lo : a.hi), cc=fabs(sgnI(c)>=0? c.lo:c.hi); /* not used */ (void)aa;(void)cc;
          double ga_hi=gsup_abs(a), ga_lo=ginf_abs(a), gc_hi=gsup_abs(c), gc_lo=ginf_abs(c);
          gsk[k]=fmax(ga_hi,gc_hi); vark[k]=fmax(ga_hi-gc_lo, gc_hi-ga_lo); if(vark[k]<0) vark[k]=0; supB*=gsk[k]; }
        double varB=0; for(int k=0;k<p;k++){ if(k==j) continue; double pr=vark[k]; for(int l=0;l<p;l++){ if(l==j||l==k) continue; pr*=gsk[l]; } varB+=pr; }
        double varC=GETA*(varB+supB); W+=varC; double supC=GETA*supB; if(supC>gmax) gmax=supC; } }
    /* core: targets from point values, then rigorous refinement */
    double *gtarget=malloc(sizeof(double)*nb), *dtarget=malloc(sizeof(double)*nb);
    for(int pass=0;pass<2;pass++){
      for(int i=0;i<nb;i++){ Branch*B=&br[i]; I ya[RMAX], yb[RMAX]; I xa, xb;
        Endpt*EL=&EP[B->L], *ER=&EP[B->Rr];
        if(EL->order<0){ xa=ipt(-1.0); for(int k=0;k<p;k++) ya[k]=endval(B->L,B->b,k); }
        else { collar_point(B->b,EL->order,p,ya); xa=ya[0]; }
        if(ER->order<0){ xb=ipt(1.0); for(int k=0;k<p;k++) yb[k]=endval(B->Rr,B->b,k); }
        else { collar_point(B->b,ER->order,p,yb); xb=yb[0]; }
        if(!(xa.hi<xb.lo)){ fprintf(stderr,"empty core p=%d branch %d\n",p,i); exit(4);} 
        if(pass==0){ /* sample points: ends + 15 interior */
          double gm=0, dm=0; int NS=16;
          for(int t=0;t<=NS;t++){ I yy[RMAX]; if(t==0) memcpy(yy,ya,sizeof(I)*p); else if(t==NS) memcpy(yy,yb,sizeof(I)*p);
            else if(BACK) interior(ya,yb,B->b,p,(double)t/NS,yy); else { double x=xa.hi+(xb.lo-xa.hi)*t/NS; orbit(ipt(x),B->b,p,yy); }
            double gs,ds; piece_bounds(yy,yy,p,&gs,&ds); if(gs>gm)gm=gs; if(ds>dm)dm=ds; }
          gtarget[i]=gm; dtarget[i]=dm; if(gm>GT) GT=gm; if(dm>BT) BT=dm; }
        else { refine(xa,xb,ya,yb,B->b,p,0,&gmax,&dmax); } }
      if(pass==0){ GT*=1.0005; BT*=1.002; } }
    free(gtarget); free(dtarget);
    double Lam=gmax+0.5*W;
    printf("p=%2d branches=%5d  sup g_p<=%.6f  W_p<=%.6f  Lambda_p<=%.6f  B_p<=%.4f  (targets %.6f %.4f) pieces=%ld\n",p,nb,gmax,W,Lam,dmax,GT,BT,npieces);
    fflush(stdout);
    fprintf(out,"%d %.17g %.17g %.17g %.17g %d\n",p,Lam,dmax,gmax,W,nb); fflush(out); }
  fclose(out); return 0; }
