/* Rigorous integrals of the observables against the fine density w~:
   phi1 = log F', phi2 = r, phi3 = Z (all even); I_phi = 2 int_{eta}^{1} phi w~ ds.
   Also: sup_{[eta,1]} |phi| and the singular-part integrals S_phi >= int_0^eta |phi| ds.
   Usage: ./obs logN eta  (reads w_<N>.bin and fine_<N>.txt for the normalisation) */
#include "common.h"
typedef struct { I p[3]; } PV;   /* point values of the three observables */
static I RZ_t(const I*c,double M,I t){ return S_iv(c,M,t); }
static PV phis_at(double s){ PV r; I S=ipt(s); I u=u_of_s(S); GV v=Geval(u); I t=t_of_u(u);
  I logs=ilog(S);
  r.p[0]=iadd(iadd(ilog(ALPHA), ilog(v.G1)), imul(isub(ALPHA,ipt(1.0)),logs));
  r.p[1]=iadd(ineg(imul(INVLU,logs)), RZ_t(CR,MR1,t));
  r.p[2]=RZ_t(CZ,MZ1,t);
  return r; }
/* sup|phi'| and sup|phi''| over [a,b] (interval evaluation) */
static void dphis(double a,double b,double*d1,double*d2){
  I S=iv(a,b); I u=iv(u_of_s(ipt(a)).lo,u_of_s(ipt(b)).hi); GV v=Geval(u); I t=t_of_u(u);
  I is=iinv_pos(S), is2=imul(is,is); I au=imul(ALPHA,u); I am1=isub(ALPHA,ipt(1.0));
  I r21=idiv(v.G2,v.G1), r31=idiv(v.G3,v.G1);
  /* phi1 */
  I p1=imul(is, iadd(imul(r21,au), am1));
  I p2=imul(is2, isub(iadd(imul(isub(r31,imul(r21,r21)),imul(au,au)), imul(imul(r21,au),am1)), am1));
  d1[0]=imag(p1); d2[0]=imag(p2);
  /* r */
  I Rt=S_iv(CRd,MR2,t), Rtt=S_iv(CRdd,MR3,t);
  I q1=imul(is, iadd(ineg(INVLU), imul(imuld(au,2.0),Rt)));
  I q2=imul(is2, iadd(INVLU, imul(imuld(au,2.0), iadd(imul(imuld(au,2.0),Rtt), imul(am1,Rt)))));
  d1[1]=imag(q1); d2[1]=imag(q2);
  /* Z */
  I Zt=S_iv(CZd,MZ2,t), Ztt=S_iv(CZdd,MZ3,t);
  I z1=imul(is, imul(imuld(au,2.0),Zt));
  I z2=imul(is2, imul(imuld(au,2.0), iadd(imul(imuld(au,2.0),Ztt), imul(am1,Zt))));
  d1[2]=imag(z1); d2[2]=imag(z2); }
static double *W; static int N; static double D;
static I wat(double x){ /* w~ (unnormalised) at a point x in [0,1] */
  int k=(int)floor((x+1.0)/D); if(k>N-1)k=N-1; if(k<0)k=0; double xl=-1.0+k*D;
  /* x may lie at the boundary; evaluate the linear piece of cell k */
  I sl=idiv(isub(ipt(W[k+1]),ipt(W[k])),ipt(D)); return iadd(ipt(W[k]),imul(sl,isub(ipt(x),ipt(xl)))); }
static I acc[3], tot[3]; static double supphi[3]; static long npc=0;
/* For N > 2^20 the sum is formed in blocks of 4096 pieces, which keeps the width due to the directed rounding small. */
static void flush(void){ for(int i=0;i<3;i++){ tot[i]=iadd(tot[i],acc[i]); acc[i]=ipt(0.0); } }
static void piece(double a,double b,int k,PV pa,PV pb){
  /* w~ linear on [a,b] subset cell k */
  double xl=-1.0+k*D; I sl=idiv(isub(ipt(W[k+1]),ipt(W[k])),ipt(D));
  I wa=iadd(ipt(W[k]),imul(sl,isub(ipt(a),ipt(xl)))), wb=iadd(ipt(W[k]),imul(sl,isub(ipt(b),ipt(xl))));
  double wsup=fmax(imag(wa),imag(wb)), wd=imag(sl);
  double d1[3],d2[3]; dphis(a,b,d1,d2); I h=isub(ipt(b),ipt(a)); double h3=h.hi*h.hi*h.hi/12.0;
  for(int i=0;i<3;i++){ I T=imul(imuld(h,0.5), iadd(imul(pa.p[i],wa), imul(pb.p[i],wb)));
    double E=h3*(d2[i]*wsup + 2*d1[i]*wd); acc[i]=iadd(acc[i], iwiden(T,E));
    double sp=fmax(imag(pa.p[i]),imag(pb.p[i])) + h.hi*d1[i]; if(sp>supphi[i]) supphi[i]=sp; }
  npc++; if(N>(1<<20) && npc%4096==0) flush(); }
int main(int argc,char**argv){ dia_init(); model_load("");
  int lg=atoi(argv[1]); N=1<<lg; D=2.0/N; fesetround(FE_TONEAREST); double eta=atof(argv[2]); fesetround(FE_UPWARD);
  char fn[64]; sprintf(fn,"w_%d.bin",N); FILE*fb=fopen(fn,"rb"); W=malloc(sizeof(double)*(N+1)); if(fread(W,sizeof(double),N+1,fb)!=(size_t)(N+1)){fprintf(stderr,"read\n");exit(1);} fclose(fb);
  for(int i=0;i<3;i++){ acc[i]=ipt(0.0); tot[i]=ipt(0.0); supphi[i]=0; }
  int h=N/2; int K=1024; if(K>h/4) K=h/4; double s1=-1.0+(h+K)*D;   /* region A: [eta, s1], geometric pieces */
  double ratio=1.003;
  for(int k=h;k<h+K;k++){ double xl=-1.0+k*D, xr=-1.0+(k+1)*D; double a=fmax(xl,eta); if(a>=xr) continue;
    PV pa=phis_at(a);
    while(a<xr){ double b=a*ratio; if(b>xr || (xr-b)<1e-3*(xr-xl)) b=xr; PV pb=phis_at(b); piece(a,b,k,pa,pb); a=b; pa=pb; } }
  /* region B: one piece per cell */
  PV pa=phis_at(s1);
  for(int k=h+K;k<N;k++){ double b=-1.0+(k+1)*D; double a=-1.0+k*D; PV pb=phis_at(b); piece(a,b,k,pa,pb); pa=pb; }
  if(N>(1<<20)){ flush(); for(int i=0;i<3;i++) acc[i]=tot[i]; }
  /* factor 2 (evenness) */
  for(int i=0;i<3;i++) acc[i]=imuld(acc[i],2.0);
  /* singular parts on (0,eta): bounds for int_0^eta |phi| */
  I ue=u_of_s(ipt(eta)); GV ve=Geval(iv(0.0,ue.hi)); I te=t_of_u(iv(0.0,ue.hi));
  I le=ilog(ipt(eta)); I one_minus_log=isub(ipt(1.0),le);
  I S1=iadd(imul(ipt(eta), ilog(imul(ALPHA,ipt(ve.G1.hi)))), imul(imul(isub(ipt(1.0),ALPHA),ipt(eta)),one_minus_log));
  I Rs=S_iv(CR,MR1,te), Zs=S_iv(CZ,MZ1,te);
  I S2=iadd(imul(INVLU,imul(ipt(eta),one_minus_log)), imuld(ipt(imag(Rs)),eta));
  double S3=eta*imag(Zs);
  /* positivity of phi1, phi2 on (0,eta): phi1>0 since F'>=F'(1)>1; phi2 = -(1/lu)log s + R >= -(1/lu) log eta - sup|R| */
  I p2low=isub(ineg(imul(INVLU,le)), ipt(imag(Rs)));
  if(!(p2low.lo>0)){ fprintf(stderr,"r not positive on (0,eta)\n"); exit(2);} 
  sprintf(fn,"obs_%d.txt",N); FILE*out=fopen(fn,"w");
  const char*nm[3]={"logFp","r","Z"};
  printf("N_f=%d eta=%s pieces=%ld\n",N,argv[2],npc);
  for(int i=0;i<3;i++){ printf("%-6s 2*int_eta^1 phi w = [",nm[i]); prlo("%.15f",acc[i].lo); printf(", %.15f] (width %.2e)  sup|phi|<=%.6f\n",acc[i].hi,iwid(acc[i]),supphi[i]);
    char key[32]; sprintf(key,"%s_lo",nm[i]); flo(out,key,acc[i].lo); sprintf(key,"%s_hi",nm[i]); fhi(out,key,acc[i].hi); sprintf(key,"%s_sup",nm[i]); fhi(out,key,supphi[i]); }
  printf("singular: int_0^eta phi1 <= %.3e, int_0^eta r <= %.3e, int_0^eta |Z| <= %.3e\n",S1.hi,S2.hi,S3);
  fhi(out,"S1",S1.hi); fhi(out,"S2",S2.hi); fhi(out,"S3",S3); fex(out,"eta",eta); fclose(out);
  return 0; }
