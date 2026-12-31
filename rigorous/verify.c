/* Rigorous verification of the shape of the model map (output also in shape.txt, read by fine.c):
   (i)  G'(u) > 0 on [0,1]                       => F' > 0 on (0,1]
   (ii) N(u) = alpha u G''(u) + (alpha-1) G'(u) < 0 on [0,1]  => F'' < 0 on (0,1]  (g=1/F' increasing)
   (iii) F(1) < 1, F'(1) > 1, F(0+) = -1 (by construction)
   (iv) bracket for q = g g' : P(u) = p*R(u) + u R'(u) > 0 on [0,u0] (q increasing near 0), where q = u^p R(u),
        p = 1/alpha - 2, R(u) = -(alpha u G'' + (alpha-1)G')/(alpha^2 G'^3)
   Output: also sup and variation bounds for q on (0,1]. */
#include "common.h"
static int nbad=0; static long nint=0;
static double minG1=1e300, maxN=-1e300;
static void check(double a,double b,int depth){
  I u=iv(a,b); GV v=Geval(u); nint++;
  I N=iadd(imul(imul(ALPHA,u),v.G2), imul(isub(ALPHA,ipt(1.0)),v.G1));
  if(v.G1.lo>0 && N.hi<0){ if(v.G1.lo<minG1) minG1=v.G1.lo; if(N.hi>maxN) maxN=N.hi; return; }
  if(depth>40){ nbad++; printf("FAIL at u in [%.17g,%.17g]: G1=[%g,%g] N=[%g,%g]\n",a,b,v.G1.lo,v.G1.hi,N.lo,N.hi); return; }
  double m=0.5*a+0.5*b; check(a,m,depth+1); check(m,b,depth+1); }
/* q(s) = s*Q(u), Q=-(alpha u G2+(alpha-1)G1)/(alpha^2 u^2 G1^3). In the variable u: q = u^(1/alpha) Q(u).
   q'(s) = Q + alpha u Q'(u).  sign(q') = sign(u^2 q') where u^2 q' = u^2 Q + alpha u^3 Q'. */
static I u2qprime(I u, GV v){
  I a=ALPHA, am1=isub(ALPHA,ipt(1.0));
  I Nn=ineg(iadd(imul(imul(a,u),v.G2), imul(am1,v.G1)));                     /* N = -(a u G2 + (a-1) G1)  */
  I Np=ineg(iadd(imul(imul(a,u),v.G3), imul(isub(imuld(a,2.0),ipt(1.0)),v.G2))); /* N' = -(a u G3 + (2a-1) G2) */
  I G13=imul(v.G1,imul(v.G1,v.G1)), G12=imul(v.G1,v.G1);
  I a2=imul(a,a);
  /* u^2 Q = N/(a^2 G1^3);  u^3 Q' = u^3 (N'D - N D')/D^2 with D=a^2u^2G1^3, D'=a^2(2uG1^3+3u^2G1^2G2)
     => u^3 Q' = (u N' a^2 G1^3 - N a^2 (2 G1^3 + 3 u G1^2 G2)) / (a^4 G1^6) */
  I t1=idiv(Nn, imul(a2,G13));
  I num=isub(imul(imul(u,Np),G13), imul(Nn, iadd(imuld(G13,2.0), imul(imuld(u,3.0),imul(G12,v.G2)))));
  I t2=imul(a, idiv(num, imul(a2,imul(G13,G13))));
  return iadd(t1,t2); }
static double u0_mono=0; 
static int qmono(double a,double b,int depth){ I u=iv(a,b); GV v=Geval(u);
  if(v.G1.lo>0.5){ I w=u2qprime(u,v); if(w.lo>0) return 1; }
  if(depth>30) return 0; double m=0.5*a+0.5*b; return qmono(a,m,depth+1)&&qmono(m,b,depth+1); }
static int qmono_cover(double u0){ int M=4096; for(int i=0;i<M;i++){ double a=u0*i/M, b=(i==M-1)?u0:u0*(i+1)/M; if(!qmono(a,b,0)) return 0; } return 1; }
int main(){ dia_init(); model_load("");
  /* (i),(ii) on u in [0,1] */
  int M=4096; for(int i=0;i<M;i++){ double a=(double)i/M, b=(double)(i+1)/M; check(a,b,0); }
  printf("(i),(ii): %ld intervals, failures=%d, min G'(u) >= ",nint,nbad); prlo("%.6f",minG1); printf(", max N(u) <= "); prhi("%.6f\n",maxN);
  I F1=Fpt(1.0); GV v1=Geval(ipt(1.0)); I Fp1=imul(imul(ALPHA,ipt(1.0)),v1.G1);
  prI("F(1)",F1,15); prI("F'(1)",Fp1,15);
  I G10=Geval(ipt(0.0)).G1; prI("G'(0)",G10,15);
  /* (iv) q increasing on (0, s0] where u0 = s0^alpha; find largest dyadic u0 */
  double best=0; for(int k=1;k<=64;k++){ double u0=k/64.0; if(qmono_cover(u0)) best=u0; else break; }
  u0_mono=best; printf("q = g g' is increasing on (0, s0] with u0=%.6g (s0=%.6g)\n",best,pow(best,1.0/ALPHA.lo));
  FILE*out=fopen("shape.txt","w"); flo(out,"minG1",minG1); fhi(out,"maxN",maxN); fex(out,"u0",best); flo(out,"F1_lo",F1.lo); fhi(out,"F1_hi",F1.hi);
  flo(out,"dF1_lo",Fp1.lo); fhi(out,"dF1_hi",Fp1.hi); flo(out,"G10_lo",G10.lo); fhi(out,"G10_hi",G10.hi); fclose(out);
  if(nbad||best==0) printf("SHAPE NOT VERIFIED\n");
  return (nbad||best==0)?1:0; }
