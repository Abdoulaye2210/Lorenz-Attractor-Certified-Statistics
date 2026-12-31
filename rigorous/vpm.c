/* Upper bound for V((g w)o psi_+) + V((g w)o psi_-) = 2 Var_(0,1] (g w) (w even, w(1)=0), needed for the comparison of two maps.
   On a cell where (g w)' has a constant sign the variation is the difference of the end values.   Usage: ./vpm logN  -> vpm_<N>.txt */
#include "common.h"
int main(int argc,char**argv){ dia_init(); model_load(""); int N=1<<atoi(argv[1]),h=N/2; double D=2.0/N; char fn[64]; sprintf(fn,"w_%d.bin",N); FILE*fb=fopen(fn,"rb"); double*W=malloc(8L*(N+1)); if(!fb||fread(W,8,N+1,fb)!=(size_t)(N+1)){fprintf(stderr,"w\n");return 1;} fclose(fb);
  double s=0; long bad=0; I g0=ipt(0.0);
  for(int k=h;k<N;k++){ double a=(k-h)*D,b=(k+1-h)*D; I g1=g_point(b), F0=imul(g0,ipt(W[k])),F1=imul(g1,ipt(W[k+1])); I u=iv(k==h?0.0:u_of_s(ipt(a)).lo,u_of_s(ipt(b)).hi); double v=imag(isub(F1,F0)); I sl=idiv(isub(ipt(W[k+1]),ipt(W[k])),ipt(D)); I g=iv(g0.lo,g1.hi), w=iv(fmin(W[k],W[k+1]),fmax(W[k],W[k+1]));
    if(k==h){ /* g' >= g'(u.hi)-type lower bound: g' = N/(alpha u G'^2) >= inf N/(alpha u.hi sup G'^2) */ GV z=Geval(u); I n=ineg(iadd(imul(imul(ALPHA,u),z.G2),imul(isub(ALPHA,ipt(1.0)),z.G1))); double lo=-((-n.lo)/(ALPHA.hi*u.hi*(z.G1.hi*z.G1.hi))); if(!(n.lo>0 && -((-lo)*w.lo)>g.hi*imag(sl))) { fprintf(stderr,"first cell\n"); return 2; } }
    else { GV z=Geval(u); I d=iadd(imul(gprime_u(u,z),w),imul(g,sl)); if(d.lo<=0&&d.hi>=0){ v=imag(d)*D; bad++; } }
    s+=v; g0=g1; }
  double c; { fesetround(FE_DOWNWARD); long double t=0; for(int j=0;j<=N;j++) t+=W[j]; c=(double)t*D; fesetround(FE_UPWARD); } double r=2*s/c;
  sprintf(fn,"vpm_%d.txt",N); FILE*o=fopen(fn,"w"); fprintf(o,"Vpm %.17g\n",r); fclose(o); printf("V_pm(w) <= %.9f   (cells with undecided sign: %ld)\n",r,bad); return 0; }
