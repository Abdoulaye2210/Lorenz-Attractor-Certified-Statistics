/* Lorenz flow: record downward crossings of z = 27 (Tucker's plane) along a long orbit,
   with return times and growth of a tangent vector (renormalised at each crossing). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static const double S=10.0,R=28.0,B=8.0/3.0, ZS=27.0;
static inline void field(const double *u,double *d){
  d[0]=S*(u[1]-u[0]); d[1]=R*u[0]-u[1]-u[0]*u[2]; d[2]=u[0]*u[1]-B*u[2];
  /* variational part: u[3..5] tangent vector */
  double v0=u[3],v1=u[4],v2=u[5];
  d[3]=S*(v1-v0); d[4]=(R-u[2])*v0-v1-u[0]*v2; d[5]=u[1]*v0+u[0]*v1-B*v2;
}
static inline void rk4(double *u,double h){
  double k1[6],k2[6],k3[6],k4[6],t[6]; int i;
  field(u,k1); for(i=0;i<6;i++) t[i]=u[i]+0.5*h*k1[i];
  field(t,k2); for(i=0;i<6;i++) t[i]=u[i]+0.5*h*k2[i];
  field(t,k3); for(i=0;i<6;i++) t[i]=u[i]+h*k3[i];
  field(t,k4); for(i=0;i<6;i++) u[i]+=h*(k1[i]+2*k2[i]+2*k3[i]+k4[i])/6.0;
}
int main(int argc,char**argv){
  double h=(argc>1)?atof(argv[1]):5e-4; long ncross=(argc>2)?atol(argv[2]):200000;
  double u[6]={1.0,1.0,20.0, 1.0,0.0,0.0}; double t=0;
  for(long i=0;i<(long)(200.0/h);i++){ rk4(u,h); double n=sqrt(u[3]*u[3]+u[4]*u[4]+u[5]*u[5]); u[3]/=n;u[4]/=n;u[5]/=n; }
  double tlast=-1, logsum=0, zint=0, ttot=0; long k=0;
  printf("# x y tau loggrowth\n");
  while(k<ncross){
    double up[6]; for(int i=0;i<6;i++) up[i]=u[i];
    rk4(u,h); t+=h; ttot+=h; zint+=0.5*h*(up[2]+u[2]);
    if(up[2]>ZS && u[2]<=ZS){
      /* refine: find theta in (0,1] with z(theta)=ZS by secant on RK4 substeps from up */
      double a=0,b=1,za=up[2]-ZS,zb=u[2]-ZS, th=0, w[6];
      for(int it=0;it<60;it++){
        th=a-za*(b-a)/(zb-za); for(int i=0;i<6;i++) w[i]=up[i]; rk4(w,th*h);
        double zw=w[2]-ZS; if(fabs(zw)<1e-14) break;
        if((zw>0)==(za>0)){a=th;za=zw;} else {b=th;zb=zw;}
      }
      double tc=t-h+th*h;
      double n=sqrt(w[3]*w[3]+w[4]*w[4]+w[5]*w[5]);
      if(tlast>=0){ printf("%.15g %.15g %.15g %.15g\n",w[0],w[1],tc-tlast,log(n)); logsum+=log(n); k++; }
      tlast=tc;
      /* renormalise tangent vector at the crossing (both copies) */
      u[3]/=n;u[4]/=n;u[5]/=n;
    }
  }
  fprintf(stderr,"crossings %ld  total time %.6f  mean return %.8f  lambda1(tangent) %.6f  mean z %.6f\n",
          k, ttot, ttot/k, logsum/ttot, zint/ttot);
  return 0;
}
