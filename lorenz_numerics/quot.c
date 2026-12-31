/* Quotient map f, leaf-constant roof r and leaf-constant integral of z, on the transversal T.
   usage: quot SE file_with_s_values > out    (SE = |s~| of the endpoint leaf) */
#include "leaf.h"
static double HR=1e-4;
/* integrate from u (on z=ZS) to the next downward crossing; accumulates int z dt; returns time */
static double flow_to_next(double u[3], double *zint){
  double t=0, zi=0;
  for(long i=0;i<50000000;i++){
    double up[3]={u[0],u[1],u[2]}; rk4n(vf,u,3,HR); t+=HR; 
    if(up[2]>ZS && u[2]<=ZS && t>1e-3){
      double a=0,b=1,za=up[2]-ZS,zb=u[2]-ZS,th=0,w[3];
      for(int it=0;it<80;it++){ th=a-za*(b-a)/(zb-za); w[0]=up[0];w[1]=up[1];w[2]=up[2]; rk4n(vf,w,3,th*HR);
        double zw=w[2]-ZS; if(fabs(zw)<1e-15) break; if((zw>0)==(za>0)){a=th;za=zw;} else {b=th;zb=zw;} }
      /* z-integral: trapezoid over full steps already added; add partial step */
      zi += 0.5*th*HR*(up[2]+w[2]);
      u[0]=w[0];u[1]=w[1];u[2]=w[2]; *zint+=zi; return t-HR+th*HR;
    }
    zi += 0.5*HR*(up[2]+u[2]);
  }
  return NAN;
}
int main(int argc,char**argv){
  double SE=atof(argv[1]); FILE*fp=fopen(argv[2],"r"); int NRET=(argc>3)?atoi(argv[3]):4;
  double s;
  while(fscanf(fp,"%lf",&s)==1){
    double p[3]={s*SE*dT[0], s*SE*dT[1], ZS}, q[3]={p[0],p[1],p[2]}, zi1=0;
    double tau=flow_to_next(q,&zi1);
    int ok; double hit[2]; double st=trace_to_T(q[0],q[1],&ok,hit); double fs=st/SE;
    /* leaf-constant roof and z-integral via asymptotic lag between orbit of p and orbit of p'=T(f(s)) */
    double a[3]={p[0],p[1],p[2]}, b[3]={fs*SE*dT[0], fs*SE*dT[1], ZS};
    double ta=0, tb=0, za=0, zb=0; double ra[16], zz[16];
    ta+=flow_to_next(a,&za);                /* first return of p */
    for(int n=0;n<NRET;n++){ ta+=flow_to_next(a,&za); tb+=flow_to_next(b,&zb); ra[n]=ta-tb; zz[n]=za-zb; }
    printf("%.17g %.17g %.17g %.17g %.17g %.3e %.3e %d\n", s, fs, ra[NRET-1], zz[NRET-1], tau,
           fabs(ra[NRET-1]-ra[NRET-2]), fabs(zz[NRET-1]-zz[NRET-2]), ok);
    fflush(stdout);
  }
  return 0;
}
