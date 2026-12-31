/* accuracy check: recompute f(s), r(s) with tighter numerical parameters */
#include "leaf.h"
static double HR;
static double flow_to_next(double u[3], double *zint){
  double t=0, zi=0;
  for(long i=0;i<100000000;i++){
    double up[3]={u[0],u[1],u[2]}; rk4n(vf,u,3,HR); t+=HR;
    if(up[2]>ZS && u[2]<=ZS && t>1e-3){
      double a=0,b=1,za=up[2]-ZS,zb=u[2]-ZS,th=0,w[3];
      for(int it=0;it<80;it++){ th=a-za*(b-a)/(zb-za); w[0]=up[0];w[1]=up[1];w[2]=up[2]; rk4n(vf,w,3,th*HR);
        double zw=w[2]-ZS; if(fabs(zw)<1e-15) break; if((zw>0)==(za>0)){a=th;za=zw;} else {b=th;zb=zw;} }
      zi += 0.5*th*HR*(up[2]+w[2]); u[0]=w[0];u[1]=w[1];u[2]=w[2]; *zint+=zi; return t-HR+th*HR; }
    zi += 0.5*HR*(up[2]+u[2]);
  }
  return NAN;
}
int main(int argc,char**argv){
  double SE=9.846096810243845; double ss[]={1e-8,1e-5,1e-3,0.05,0.2,0.5,0.8,0.95,1.0};
  double cfg[3][4]={{1e-4,2.0,0.05,1e-3},{5e-5,3.0,0.02,5e-4},{2.5e-5,2.5,0.01,2.5e-4}};
  for(int c=0;c<3;c++){ HR=cfg[c][0]; TS=cfg[c][1]; DL=cfg[c][2]; HS=cfg[c][3];
    printf("HR=%.1e TS=%.1f DL=%.2f HS=%.1e\n",HR,TS,DL,HS);
    for(int k=0;k<9;k++){ double s=ss[k];
      double p[3]={s*SE*dT[0], s*SE*dT[1], ZS}, q[3]={p[0],p[1],p[2]}, zi=0; flow_to_next(q,&zi);
      int ok; double hit[2]; double fs=trace_to_T(q[0],q[1],&ok,hit)/SE;
      double a[3]={p[0],p[1],p[2]}, b[3]={fs*SE*dT[0], fs*SE*dT[1], ZS}; double ta=0,tb=0,za=0,zb=0;
      ta+=flow_to_next(a,&za); for(int n=0;n<6;n++){ ta+=flow_to_next(a,&za); tb+=flow_to_next(b,&zb); }
      printf("  s=%-6g f=%.14f r=%.14f Z=%.12f\n",s,fs,ta-tb,za-zb);
    }
  }
  return 0;
}
