/* Polylines of stable leaves of the return map on z=27 through points T(s) of the transversal, for a figure. */
#include "leaf.h"
static void trace_dir(double x,double y,double sgn,double L,FILE*out){
  double p[2]={x,y}, d[2]; stable_dir(x,y,d); d[0]*=sgn; d[1]*=sgn;
  double h=0.04; int n=(int)(L/h);
  for(int i=0;i<n;i++){ double k1[2],k2[2],k3[2],k4[2],q[2];
    oriented_dir(p,d,k1); q[0]=p[0]+0.5*h*k1[0]; q[1]=p[1]+0.5*h*k1[1]; oriented_dir(q,k1,k2);
    q[0]=p[0]+0.5*h*k2[0]; q[1]=p[1]+0.5*h*k2[1]; oriented_dir(q,k2,k3);
    q[0]=p[0]+h*k3[0]; q[1]=p[1]+h*k3[1]; oriented_dir(q,k3,k4);
    p[0]+=h*(k1[0]+2*k2[0]+2*k3[0]+k4[0])/6; p[1]+=h*(k1[1]+2*k2[1]+2*k3[1]+k4[1])/6; d[0]=k4[0]; d[1]=k4[1];
    fprintf(out,"%.8f %.8f\n",p[0],p[1]); if(fabs(p[0])>16||fabs(p[1])>22) break; }
}
int main(){ double SE=9.846096810243845; FILE*out=fopen("leaves_fig.txt","w");
  double ss[]={-1.0,-0.8,-0.6,-0.4,-0.2,0.0,0.2,0.4,0.6,0.8,1.0};
  for(int i=0;i<11;i++){ double s=ss[i]; double x=s*SE*dT[0], y=s*SE*dT[1];
    fprintf(out,"# leaf s=%g\n",s); trace_dir(x,y,-1.0,9.0,out); fprintf(out,"# rev\n"); fprintf(out,"%.8f %.8f\n",x,y); trace_dir(x,y,1.0,9.0,out); fprintf(out,"\n"); }
  fclose(out); return 0; }
