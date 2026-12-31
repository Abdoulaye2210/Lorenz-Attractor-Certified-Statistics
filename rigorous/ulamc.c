/* Rigorous decay bounds for the coarse Ulam operator L_c = pi_c L pi_c on N_c cells of [-1,1], v a step function of zero mean:
     ||L_c^k v||_1 <= C_k ||v||_1 ,   C_k = max_i ||A^k e_i - p||_1 + err_k   (e_i = unit mass in cell i),
     ||L_c^k v||_1 <= E_k V(v)    ,   E_k = 1/2 max_j ||A^k s_j + 2 x_j p||_1 + err_k   (s_j = sign(x - x_j), as a vector of masses).
   A acts on vectors of masses; p is any fixed vector (an approximate stationary vector).
   Usage: ./ulamc logN nmax  -> decay_<N>.txt with the columns k, C_k, E_k */
#include "common.h"
#include <omp.h>
int main(int argc,char**argv){ dia_init(); model_load("");
  int lg=atoi(argv[1]); int nmax=atoi(argv[2]); if(lg<1||lg>24||nmax<1){ fprintf(stderr,"usage: ulamc log2(cells) nmax\n"); return 1; } int N=1<<lg; double d=2.0/N;  /* d exact (power of 2) */
  /* nodes x_j = -1 + j d (exact). right-branch preimages of nodes */
  I *pr=malloc(sizeof(I)*(N+1));
  I f1=Fpt(1.0);
  for(int j=0;j<=N;j++){ double y=-1.0+j*d; pr[j]=psi_plus(ipt(y)); }
  /* sparse rows: for target cell j, sources (i, value) with value enclosure; at most 2 per branch */
  size_t NN=(size_t)N; int *src=malloc(sizeof(int)*4*NN); double *val=malloc(sizeof(double)*4*NN); int *cnt=calloc(NN,sizeof(int));
  double *colrad=calloc(N,sizeof(double)); double *rowsum_chk=calloc(N,sizeof(double));
  for(int j=0;j<N;j++){
    for(int br=0;br<2;br++){
      /* preimage interval of cell j under branch br: right: [pr[j], pr[j+1]]; left: -[pr[N-j-1], pr[N-j]] reversed */
      I a,b; if(br==0){ a=pr[j]; b=pr[j+1]; } else { a=ineg(pr[N-j]); b=ineg(pr[N-j-1]); }
      /* right branch lives in [0,1]; left in [-1,0]. Skip empty (both ends equal 0 or 1 when target outside image) */
      if(b.hi<=a.lo) continue; 
      int i0=(int)floor((a.lo+1.0)/d)-1, i1=(int)floor((b.hi+1.0)/d)+1; if(i0<0)i0=0; if(i1>N-1)i1=N-1;
      for(int i=i0;i<=i1;i++){ double xl=-1.0+i*d, xr=-1.0+(i+1)*d;   /* exact */
        /* length of [a,b] cap [xl,xr], enclosure */
        double lo_len = fmin(b.lo,xr) - fmax(a.hi,xl); /* lower: rounding... compute with intervals */
        I L1=isub(ipt(fmin(b.lo,xr)),ipt(fmax(a.hi,xl))), L2=isub(ipt(fmin(b.hi,xr)),ipt(fmax(a.lo,xl)));
        double llo = (fmin(b.lo,xr) > fmax(a.hi,xl)) ? L1.lo : 0.0; double lhi = (fmin(b.hi,xr) > fmax(a.lo,xl)) ? L2.hi : 0.0; (void)lo_len;
        if(lhi<=0) continue;
        I e=idiv(iv(llo,lhi),ipt(d));     /* entry P_{ij} enclosure */
        if(cnt[j]>=4){ fprintf(stderr,"too many sources for cell %d\n",j); exit(1);} 
        double mid=0.5*e.lo+0.5*e.hi; double rad=fmax(e.hi-mid, mid-e.lo);
        src[4*j+cnt[j]]=i; val[4*j+cnt[j]]=mid; cnt[j]++; colrad[i]+=rad; } } }
  double Delta=0; for(int i=0;i<N;i++) if(colrad[i]>Delta) Delta=colrad[i];
  /* check stochasticity of the float matrix: column sums (over targets) for each source */
  double *cs=calloc(N,sizeof(double)); for(int j=0;j<N;j++) for(int t=0;t<cnt[j];t++) cs[src[4*j+t]]+=val[4*j+t];
  double maxcs=0, mincs=2; for(int i=0;i<N;i++){ if(cs[i]>maxcs)maxcs=cs[i]; if(cs[i]<mincs)mincs=cs[i]; }
  printf("N_c=%d  Delta=||P~-P||<= %.3e  float column sums in [%.15f, %.15f]\n",N,Delta,mincs,maxcs);
  double normA=maxcs; /* ||A~||_1 (upward rounding of sums) */
  /* stationary vector by power iteration (float) */
  double *p=malloc(sizeof(double)*N), *q=malloc(sizeof(double)*N); for(int i=0;i<N;i++) p[i]=1.0/N;
  fesetround(FE_TONEAREST);
  for(int it=0;it<2000;it++){ double s=0; for(int j=0;j<N;j++){ double y=0; for(int t=0;t<cnt[j];t++) y+=val[4*j+t]*p[src[4*j+t]]; q[j]=y; s+=y; }
    double e=0; for(int j=0;j<N;j++){ q[j]/=s; e+=fabs(q[j]-p[j]); } double*tmp=p;p=q;q=tmp; if(e<1e-15) break; }
  for(int j=0;j<N/2;j++){ double a=0.5*(p[j]+p[N-1-j]); p[j]=p[N-1-j]=a; }     /* p exactly symmetric; any vector p is allowed in the bound */
  fesetround(FE_UPWARD);
  /* decay: for each source i, iterate unit mass.  f is odd, so the exact matrix commutes with the reflection i -> N-1-i, and
     ||A^k e_i - p|| = ||A^k e_{N-1-i} - p||: the sources i < N/2 suffice */
  double *Dk=calloc(nmax+1,sizeof(double)), *Ek=calloc(nmax+1,sizeof(double));
  #pragma omp parallel
  { fesetround(FE_UPWARD);
    double *x=malloc(sizeof(double)*N), *y=malloc(sizeof(double)*N); double *Dloc=calloc(nmax+1,sizeof(double)), *Eloc=calloc(nmax+1,sizeof(double));
    #pragma omp for schedule(dynamic,16)
    for(int src_=0;src_<N+1;src_++){ int mode=(src_>=N/2), i=mode?src_-N/2:src_; double *loc=mode?Eloc:Dloc; double c=1;     /* mode 0: e_i, i<N/2;  mode 1: s_i, i<=N/2 */
      if(!mode){ memset(x,0,sizeof(double)*N); x[i]=1.0; } else { for(int j=0;j<N;j++) x[j]=(j<i)?-d:d; c=2.0-2.0*(i*d); }  /* c = -2 x_i (exact) */
      for(int k=1;k<=nmax;k++){
        for(int j=0;j<N;j++){ double s=0; for(int t=0;t<cnt[j];t++) s+=val[4*j+t]*x[src[4*j+t]]; y[j]=s; }
        double*tmp=x;x=y;y=tmp;
        double nrm=0; if(!mode) for(int j=0;j<N;j++){ double a=x[j]-p[j], b=p[j]-x[j]; nrm+= (a>b?a:b); }
        else for(int j=0;j<N;j++){ double a=x[j]+(-c)*p[j], b=c*p[j]-x[j]; nrm+= (a>b?a:b); }
        if(nrm>loc[k]) loc[k]=nrm; } }
    #pragma omp critical
    { for(int k=1;k<=nmax;k++){ if(Dloc[k]>Dk[k]) Dk[k]=Dloc[k]; if(Eloc[k]>Ek[k]) Ek[k]=Eloc[k]; } }
    free(x);free(y);free(Dloc);free(Eloc); }
  /* rigorous error terms */
  double u=pow(2,-52), g7=7*u/(1-7*u)*1.0001;
  char fn[64]; sprintf(fn,"decay_%d.txt",N); FILE*out=fopen(fn,"w");
  fprintf(out,"# k  C_k  E_k (upper bounds)   [N_c=%d, Delta=%.3e]\n",N,Delta);
  fprintf(out,"0 1 1\n");
  for(int k=1;k<=nmax;k++){ double grow=pow((1+Delta)*(1+g7)*normA,k); double err=k*(Delta+g7*normA)*grow*1.0001;
    double Ck=Dk[k]+err; if(Ck>1) Ck=1; double Eb=0.5*Ek[k]+err; if(Eb>1) Eb=1;   /* ||s_j||_1 = 2, so the error of A^k s_j is at most 2 err */
    fprintf(out,"%d %.17g %.17g\n",k,Ck,Eb); if(k%5==0||k<=3) printf("k=%3d  C_k <= %.6e  E_k <= %.6e  (err %.1e)\n",k,Ck,Eb,err); }
  fclose(out); return 0; }
