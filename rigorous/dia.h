/* Rigorous double-precision interval arithmetic. ALL routines assume the FPU rounding
   mode is FE_UPWARD (call dia_init() once). Lower bounds are obtained as -(upward(-x)).
   Transcendental functions use MPFR with directed rounding (correctly rounded). */
#ifndef DIA_H
#define DIA_H
#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <mpfr.h>
#pragma STDC FENV_ACCESS ON
typedef struct { double lo, hi; } I;
static inline void dia_init(void){ fesetround(FE_UPWARD); if(fegetround()!=FE_UPWARD){fprintf(stderr,"rounding mode not set\n"); exit(1);} }
static inline I ipt(double x){ I r={x,x}; return r; }
static inline I iv(double a,double b){ I r={a,b}; if(!(a<=b)){fprintf(stderr,"bad interval [%g,%g]\n",a,b); exit(2);} return r; }
static inline I iadd(I a,I b){ I r; r.hi=a.hi+b.hi; r.lo=-((-a.lo)-b.lo); return r; }
static inline I isub(I a,I b){ I r; r.hi=a.hi-b.lo; r.lo=-(b.hi-a.lo); return r; }
static inline I ineg(I a){ I r={-a.hi,-a.lo}; return r; }
static inline double mx4(double a,double b,double c,double d){ double m=a; if(b>m)m=b; if(c>m)m=c; if(d>m)m=d; return m; }
static inline I imul(I a,I b){ I r;
  r.hi=mx4(a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi);
  r.lo=-mx4((-a.lo)*b.lo,(-a.lo)*b.hi,(-a.hi)*b.lo,(-a.hi)*b.hi); return r; }
static inline I imuld(I a,double c){ return imul(a,ipt(c)); }
static inline I iinv_pos(I b){ /* 1/b for b>0 */ if(!(b.lo>0)){fprintf(stderr,"iinv_pos: nonpositive [%g,%g]\n",b.lo,b.hi); exit(3);}
  I r; r.hi=1.0/b.lo; r.lo=-((-1.0)/b.hi); return r; }
static inline I idiv(I a,I b){ if(b.lo>0) return imul(a,iinv_pos(b)); if(b.hi<0) return ineg(imul(a,iinv_pos(ineg(b))));
  fprintf(stderr,"idiv: 0 in denominator [%g,%g]\n",b.lo,b.hi); exit(4); }
static inline I ihull(I a,I b){ I r={fmin(a.lo,b.lo),fmax(a.hi,b.hi)}; return r; }
static inline I iwiden(I a,double e){ I r; r.hi=a.hi+e; r.lo=-((-a.lo)+e); return r; }
static inline double imag(I a){ return fmax(fabs(a.lo),fabs(a.hi)); }
static inline double iwid(I a){ return a.hi-a.lo; }
/* ---------- MPFR-based transcendental enclosures ---------- */
static __thread mpfr_t M1,M2,M3; static __thread int mp_ready=0;       /* one set of variables for each thread */
static void mp_init(void){ if(!mp_ready){ mpfr_inits2(53,M1,M2,M3,(mpfr_ptr)0); mp_ready=1; } }
/* log of a positive interval */
static inline I ilog(I a){ mp_init(); if(!(a.lo>0)){fprintf(stderr,"ilog nonpositive\n"); exit(5);} I r;
  mpfr_set_d(M1,a.lo,MPFR_RNDN); mpfr_log(M2,M1,MPFR_RNDD); r.lo=mpfr_get_d(M2,MPFR_RNDD);
  mpfr_set_d(M1,a.hi,MPFR_RNDN); mpfr_log(M2,M1,MPFR_RNDU); r.hi=mpfr_get_d(M2,MPFR_RNDU); return r; }
/* x^e for x in (0,1] (interval) and exponent interval e>0: decreasing in e, increasing in x */
static inline I ipow01(I x, I e){ mp_init(); if(!(x.lo>=0 && x.hi<=1.0 && e.lo>0)){fprintf(stderr,"ipow01 domain [%g,%g]^[%g,%g]\n",x.lo,x.hi,e.lo,e.hi); exit(6);} I r;
  if(x.lo==0) r.lo=0; else { mpfr_set_d(M1,x.lo,MPFR_RNDN); mpfr_set_d(M2,e.hi,MPFR_RNDN); mpfr_pow(M3,M1,M2,MPFR_RNDD); r.lo=mpfr_get_d(M3,MPFR_RNDD); }
  if(x.hi==0) r.hi=0; else { mpfr_set_d(M1,x.hi,MPFR_RNDN); mpfr_set_d(M2,e.lo,MPFR_RNDN); mpfr_pow(M3,M1,M2,MPFR_RNDU); r.hi=mpfr_get_d(M3,MPFR_RNDU); }
  return r; }
/* enclosure of a decimal string */
static inline I istr(const char*s){ mpfr_t z; mpfr_init2(z,200); I r; mpfr_set_str(z,s,10,MPFR_RNDD); r.lo=mpfr_get_d(z,MPFR_RNDD); mpfr_set_str(z,s,10,MPFR_RNDU); r.hi=mpfr_get_d(z,MPFR_RNDU); mpfr_clear(z); return r; }
#endif
