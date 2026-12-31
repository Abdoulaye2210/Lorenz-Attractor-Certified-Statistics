#ifndef COMMON_H
#define COMMON_H
#include "model.h"
/* print a lower bound (rounded down) and an upper bound (rounded up) */
static void prlo(const char*fmt,double x){ int m=fegetround(); fesetround(FE_DOWNWARD); printf(fmt,x); fesetround(m); }
static void prhi(const char*fmt,double x){ int m=fegetround(); fesetround(FE_UPWARD); printf(fmt,x); fesetround(m); }
/* output files: lower bounds rounded down, upper bounds rounded up (the C library rounds decimal output in the current rounding mode);
   exact numbers are written with 17 digits to nearest, so that reading them as a double gives the same number */
static void fnum(FILE*o,int mode,const char*key,double x){ int m=fegetround(); fesetround(mode); fprintf(o,"%s %.17g\n",key,x); fesetround(m); }
static void flo(FILE*o,const char*key,double x){ fnum(o,FE_DOWNWARD,key,x); }
static void fhi(FILE*o,const char*key,double x){ fnum(o,FE_UPWARD,key,x); }
static void fex(FILE*o,const char*key,double x){ fnum(o,FE_TONEAREST,key,x); }
static void prI(const char*name, I a, int dig){ char f[32]; sprintf(f,"%%.%de",dig); printf("%s in [",name); prlo(f,a.lo); printf(", "); prhi(f,a.hi); printf("]\n"); }
#endif
