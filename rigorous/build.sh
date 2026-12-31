#!/bin/bash
# compiles the programs into bin/ (MPFR_INC: folder of mpfr.h; LIBS: libraries)
set -e
cd "$(dirname "$0")"; mkdir -p bin
CF="-O2 -frounding-math -fno-fast-math -ffp-contract=off -I${MPFR_INC:-/usr/include}"; LB="${LIBS:--lmpfr -lgmp} -lm"
for p in verify ly fine obs vpm; do gcc $CF -o bin/$p $p.c $LB; done
gcc -O3 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -I${MPFR_INC:-/usr/include} -o bin/ulamc ulamc.c $LB
gcc -O2 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -I${MPFR_INC:-/usr/include} -o bin/var var.c $LB
