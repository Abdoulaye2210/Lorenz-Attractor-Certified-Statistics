#!/bin/bash
# Theorem 1.1: the complete certified computation for f_L (about three minutes on two cores).
# MPFR_INC: folder that contains mpfr.h;  LIBS: linker options for MPFR and GMP (default -lmpfr -lgmp)
set -e
cd "$(dirname "$0")"; bash build.sh
python3 run_model.py rho28 model_28.00.json 12 1e-4 14 90 20 vlufoa
cat ../runs/rho28/logs/a.log
