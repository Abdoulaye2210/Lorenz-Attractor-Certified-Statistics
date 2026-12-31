#!/bin/bash
# All other certified computations of the paper (about two hours on two cores); run_all.sh first.
set -e
cd "$(dirname "$0")"; R="python3 run_model.py"; L=../runs/rho28
# five Rayleigh numbers with 2^22 cells, and the covariance (Theorems 1.2 and 1.3, Tables 8.2 to 8.4)
$R rho28 model_28.00.json 12 1e-4 14 90 22 foaxy
for m in 27.50 27.75 28.25 28.50; do $R rho$m model_$m.json 12 1e-4 14 90 22 vlufoaxy; done
# dependence on the partitions (Table 8.1)
for n in 12 13 14 15 16 17 18 19 21; do $R rho28 model_28.00.json 12 1e-4 14 90 $n foa; done
for c in 12 13 15 16; do $R rho28 model_28.00.json 12 1e-4 $c 90 20 ua; done
( $R rho28 model_28.00.json 12 1e-4 11 60 20 ua || true; cp $L/logs/a.log $L/logs/a_2048.log )      # the decay lemma fails here
$R rho28 model_28.00.json 12 1e-4 14 90 20 ufoa       # certified.json and the logs are again those of Theorem 1.1
# maps with a known density (Section 9)
for b in 2 3 4; do $R exact_$b exact_$b.json 6 1e-5 14 120 12 vlufoa; for n in 14 16 18 20; do $R exact_$b exact_$b.json 6 1e-5 14 120 $n foa; done; done
( cd ../runs/exact_3; MODEL=../../model/exact_3.json ../../rigorous/bin/var 20 0 0 0.69314718055994529 0.1111111111111111 > logs/x.log
  python3 ../../rigorous/assemble_var.py ly_6_1e-5.txt certified_16384_1048576.json var_1048576.txt map > logs/y.log )
# neighbourhood of f_L (Section 10)
bash nbhd.sh
( cd $L; MODEL=../../model/model_28.00.json ../../rigorous/bin/vpm 20; python3 ../../rigorous/assemble_stab.py . ../nbhd/ly_12_1e-4_nbhd.txt 1e-6 1e-3 | tee logs/stability.log )
# independent check in ball arithmetic (needs python-flint)
( cd $L; MODEL=../../model/model_28.00.json ../../rigorous/bin/ulamc 8 40 > logs/u256.log; python3 ../../rigorous/check_arb.py ../../model/model_28.00.json . ../arb_check.json | tee logs/check_arb.log )
python3 check_roofs.py | tee ../runs/roofs.log
