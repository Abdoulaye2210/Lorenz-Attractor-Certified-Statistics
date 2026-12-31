#!/bin/bash
# Lasota-Yorke constants valid for every map -1+H(s^alpha) with |H-G|<=1e-6, |H'-G'|<=1e-3, |H''-G''|<=1 (Theorem on the neighbourhood of f_L)
cd "$(dirname "$0")"; mkdir -p ../runs/nbhd; cd ../runs/nbhd
export MODEL=../../model/model_28.00.json INFLATE="1e-6 1e-3 1"
${BIN:-../../rigorous/bin}/verify > verify.log; ${BIN:-../../rigorous/bin}/ly 12 1e-4 > ly.log; tail -1 ly.log
