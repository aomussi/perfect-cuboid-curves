#!/bin/sh
# Reproduces the computations of Appendix A from scratch.
# Usage (from any directory):  sh run_all.sh
# Needs only python3 and its standard library. Outputs go to out/run/.
cd "$(dirname "$0")" || exit 1
mkdir -p out/run
P="python3 -I"
step() { name=$1; shift; t0=$(date +%s); "$@" > "out/run/$name.log" 2>&1; rc=$?; t1=$(date +%s); echo "$name exit=$rc time=$((t1-t0))s"; }
python3 --version
# A.1 group data: G_4, K_4, F
step A1_g4 $P g4.py out/run/g4.pkl
# A.2 torsion in Gamma_P (also writes prop32/gp.pkl and prop32/g2.pkl)
step A2_checks sh -c 'cd prop32 && python3 -I checks.py ../out/run/g4.pkl'
# A.3 the cusp
step A3_cusp $P prop32/cusp.py out/run/g4.pkl
# A.4 mirror curves for Gamma_P and, as a control, for Lambda; determinant condition
step A4_mirrors_GammaP $P prop32/mirrors.py prop32/gp.pkl
step A4_mirrors_Lambda $P prop32/mirrors.py out/run/g4.pkl
step A4_detcheck sh -c 'cd prop32 && python3 -I detcheck2.py ../out/run/g4.pkl K4 1:0,0:0,0:0 1:0,1:0,1:0'
# A.5 complex geodesics: table rows, determinant condition, sweep, crossing test
step A5_geod $P geod_fixed.py out/run/g4.pkl 1:0,1:0,1:0 1:0,0:0,0:0 1:1,1:0,1:0 2:0,1:0,1:0 2:1,1:0,1:0
step A5_detcheck sh -c 'cd prop32 && python3 -I detcheck2.py ../out/run/g4.pkl F 1:0,1:0,1:0 1:0,0:0,0:0 1:1,1:0,1:0 2:0,1:0,1:0 2:1,1:0,1:0'
step A5_sweep $P sweep_fixed.py out/run/g4.pkl 10 2
step A5_crossing $P crossing_test.py out/run/A5_sweep.log 3
