#!/bin/bash
# Where does the phi alternation of the decay test start to grow? The tilted-field case of
# run_decay_tests.sh with the theta edges (ghost cells fixed at the initial T) at 60-120 deg
# and at 30-150 deg, same cell size, for two slope limiters of the transverse gradients.
# Usage: run_decay_theta_range.sh <3-D executable> <output directory> [nprocs]
set -euo pipefail

exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
out=$2
np=${3:-1}
par=$(cd "$(dirname "$0")" && pwd)/par/decay3d.par

mkdir -p "$out/runs" "$out/pars"
cd "$out"
echo "name,limiter,theta_range,option,pert_type,pert_amp" > manifest.csv

for limiter in MC minmod; do
for range in narrow wide; do
for option in default both; do
for amp in 0.d0 0.00441; do
  if [ "$amp" = 0.d0 ]; then pt=0; tag=p0; else pt=1; tag=p1_a2; fi
  name=${limiter}_${range}_${option}_$tag
  {
    echo " &filelist"
    echo "   base_filename = '$name'"
    echo " /"
    echo " &usr_list"
    echo "   bg_type = 'coronal'"
    echo "   pert_type = $pt"
    echo "   pert_amp = $amp"
    echo "   b_chi_deg = 30"
    echo "   b_phi = 0"
    echo " /"
    echo " &tc_list"
    echo "   tc_slope_limiter = '$limiter'"
    if [ $option = both ]; then echo "   tc_alpha = 1.d0"; echo "   tc_face_kappa = .true."; fi
    echo " /"
    if [ $range = wide ]; then
      echo " &meshlist"
      echo "   domain_nx2 = 64"
      echo "   xprobmin2  = 0.08333333333333333d0"
      echo "   xprobmax2  = 0.41666666666666667d0"
      echo " /"
    fi
  } > "pars/$name.par"
  ${LAUNCH:-mpirun -np $np} "$exe" -i "$par" "pars/$name.par" > "runs/$name.out" 2>&1 \
    || { echo "run $name failed, see runs/$name.out"; exit 1; }
  echo "$name,$limiter,$range,$option,$pt,$amp" >> manifest.csv
done; done; done; done
echo "done: $(($(wc -l < manifest.csv)-1)) runs"
