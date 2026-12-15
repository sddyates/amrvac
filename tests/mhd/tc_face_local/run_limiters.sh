#!/bin/bash
# Ring (2-D), steep front (3-D) and decay (3-D) tests for every symmetric slope limiter of the
# transverse gradients, with the default tc_alpha and with 1, and tc_face_kappa off and on.
# The ring test has constant kappa, so tc_face_kappa has nothing to change there. The decay
# test has the field tilted 30 deg in the r-theta plane and its theta edges at 30-150 deg.
# Usage: run_limiters.sh <2-D executable> <3-D executable> <output directory> [nprocs]
set -euo pipefail

exe2=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
exe3=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
out=$3
np=${4:-1}
par=$(cd "$(dirname "$0")" && pwd)/par
limiters=${LIMITERS:-no minmod MC mcbeta superbee vanleer albada}

mkdir -p "$out/runs" "$out/pars"
cd "$out"
echo "name,test,limiter,alpha,face_kappa,pert_type,status" > manifest.csv

# run_case <exe> <base par> <test> <limiter> <default|alpha1> <koff|kon> [pert_type]
run_case () {
  local exe=$1 base=$2 test=$3 limiter=$4 alpha=$5 kappa=$6 pt=${7:-}
  local name=${test}_${limiter}_${alpha}_${kappa}${pt:+_p$pt} status=ok
  {
    echo " &filelist"
    echo "   base_filename = '${name}_'"
    echo " /"
    echo " &tc_list"
    echo "   tc_slope_limiter = '$limiter'"
    if [ "$alpha" = alpha1 ]; then echo "   tc_alpha = 1.d0"; fi
    if [ "$kappa" = kon ]; then echo "   tc_face_kappa = .true."; fi
    echo " /"
    if [ "$test" = decay ]; then
      echo " &meshlist"
      echo "   domain_nx2 = 64"
      echo "   xprobmin2  = 0.08333333333333333d0"
      echo "   xprobmax2  = 0.41666666666666667d0"
      echo " /"
      echo " &usr_list"
      echo "   bg_type = 'coronal'"
      echo "   b_chi_deg = 30"
      echo "   pert_type = $pt"
      if [ "$pt" = 1 ]; then echo "   pert_amp = 0.00441"; fi
      echo " /"
    fi
  } > "pars/$name.par"
  # an unsafe limiter may stop its run (T < 0), which is a result: record it and go on
  mpirun -np "$np" "$exe" -i "$par/$base.par" "pars/$name.par" > "runs/$name.out" 2>&1 \
    || { status=failed; echo "run $name failed, see runs/$name.out"; }
  echo "$name,$test,$limiter,$alpha,$kappa,$pt,$status" >> manifest.csv
}

for limiter in $limiters; do
  for alpha in default alpha1; do
    run_case "$exe2" ring2d ring "$limiter" $alpha koff
    for kappa in koff kon; do
      run_case "$exe3" front3d front "$limiter" $alpha $kappa
      run_case "$exe3" decay3d decay "$limiter" $alpha $kappa 0
      run_case "$exe3" decay3d decay "$limiter" $alpha $kappa 1
    done
  done
done
echo "done: $(($(wc -l < manifest.csv)-1)) runs, $(grep -c failed manifest.csv || true) failed"
