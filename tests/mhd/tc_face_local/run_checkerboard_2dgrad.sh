#!/bin/bash
# Checkerboard in T on a background gradient with a component along both x and y, 2-D
# Cartesian, B 30 deg from x. psi is the angle of the gradient to x: 45 deg, and 120 deg, across
# B, so that T is constant along each field line. A = 2 pert_amp/(size of the gradient per cell).
# Each pattern run has a partner without the pattern.
# Usage: run_checkerboard_2dgrad.sh <2-D executable> <output directory> [parallel runs]
set -euo pipefail

exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
out=$2
jobs=${3:-8}
par=$(cd "$(dirname "$0")" && pwd)/par
amp=5e-5

mkdir -p "$out/runs" "$out/pars"
cd "$out"
echo "name,kappa,alpha,limiter,b_deg,psi_deg,A,pert_type" > manifest.csv
: > commands.txt

for psi in 45 120; do
for A in 1 0.25 0.1 0.02; do
  read -r gx gy < <(awk -v a=$A -v d=$amp -v p=$psi \
    'BEGIN{g=2*d/a; r=p*atan2(0,-1)/180; printf "%.17g %.17g\n", g*cos(r), g*sin(r)}')
  for kappa in const spitzer; do
  for alpha in 0.75 1; do
  for limiter in no superbee MC mcbeta vanleer albada minmod; do
  for pt in 0 1; do
    name=psi${psi}_${kappa}_a${alpha}_${limiter}_A${A}_p${pt}
    {
      echo " &filelist"
      echo "   base_filename = '${name}_'"
      echo " /"
      echo " &boundlist"
      echo "   typeboundary_min2 = 6*'special'"
      echo "   typeboundary_max2 = 6*'special'"
      echo " /"
      echo " &meshlist"
      echo "   domain_nx1 = 64"
      echo "   domain_nx2 = 64"
      echo "   xprobmax1  = 18.425864265833881d0"
      echo "   xprobmax2  = 18.425864265833881d0"
      echo " /"
      echo " &tc_list"
      echo "   tc_slope_limiter = '$limiter'"
      echo "   tc_alpha = $alpha"
      if [ $kappa = const ]; then echo "   tc_k_para = 3.1083295343895326d-2"; fi
      echo " /"
      echo " &usr_list"
      echo "   b_chi_deg  = 30"
      echo "   grad_cell  = $gx"
      echo "   grad_cell2 = $gy"
      echo "   pert_type  = $pt"
      echo " /"
    } > "pars/$name.par"
    echo "$name,$kappa,$alpha,$limiter,30,$psi,$A,$pt" >> manifest.csv
    echo "mpirun --bind-to none -np 1 $exe -i $par/checker2d.par pars/$name.par > runs/$name.out 2>&1 || echo FAILED $name" >> commands.txt
  done; done; done; done
done
done

xargs -P "$jobs" -I{} bash -c "{}" < commands.txt | tee failed.txt
echo "done: $(wc -l < commands.txt) runs, $(wc -l < failed.txt) failed"
