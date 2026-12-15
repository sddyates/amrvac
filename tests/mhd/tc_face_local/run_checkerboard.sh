#!/bin/bash
# Checkerboard in T on a background gradient: how its decay depends on the gradient. A is the
# relative change the checkerboard makes to the face gradient, A = 2 pert_amp/grad_cell; inf
# has no background gradient. Each pattern run has a partner without the pattern.
#   aligned: 2-D Cartesian, B along x, tc_alpha 0.75 (2-D default), 0.85 (3-D default) and 1
#   tilted:  B 30 deg from x, every symmetric limiter, tc_alpha 0.75 and 1
#   stripes: null case, alternating across B only
#   sph:     3-D spherical, radial B, cells alternating in r and phi (the routine for
#            non-uniform grids), default options against tc_alpha = 1 with tc_face_kappa
# Usage: run_checkerboard.sh <2-D executable> <3-D executable> <output directory> [parallel runs]
set -euo pipefail

exe2=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
exe3=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
out=$3
jobs=${4:-8}
par=$(cd "$(dirname "$0")" && pwd)/par
levels="inf 10 1 0.5 0.25 0.1 0.02"
limiters="no superbee MC mcbeta vanleer albada minmod"
amp=5e-5

mkdir -p "$out/runs" "$out/pars"
cd "$out"
echo "name,set,kappa,alpha,face_kappa,limiter,b_deg,A,pert_type" > manifest.csv
: > commands.txt

# add_case <set> <const|spitzer> <alpha> <koff|kon> <limiter> <angle> <A> <pert_type>
add_case () {
  local set=$1 kappa=$2 alpha=$3 fk=$4 limiter=$5 chi=$6 A=$7 pt=$8
  local name=${set}_${kappa}_a${alpha}_${fk}_${limiter}_A${A}_p${pt} exe=$exe2 base=checker2d
  local grad
  grad=$(awk -v a="$A" -v d=$amp 'BEGIN{printf "%.17g", (a=="inf") ? 0 : 2*d/a}')
  {
    echo " &filelist"
    echo "   base_filename = '${name}_'"
    echo " /"
    echo " &tc_list"
    echo "   tc_slope_limiter = '$limiter'"
    echo "   tc_alpha = $alpha"
    if [ "$fk" = kon ]; then echo "   tc_face_kappa = .true."; fi
    if [ "$kappa" = const ]; then echo "   tc_k_para = 3.1083295343895326d-2"; fi
    echo " /"
    echo " &usr_list"
    echo "   test_case = 'checkerboard'"
    echo "   b_chi_deg = $chi"
    echo "   grad_cell = $grad"
    echo "   pert_type = $pt"
    echo "   pert_amp  = $amp"
    echo " /"
    if [ "$set" = sph ]; then
      # dr = 1/32 makes the two-point decay rate 84.88 at T = 1, so times are 1/84.88 of
      # those of the Cartesian runs
      echo " &meshlist"
      echo "   domain_nx1 = 64"
      echo "   domain_nx2 = 16"
      echo "   xprobmin2  = 0.20833333333333333d0"
      echo "   xprobmax2  = 0.29166666666666667d0"
      echo " /"
      echo " &savelist"
      echo "   dtsave_dat = 0.00589d0"
      echo " /"
      echo " &stoplist"
      echo "   time_max = 0.18848d0"
      echo " /"
      echo " &paramlist"
      echo "   dtpar = 0.000589d0"
      echo " /"
    fi
  } > "pars/$name.par"
  if [ "$set" = sph ]; then exe=$exe3; base=decay3d; fi
  echo "$name,$set,$kappa,$alpha,$fk,$limiter,$chi,$A,$pt" >> manifest.csv
  echo "mpirun --bind-to none -np 1 $exe -i $par/$base.par pars/$name.par > runs/$name.out 2>&1 || echo FAILED $name" >> commands.txt
}

for A in $levels; do
  for pt in 0 1; do
    for kappa in const spitzer; do
      for alpha in 0.75 0.85 1; do
        add_case aligned $kappa $alpha koff MC 0 "$A" $pt
      done
      for limiter in $limiters; do
        for alpha in 0.75 1; do
          add_case tilted $kappa $alpha koff "$limiter" 30 "$A" $pt
        done
      done
    done
  done
done
for A in inf 0.1; do
  for alpha in 0.75 1; do
    for pt in 0 2; do add_case stripes const $alpha koff MC 0 "$A" $pt; done
  done
done
for A in inf 1 0.1 0.02; do
  for pt in 0 1; do
    for kappa in const spitzer; do
      add_case sph $kappa 0.85 koff MC 0 "$A" $pt
      add_case sph $kappa 1 kon MC 0 "$A" $pt
    done
  done
done

xargs -P "$jobs" -I{} bash -c "{}" < commands.txt | tee failed.txt
echo "done: $(wc -l < commands.txt) runs, $(wc -l < failed.txt) failed"
