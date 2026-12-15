#!/bin/bash
# Operator sweep: one conduction step for each pattern, amplitude, field and option set,
# plus the unperturbed run each pattern is compared against.
# Usage: run_operator_sweep.sh <amrvac executable> <output directory> [nprocs] [ndim]
# ndim 2 runs the (r, theta) control with the theta and r patterns (P3, P4) only and the
# fields in the r-theta plane.
# Writes <output directory>/manifest.csv, one row per run, and the runs under runs/.
set -euo pipefail

exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
out=$2
np=${3:-1}
ndim=${4:-3}
par=$(cd "$(dirname "$0")" && pwd)/par/op${ndim}d.par

mkdir -p "$out/runs" "$out/pars"
cd "$out"
manifest=manifest.csv
echo "name,bg_type,kappa,option,b_chi_deg,b_phi,pert_type,pert_amp" > $manifest

# Spitzer kappa0 in code units at unit_temperature = 1 MK, from the run log
# ("Spitzer MHD: par:"); the constant-kappa runs use it so both have the same scale at 1 MK
kappa_const=3.1083295343895326d-2

# pert_amp eps for target A = max|eps h'|/|dT0/dr| on the linear background:
# max|h'| = 4 sin^3(60) cos(60) pi/1.2 = 3.4009, dT0/dr = 0.5
amps="0.00147 0.00441 0.0147 0.0294 0.0441 0.0735"
if [ "$ndim" = 3 ]; then
  fields="0:0 30:0 30:0.05 30:0.2"
  patterns="1 2 3"
else
  fields="0:0 30:0"
  patterns="3"
fi

run_case () {
  local name=$1 bg=$2 kap=$3 opt=$4 chi=$5 bph=$6 pt=$7 amp=$8
  local f=pars/$name.par
  {
    echo " &filelist"
    echo "   base_filename = '$name'"
    echo " /"
    echo " &usr_list"
    echo "   bg_type = '$bg'"
    echo "   pert_type = $pt"
    echo "   pert_amp = $amp"
    echo "   b_chi_deg = $chi"
    echo "   b_phi = $bph"
    echo " /"
    echo " &tc_list"
    if [ "$kap" = const ]; then echo "   tc_k_para = $kappa_const"; fi
    case $opt in
      alpha1) echo "   tc_alpha = 1.d0" ;;
      facek)  echo "   tc_face_kappa = .true." ;;
      both)   echo "   tc_alpha = 1.d0"; echo "   tc_face_kappa = .true." ;;
    esac
    echo " /"
  } > "$f"
  mpirun -np "$np" "$exe" -i "$par" "$f" > "runs/$name.out" 2>&1 \
    || { echo "run $name failed, see runs/$name.out"; exit 1; }
  echo "$name,$bg,$kap,$opt,$chi,$bph,$pt,$amp" >> $manifest
}

for setup in linear:const coronal:spitzer; do
  bg=${setup%%:*}; kap=${setup##*:}
  if [ "$kap" = const ]; then opts="default alpha1"; else opts="default alpha1 facek both"; fi
  for opt in $opts; do
    for fld in $fields; do
      chi=${fld%%:*}; bph=${fld##*:}
      tag=${bg}_${kap}_${opt}_chi${chi}_bphi${bph}
      run_case "${tag}_p0" "$bg" "$kap" "$opt" "$chi" "$bph" 0 0.d0
      for pt in $patterns; do
        ia=0
        for a in $amps; do
          ia=$((ia+1))
          run_case "${tag}_p${pt}_a${ia}" "$bg" "$kap" "$opt" "$chi" "$bph" $pt "$a"
        done
      done
      run_case "${tag}_p4_a1" "$bg" "$kap" "$opt" "$chi" "$bph" 4 0.01
    done
  done
done
echo "done: $(($(wc -l < $manifest)-1)) runs"
