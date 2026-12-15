#!/bin/bash
# Decay test (step 7): grid-scale T patterns evolved by conduction alone, B frozen, for the
# default options and the face-local ones. Each pattern run has an unperturbed partner, so
# the pattern is T(pattern) - T(unperturbed) at the same time.
# Usage: run_decay_tests.sh <3-D executable> <output directory> [nprocs]
set -euo pipefail

exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
out=$2
np=${3:-1}
par=$(cd "$(dirname "$0")" && pwd)/par/decay3d.par

mkdir -p "$out/runs" "$out/pars"
cd "$out"
manifest=manifest.csv
echo "name,bg_type,kappa,option,b_chi_deg,b_phi,pert_type,pert_amp" > $manifest
kappa_const=3.1083295343895326d-2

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
      both)   echo "   tc_alpha = 1.d0"; echo "   tc_face_kappa = .true." ;;
    esac
    echo " /"
    if [ -n "${EXTRA_PAR:-}" ]; then cat "$EXTRA_PAR"; fi
  } > "$f"
  mpirun -np "$np" "$exe" -i "$par" "$f" > "runs/$name.out" 2>&1 \
    || { echo "run $name failed, see runs/$name.out"; exit 1; }
  echo "$name,$bg,$kap,$opt,$chi,$bph,$pt,$amp" >> $manifest
}

# A_lin = 6.80 pert_amp: 0.03 lies inside the band the default limiter hides
# (1 - alpha to 1/alpha - 1 = 0.15-0.18), 0.3 outside it
# radial b, constant kappa: tc_alpha = 1 is the face-local reference here (operator test)
for opt in default alpha1; do
  tag=linear_const_${opt}_chi0_bphi0
  run_case "${tag}_p0" linear const $opt 0 0 0 0.d0
  run_case "${tag}_p1_a2" linear const $opt 0 0 1 0.00441
  run_case "${tag}_p1_a5" linear const $opt 0 0 1 0.0441
  run_case "${tag}_p2_a2" linear const $opt 0 0 2 0.00441
done
# field in the r-theta plane, Spitzer kappa: both options against the default
for opt in default both; do
  tag=coronal_spitzer_${opt}_chi30_bphi0
  run_case "${tag}_p0" coronal spitzer $opt 30 0 0 0.d0
  run_case "${tag}_p1_a2" coronal spitzer $opt 30 0 1 0.00441
  run_case "${tag}_p1_a5" coronal spitzer $opt 30 0 1 0.0441
done
echo "done: $(($(wc -l < $manifest)-1)) runs"
