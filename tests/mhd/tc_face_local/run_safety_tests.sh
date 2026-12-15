#!/bin/bash
# Ring (2-D) and steep-front (3-D) tests, conduction only, for each option set.
# Usage: run_safety_tests.sh <2-D executable> <3-D executable> <output directory> [nprocs]
set -euo pipefail

exe2=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
exe3=$(cd "$(dirname "$2")" && pwd)/$(basename "$2")
out=$3
np=${4:-1}
par=$(cd "$(dirname "$0")" && pwd)/par

mkdir -p "$out/runs" "$out/pars"
cd "$out"

run_case () {
  local exe=$1 base=$2 name=$3 opt=$4
  local f=pars/$name.par
  {
    echo " &filelist"
    echo "   base_filename = '$name'"
    echo " /"
    echo " &tc_list"
    case $opt in
      alpha1) echo "   tc_alpha = 1.d0" ;;
      facek)  echo "   tc_face_kappa = .true." ;;
      both)   echo "   tc_alpha = 1.d0"; echo "   tc_face_kappa = .true." ;;
    esac
    echo " /"
  } > "$f"
  mpirun -np "$np" "$exe" -i "$par/$base.par" "$f" > "runs/$name.out" 2>&1 \
    || echo "run $name failed, see runs/$name.out"
}

# constant kappa in the ring test, so tc_face_kappa has nothing to change there
for opt in default alpha1; do
  run_case "$exe2" ring2d "ring_$opt" "$opt"
done
for opt in default alpha1 facek both; do
  run_case "$exe3" front3d "front_$opt" "$opt"
done
