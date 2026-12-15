#!/bin/bash
# Ring test for each slope limiter of the transverse gradients, with the default clamp on the
# normal gradient (tc_alpha = 0.75 in 2-D) and with tc_alpha = 1.
# Usage: run_ring_limiters.sh <2-D executable> <output directory> [nprocs]
set -euo pipefail

exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
out=$2
np=${3:-1}
par=$(cd "$(dirname "$0")" && pwd)/par/ring2d.par

mkdir -p "$out/runs" "$out/pars"
cd "$out"

for limiter in MC vanleer minmod; do
  for opt in default alpha1; do
    name=ring_${limiter}_${opt}
    {
      echo " &filelist"
      echo "   base_filename = '$name'"
      echo " /"
      echo " &tc_list"
      echo "   tc_slope_limiter = '$limiter'"
      if [ "$opt" = alpha1 ]; then echo "   tc_alpha = 1.d0"; fi
      echo " /"
    } > "pars/$name.par"
    mpirun -np "$np" "$exe" -i "$par" "pars/$name.par" > "runs/$name.out" 2>&1 \
      || { echo "run $name failed, see runs/$name.out"; exit 1; }
  done
done
