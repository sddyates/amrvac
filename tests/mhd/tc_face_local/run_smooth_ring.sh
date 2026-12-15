#!/bin/bash
# Ring test with a smooth profile across the field, for every symmetric slope limiter, with the
# default tc_alpha and with 1, on 64 x 64 and 128 x 128 cells. 'full' is uniform along the field
# lines, so the exact solution does not change; 'arc' starts as an arc, as the sharp ring does.
# Usage: run_smooth_ring.sh <2-D executable> <output directory> [parallel runs]
set -euo pipefail

exe=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
out=$2
jobs=${3:-8}
par=$(cd "$(dirname "$0")" && pwd)/par

mkdir -p "$out/runs" "$out/pars"
cd "$out"
echo "name,start,cells,limiter,alpha" > manifest.csv
: > commands.txt

for start in full arc; do
for cells in 64 128; do
for limiter in no superbee MC mcbeta vanleer albada minmod; do
for alpha in 0.75 1; do
  name=${start}_${cells}_${limiter}_a${alpha}
  {
    echo " &filelist"
    echo "   base_filename = '${name}_'"
    echo " /"
    echo " &meshlist"
    echo "   domain_nx1 = $cells"
    echo "   domain_nx2 = $cells"
    echo " /"
    echo " &tc_list"
    echo "   tc_slope_limiter = '$limiter'"
    echo "   tc_alpha = $alpha"
    echo " /"
    echo " &usr_list"
    echo "   ring_sigma = 0.1"
    if [ $start = full ]; then echo "   ring_full = .true."; fi
    echo " /"
  } > "pars/$name.par"
  echo "$name,$start,$cells,$limiter,$alpha" >> manifest.csv
  echo "mpirun --bind-to none -np 1 $exe -i $par/ring2d.par pars/$name.par > runs/$name.out 2>&1 || echo FAILED $name" >> commands.txt
done; done; done
done

xargs -P "$jobs" -I{} bash -c "{}" < commands.txt | tee failed.txt
echo "done: $(wc -l < commands.txt) runs, $(wc -l < failed.txt) failed"
