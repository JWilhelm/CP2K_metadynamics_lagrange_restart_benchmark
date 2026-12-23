#!/bin/bash
# One test case: copy its inputs to <outdir>/<case> and run "continuous" and "restarted" in the order of order.txt.
# Usage: run_case.sh <case> <MPI ranks> <outdir> <cp2k.psmp> [<cp2k.psmp for the first part of the restarted run>]
# (the optional second binary tests a restart file written by another CP2K version)
case=$1; ranks=$2; out=$3; bin=$4; bin_part1=${5:-$4}
here=$(cd $(dirname $0); pwd)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $out; rm -rf $out/$case; cp -r $here/inputs/$case $out/$case
for part in continuous restarted; do
  cd $out/$case/$part
  for name in $(cat order.txt); do
    b=$bin; [ $name = part1 ] && b=$bin_part1
    [ -f $name.sh ] && bash $name.sh
    nice -n 10 mpirun --bind-to none -n $ranks $b -i $name.inp -o $name.out > $name.stdout 2>&1
  done
  rm -f *.restart.bak-* WALKER_*.data_*
done
