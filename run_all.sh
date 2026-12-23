#!/bin/bash
# All test cases of cases.txt, 6 cores at a time (login node).
# Usage: run_all.sh <outdir> <cp2k.psmp> [<cp2k.psmp for the first part of the restarted run> [<only this number of MPI ranks>]]
# Before: source /etc/profile; module load chem CP2K/2026.2-foss-2025b-cpu; export CP2K_DATA_DIR=<tree>/data
here=$(cd $(dirname $0); pwd)
out=$1; bin=$2; bin_part1=${3:-$2}; only=${4:-0}
[ $only = 2 ] || awk -F' [|] ' '$3==1 {print $1}' $here/cases.txt | xargs -P 6 -I{} $here/run_case.sh {} 1 $out $bin $bin_part1
[ $only = 1 ] || awk -F' [|] ' '$3==2 {print $1}' $here/cases.txt | xargs -P 3 -I{} $here/run_case.sh {} 2 $out $bin $bin_part1
echo ALL_DONE
