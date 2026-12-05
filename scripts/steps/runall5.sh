#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/steps
J="julia --project=/home/user/ParallelTemperingMonteCarlo.jl compare_v.jl"
{
for r in "4 1" "2 1" "1 1" "1 2" "1 4" "1 8"; do
  set -- $r
  echo "$1 $2 ne32_npt 0.4 0.12"; echo "$1 $2 ne32_npt_vliq 0.6 0.2"; echo "$1 $2 ne108_npt 0.4 0.07"
done
} | xargs -P 4 -L 1 bash -c 'NAM=$0 NVOL=$1 FIXSTEP=$3 VSTEP=$4 NEQ=5000 NPROD=60000 '"$J"' $2 original 1 2>&1 | grep "^system=" | sed "s/^/nam=$0 nvol=$1 /" >> log5.txt'
echo DONE >> log5.txt
