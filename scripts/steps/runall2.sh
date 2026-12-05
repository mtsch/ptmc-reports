#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/steps
J="julia --project=/home/user/ParallelTemperingMonteCarlo.jl compare.jl"
{
for sys in ne13_solid ne13_liquid ne32_liquid ne64_aniso; do for v in original gaussian scaled; do for s in 1 2 3; do echo "0 $sys $v $s"; done; done; done
for sys in ne13_solid ne32_nvt ne64_aniso; do for v in original gaussian scaled; do for f in 0.05 0.1 0.15 0.2 0.3 0.4 0.55 0.75; do echo "$f $sys $v 1"; done; done; done
} | xargs -P 4 -L 1 bash -c 'if [ "$0" = "0" ]; then NPROD=100000 '"$J"' $1 $2 $3; else FIXSTEP=$0 NEQ=5000 NPROD=40000 '"$J"' $1 $2 $3; fi 2>&1 | grep "^system=" >> log2.txt'
echo DONE >> log2.txt
