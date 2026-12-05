#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/steps
J="julia --project=/home/user/ParallelTemperingMonteCarlo.jl compare.jl"
G="0.05 0.1 0.15 0.2 0.3 0.4 0.55 0.75 1.0"
{
for f in $G; do echo "$f cu38_runner_600 500 4000"; done
for sys in ne55_5 ne55_8 ne55_11 ne55_14 ne55_18 ne32_liquid ne13_liquid; do for f in $G; do echo "$f $sys 5000 60000"; done; done
for sys in cu38_eam_400 cu38_eam_1000; do for f in $G; do echo "$f $sys 5000 40000"; done; done
} | xargs -P 4 -L 1 bash -c 'FIXSTEP=$0 NEQ=$2 NPROD=$3 '"$J"' $1 original 1 2>&1 | grep "^system=" | sed "s/^/step=$0 /" >> log3.txt'
julia --project=/home/user/ParallelTemperingMonteCarlo.jl timecost.jl 2>&1 | grep -v WARN >> timecost.txt
echo DONE >> log3.txt
