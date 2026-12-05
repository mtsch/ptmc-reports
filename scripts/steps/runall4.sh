#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/steps
until grep -q DONE log3.txt 2>/dev/null; do sleep 30; done
J="julia --project=/home/user/ParallelTemperingMonteCarlo.jl compare_v.jl"
G="0.01 0.02 0.04 0.07 0.1 0.15 0.2 0.3 0.45 0.7"
{
for f in $G; do echo "$f ne32_npt 0.4"; echo "$f ne32_npt_vliq 0.6"; echo "$f ne108_npt 0.4"; done
} | xargs -P 4 -L 1 bash -c 'VSTEP=$0 FIXSTEP=$2 NEQ=5000 NPROD=60000 '"$J"' $1 original 1 2>&1 | grep "^system=" | sed "s/^/vstep=$0 /" >> log4.txt'
echo DONE >> log4.txt
