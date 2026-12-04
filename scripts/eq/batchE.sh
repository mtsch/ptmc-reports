#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/eq
until grep -q DONE logD.txt 2>/dev/null; do sleep 30; done
J="julia -t 4 --project=/home/user/ParallelTemperingMonteCarlo.jl"
run() { $J expA_ne55.jl "$@" 2>&1 | grep -v WARNING | tail -1 >> logE.txt; }
for s in 1 2 3 4; do run deo_hot $s 110000; run package_hot $s 110000; done
run deo_hot 101 1000000
run deo 102 3000000
echo DONE >> logE.txt
