#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/eq
J="julia -t 4 --project=/home/user/ParallelTemperingMonteCarlo.jl"
run() { $J expA_ne55.jl "$@" 2>&1 | grep -v WARNING | tail -1 >> logA.txt; }
run deo 101 1000000
$J optgrid.jl results/ne55_deo_101_1000000.jls 51 optgrid_ne55.jls >> logA.txt 2>&1
for s in 1 2 3 4; do run package $s 110000; run deo $s 110000; run optgrid_deo $s 110000; done
for s in 1 2; do run deo10 $s 110000; run deo_eqadapt $s 110000; run optgrid_package $s 110000; done
run package 101 1000000
echo DONE >> logA.txt
