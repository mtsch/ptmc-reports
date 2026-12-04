#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/eq
until grep -q DONE logE.txt 2>/dev/null; do sleep 30; done
J="julia -t 4 --project=/home/user/ParallelTemperingMonteCarlo.jl"
for s in 1 2; do for sc in deo_hot package_hot; do
  $J expD_ne32npt.jl $sc $s 1000000 2>&1 | grep -v WARNING | tail -2 >> logF.txt
done; done
echo DONE >> logF.txt
