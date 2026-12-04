#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/eq
true
J="julia -t 4 --project=/home/user/ParallelTemperingMonteCarlo.jl"
for s in 1 2; do for sc in package deo; do for st in fcc ico; do
  $J expB_ne38.jl $sc $st $s 3000000 2>&1 | grep -v WARNING | tail -1 >> logB.txt
done; done; done
echo DONE >> logB.txt
for s in 1 2; do for sc in package deo; do
  $J expD_ne32npt.jl $sc $s 1000000 2>&1 | grep -v WARNING | tail -1 >> logD.txt
done; done
echo DONE >> logD.txt
