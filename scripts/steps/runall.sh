#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/steps
for sys in dimer ne13_solid ne13_liquid ne32_nvt ne32_npt ne32_npt_liquid ne32_slab; do for v in original gaussian scaled; do for s in 1 2 3; do echo "$sys $v $s"; done; done; done | \
  xargs -P 4 -L 1 bash -c 'NPROD=100000 julia --project=/home/user/ParallelTemperingMonteCarlo.jl compare.jl $0 $1 $2 2>&1 | grep "^system=" >> log.txt'
echo DONE >> log.txt
