#!/bin/bash
export PATH=/tmp/claude-0/s/602108032885/scratchpad/julia-1.11.7/bin:$PATH
cd /tmp/claude-0/s/602108032885/scratchpad/ratio
J="julia --project=/home/user/ParallelTemperingMonteCarlo.jl"
{
for s in 1 2 3; do for r in 0.0769 0.25 0.5 1 2 4 8; do echo "exchratio.jl $r $s"; done; done
for s in 1 2; do for sys in ne32_npt ne108_npt ne32_npt_vliq; do for p in 1 0.5 0.25 0.125; do echo "volratio.jl $sys $p $s"; done; done; done
} | xargs -P 4 -L 1 bash -c "$J \$0 \$1 \$2 \$3 2>&1 | grep -E '^(r|system)=' >> log.txt"
echo DONE >> log.txt
