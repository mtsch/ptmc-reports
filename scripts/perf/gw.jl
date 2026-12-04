include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools, InteractiveUtils
cfg = ne_fcc_config(2)
st = MCState(10.0, cfg, npt_ensemble(32), ne_potential())
ad = MV.AtomDisplacement()
@code_warntype MV.generate_move!(ad, st)
st2 = MCState(10.0, cfg, NVT(32), ne_potential())
@btime MV.generate_move!($ad, $st2)
@btime MV.generate_move!($ad, $st)
