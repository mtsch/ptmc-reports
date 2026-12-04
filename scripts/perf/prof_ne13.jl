include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
include("opt_dist.jl"); include("opt_elj.jl")
using Profile
st = MCState(10.0, ne13_config(), NVT(13), ne_potential(); max_displ=[0.3,0.1,0.1,0.1])
ms = MV.MoveStrategy(NVT(13))
f(st, ms, n) = for _ in 1:n; MV.mc_move!(st, ms); end
f(st, ms, 1000)
Profile.clear(); Profile.init(n=10^7, delay=0.00005)
@profile f(st, ms, 3_000_000)
Profile.print(format=:flat, sortedby=:count, mincount=150, noisefloor=1, C=false)
