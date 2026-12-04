include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using Profile
cfg = cu38_config(); pot = runner_cu()
st = MCState(600.0, cfg, NVT(38), pot; max_displ=[0.3,0.1,0.1,0.1])
ms = MV.MoveStrategy(NVT(38))
for _ in 1:20; MV.mc_move!(st, ms); end
Profile.clear(); Profile.init(n=10^7, delay=0.0005)
@profile for _ in 1:600; MV.mc_move!(st, ms); end
Profile.print(format=:flat, sortedby=:count, mincount=40, noisefloor=2)
