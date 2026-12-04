include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools, InteractiveUtils
cfg = ne_fcc_config(2); bc = cfg.boundary_condition
out = zeros(32)
function dd!(out, p, cfg, bc)
    for (i, b) in enumerate(cfg)
        out[i] = PT.Configurations.distance2(p, b, bc)
    end
end
function dd2!(out, p, pos, bc)
    @inbounds for i in eachindex(pos)
        out[i] = PT.Configurations.distance2(p, pos[i], bc)
    end
end
p = cfg[3] + SVector(0.1,0.2,0.3)
@btime dd!($out, $p, $cfg, $bc)
@btime dd2!($out, $p, $(cfg.positions), $bc)
cfgs = ne13_config()
@btime dd!($out, $p, $cfgs, $(cfgs.boundary_condition))
@btime PT.Configurations.distance2($p, $(cfg[5]), $bc)
q = cfg[5]
g(p,q,bc) = (s=0.0; for k in 1:100; s+=PT.Configurations.distance2(p, q, bc); p = p + SVector(1e-3,0,0); end; s)
@btime g($p,$q,$bc)
@code_native debuginfo=:none dd2!(out, p, cfg.positions, bc)
