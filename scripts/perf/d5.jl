include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools, InteractiveUtils
cfg = ne_fcc_config(2); bc = cfg.boundary_condition
function dd2!(out, p, pos, bc)
    @inbounds for i in eachindex(pos)
        out[i] = PT.Configurations.distance2(p, pos[i], bc)
    end
end
p = cfg[3] + SVector(0.1,0.2,0.3)
out = zeros(32); out2 = zeros(32)
dd2!(out, p, cfg.positions, bc)
@btime dd2!($out, $p, $(cfg.positions), $bc)
code_native(stdout, PT.Configurations.distance2, (SVector{3,Float64},SVector{3,Float64},CubicBC{Float64}); debuginfo=:none)
