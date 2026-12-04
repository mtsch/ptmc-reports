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
# identical code re-evaluated in the package module
@eval PT.Configurations function distance2(a::PositionVector, b::PositionVector, bc::CubicBC)
    b_x = b[1] + bc.box_length * round((a[1] - b[1]) / bc.box_length)
    b_y = b[2] + bc.box_length * round((a[2] - b[2]) / bc.box_length)
    b_z = b[3] + bc.box_length * round((a[3] - b[3]) / bc.box_length)
    return distance2(a, SVector(b_x, b_y, b_z))
end
dd2!(out2, p, cfg.positions, bc)
@btime dd2!($out2, $p, $(cfg.positions), $bc)
println("same: ", out == out2)
x = randn(1000); y = similar(x)
@btime $y .= round.($x)
@btime $y .= floor.($x .+ 0.5)
@btime $y .= $x ./ 3.0
f(x) = (s=0.0; @inbounds for v in x; s += round(v); end; s)
@btime f($x)
