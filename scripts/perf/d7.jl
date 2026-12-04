include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools, InteractiveUtils
cfg = ne_fcc_config(2); bc = cfg.boundary_condition
function dd2!(out, p, pos, bc)
    @inbounds for i in eachindex(pos)
        out[i] = PT.Configurations.distance2(p, pos[i], bc)
    end
end
p = cfg[3] + SVector(0.1,0.2,0.3)
out = zeros(32); out2 = zeros(32); out3 = zeros(32)
dd2!(out, p, cfg.positions, bc)
@btime dd2!($out, $p, $(cfg.positions), $bc)
@eval PT.Configurations @inline function distance2(a::PositionVector, b::PositionVector, bc::CubicBC)
    b_x = b[1] + bc.box_length * round((a[1] - b[1]) / bc.box_length)
    b_y = b[2] + bc.box_length * round((a[2] - b[2]) / bc.box_length)
    b_z = b[3] + bc.box_length * round((a[3] - b[3]) / bc.box_length)
    return distance2(a, SVector(b_x, b_y, b_z))
end
dd2!(out2, p, cfg.positions, bc)
@btime dd2!($out2, $p, $(cfg.positions), $bc)
println("same: ", out == out2)
@eval PT.Configurations @inline function distance2(a::PositionVector, b::PositionVector, bc::CubicBC)
    L = bc.box_length
    d = a - b
    d = d - L * round.(d * inv(L))
    return d ⋅ d
end
dd2!(out3, p, cfg.positions, bc)
@btime dd2!($out3, $p, $(cfg.positions), $bc)
println("maxdiff: ", maximum(abs.(out .- out3)), " rel ", maximum(abs.(out .- out3) ./ out))
code_native(dd2!, (Vector{Float64}, SVector{3,Float64}, Vector{SVector{3,Float64}}, CubicBC{Float64}); debuginfo=:none)
