include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools
cfg = ne_fcc_config(2); bc = cfg.boundary_condition
out = zeros(32); out2 = zeros(32)
function dd2!(out, p, pos, bc)
    @inbounds for i in eachindex(pos)
        out[i] = PT.Configurations.distance2(p, pos[i], bc)
    end
end
@inline function d2fast(a, b, L, invL)
    d = a - b
    d = d - L * round.(d * invL)
    return d ⋅ d
end
function dd3!(out, p, pos, bc)
    L = bc.box_length; invL = inv(L)
    @inbounds for i in eachindex(pos)
        out[i] = d2fast(p, pos[i], L, invL)
    end
end
@inline function d2div(a, b, L)
    d = a - b
    d = d - L * round.(d / L)
    return d ⋅ d
end
function dd4!(out, p, pos, bc)
    L = bc.box_length
    @inbounds for i in eachindex(pos)
        out[i] = d2div(p, pos[i], L)
    end
end
p = cfg[3] + SVector(0.1,0.2,0.3)
@btime dd2!($out, $p, $(cfg.positions), $bc)
@btime dd3!($out2, $p, $(cfg.positions), $bc)
@btime dd4!($out2, $p, $(cfg.positions), $bc)
dd2!(out, p, cfg.positions, bc); dd3!(out2, p, cfg.positions, bc); println(maximum(abs.(out .- out2)))
x = rand(1000); y = similar(x)
@btime $y .= round.($x .* 3.7)
@btime $y .= $x ./ 3.7
@btime $y .= floor.($x .* 3.7)
@btime $y .= unsafe_trunc.(Int, $x .* 3.7)
@inline function d2orig(a, b, bc)
    b_x = b[1] + bc.box_length * round((a[1] - b[1]) / bc.box_length)
    b_y = b[2] + bc.box_length * round((a[2] - b[2]) / bc.box_length)
    b_z = b[3] + bc.box_length * round((a[3] - b[3]) / bc.box_length)
    return PT.Configurations.distance2(a, SVector(b_x, b_y, b_z))
end
function dd5!(out, p, pos, bc)
    @inbounds for i in eachindex(pos)
        out[i] = d2orig(p, pos[i], bc)
    end
end
@btime dd5!($out2, $p, $(cfg.positions), $bc)
dd5!(out2, p, cfg.positions, bc); println(out == out2)
