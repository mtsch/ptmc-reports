include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools, InteractiveUtils
cfg = ne_fcc_config(2); bc = cfg.boundary_condition
a = cfg[1]; b = cfg[7]
@btime PT.Configurations.distance2($a, $b, $bc)
@btime round($(1.3))
f(v) = (s=0.0; for x in v; s += round(x); end; s)
v = rand(1000) .* 10
@btime f($v)
code_native(stdout, PT.Configurations.distance2, (SVector{3,Float64},SVector{3,Float64},CubicBC{Float64}); debuginfo=:none)
println(Sys.CPU_NAME)
