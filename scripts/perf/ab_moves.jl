# A/B: same move sequence (same RNG seed) with the package code, then with the prototypes in
# OPTS (comma-separated files) loaded. Reports ns/move, B/move and the energy difference.
include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
function runmoves!(st, ms, n)
    acc = 0
    for _ in 1:n
        acc += MV.mc_move!(st, ms)
    end
    acc
end
temps = Dict("Ne13 sph NVT" => 10.0, "Ne55 sph NVT" => 10.0, "Ne32 cubic NPT" => 15.0, "Ne108 cubic NPT" => 15.0,
    "Cu38 EAM NVT" => 600.0, "Cu38 RuNNer NVT" => 600.0)
sys = systems(which=get(ENV, "ALL", "0") == "1" ? :all : :noRunner)
filter!(s -> occursin(get(ENV, "ONLY", ""), s[1]), sys)
nm(name) = occursin("RuNNer", name) ? 400 : 100_000
function measure(sys; reps=3)
    out = Dict{String,Any}()
    for (name, cfg, ens, pot) in sys
        st = MCState(temps[name], cfg, ens, pot; max_displ=[0.3, 0.05, 0.05, 0.05])
        ms = MV.MoveStrategy(ens)
        Random.seed!(1); runmoves!(deepcopy(st), ms, 50)
        best = Inf; bytes = 0; s = st
        for r in 1:reps
            Random.seed!(42)
            s = deepcopy(st)
            GC.gc()
            t = @timed runmoves!(s, ms, nm(name))
            best = min(best, t.time); bytes = t.bytes
        end
        out[name] = (best / nm(name) * 1e9, bytes / nm(name), s.en_tot, s.config.positions, s)
    end
    out
end
A = measure(sys)
for f in split(get(ENV, "OPTS", ""), ","; keepempty=false)
    include(joinpath(@__DIR__, f))
end
B = measure(sys)
for (name, _, _, _) in sys
    a, b = A[name], B[name]
    dpos = maximum(norm.(a[4] .- b[4]))
    println(rpad(name, 17), " base ", lpad(round(a[1], digits=1), 9), " ns ", lpad(round(Int, a[2]), 6), " B | opt ",
        lpad(round(b[1], digits=1), 9), " ns ", lpad(round(Int, b[2]), 6), " B | x", round(a[1] / b[1], digits=2),
        " | dE=", abs(a[3] - b[3]), " max|dpos|=", dpos)
end
