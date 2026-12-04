# Per-move timing: run nmoves MC moves on a single state at fixed seed.
include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
const OPT = get(ENV, "OPT", "")
isempty(OPT) || include(OPT)
function runmoves!(st, ms, n)
    acc = 0
    for _ in 1:n
        acc += MV.mc_move!(st, ms)
    end
    acc
end
temps = Dict("Ne13 sph NVT"=>10.0, "Ne55 sph NVT"=>10.0, "Ne32 cubic NPT"=>15.0, "Ne108 cubic NPT"=>15.0,
             "Cu38 EAM NVT"=>600.0, "Cu38 RuNNer NVT"=>600.0)
for (name, cfg, ens, pot) in systems()
    st = MCState(temps[name], cfg, ens, pot; max_displ=[0.3, 0.05, 0.05, 0.05])
    ms = MV.MoveStrategy(ens)
    n = occursin("RuNNer", name) ? 2000 : 200_000
    Random.seed!(1); runmoves!(deepcopy(st), ms, 100)  # compile
    Random.seed!(42)
    s = deepcopy(st)
    GC.gc()
    stats = @timed runmoves!(s, ms, n)
    efresh = fresh_energy(s)
    println(rpad(name, 18), "  ", round(stats.time / n * 1e9, digits=1), " ns/move  ",
        round(stats.bytes / n, digits=1), " B/move  acc=", round(stats.value / n, digits=3),
        "  E=", s.en_tot, "  |E-Efresh|=", abs(s.en_tot - efresh))
end
