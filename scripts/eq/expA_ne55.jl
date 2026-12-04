# Experiment A: Ne55, 51 temperatures 5–20 K (same set-up as test/testing_data/neon-55-100K).
# Usage: julia -t 4 expA_ne55.jl <variant> <seed> <n_cycles>
include("setup.jl"); include("driver.jl"); include("analyse.jl")
variant, seed, n_cycles = ARGS[1], parse(Int, ARGS[2]), parse(Int, ARGS[3])
pot = ne_potential()
conf = ne55_config()
N = length(conf)
n_traj = 51
temps = collect(TempGrid{n_traj}(5.0, 20.0).t_grid)
if startswith(variant, "optgrid")
    temps = deserialize("optgrid_ne55.jls")
end
if endswith(variant, "_hot")
    # all replicas start from a liquid configuration equilibrated at 16 K
    let st = MCState(16.0, conf, NVT(N), pot; max_displ=[0.8, 0.1, 0.1, 0.1]), ms = MoveStrategy(NVT(N))
        Random.seed!(seed + 5000)
        for _ in 1:(30_000 * N); mc_move!(st, ms); end
        global conf = Config(copy(st.config.positions), st.config.boundary_condition)
    end
end
opts = Dict(
    "package" => PTOptions(),
    "deo" => PTOptions(exchange=:deo),
    "deo10" => PTOptions(exchange=:deo, exch_every=10),
    "deo_eqadapt" => PTOptions(exchange=:deo, adapt=:eq_only, eq_cycles=n_cycles ÷ 6),
    "optgrid_deo" => PTOptions(exchange=:deo),
    "optgrid_package" => PTOptions(),
    "deo_hot" => PTOptions(exchange=:deo),
    "package_hot" => PTOptions(),
)[variant]
t = @elapsed res = run_pt(fill(conf, n_traj), temps, NVT(N), pot, n_cycles, opts; seed)
s = summarise(res; label="$variant seed=$seed")
mkpath("results")
serialize("results/ne55_$(variant)_$(seed)_$(n_cycles).jls", s)
println("$variant seed=$seed cycles=$n_cycles time=$(round(t))s rt=$(s.rt_total) cyc/rt=$(round(s.cycles_per_rt)) hops=$(s.hops) span=$(s.span) Tc=$(s.Tc) Cmax=$(s.Cmax) exch_acc(min/med)=$(round(minimum(s.exch_acc),digits=2))/$(round(Statistics.median(s.exch_acc),digits=2))")
