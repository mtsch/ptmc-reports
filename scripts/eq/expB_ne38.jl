# Experiment B: Ne38 double funnel. All replicas start in the fcc (truncated octahedron) or
# in the icosahedral funnel; the run is equilibrated once both starts give the same
# low-temperature structure populations (bond order Q4: fcc ≈ 0.19, icosahedral ≈ 0).
# Usage: julia -t 4 expB_ne38.jl <scheme: package|deo> <start: fcc|ico> <seed> <n_cycles>
include("setup.jl"); include("driver.jl"); include("analyse.jl")
scheme, start, seed, n_cycles = ARGS[1], ARGS[2], parse(Int, ARGS[3]), parse(Int, ARGS[4])
pot = ne_potential()
N = 38
n_traj = 32
temps = collect(TempGrid{n_traj}(2.5, 12.0).t_grid)

function quenched_ico()
    # relax the cut icosahedron inside the icosahedral funnel at very low T
    st = MCState(0.3, ne38_config(:ico), NVT(N), pot; max_displ=[0.05, 0.1, 0.1, 0.1])
    ms = MoveStrategy(NVT(N))
    for _ in 1:20_000 * N
        mc_move!(st, ms)
    end
    return Config(copy(st.config.positions), st.config.boundary_condition), st.en_tot
end
if start == "fcc"
    conf = ne38_config(:fcc)
else
    conf, e = quenched_ico()
    println("quenched ico energy: $(e / 3.16681196e-6) K; Q4 = $(Q_l(conf.positions, 3.84 * AtoBohr))")
end
opts = scheme == "package" ? PTOptions() : PTOptions(exchange=:deo)
q4(st) = Q_l(st.config.positions, 3.84 * AtoBohr)   # first-shell cutoff (fcc 2nd shell at 1.41 r_nn)
t = @elapsed res = run_pt(fill(conf, n_traj), temps, NVT(N), pot, n_cycles, opts; seed, observe=q4, observe_every=100)
s = summarise(res; label="ne38 $scheme $start seed=$seed")
mkpath("results")
serialize("results/ne38_$(scheme)_$(start)_$(seed)_$(n_cycles).jls", s)
Q = reduce(hcat, s.obs)  # slot × observation
println("$scheme $start seed=$seed time=$(round(t))s rt=$(s.rt_total) cyc/rt=$(round(s.cycles_per_rt)) span=$(s.span) Tc=$(s.Tc) | fcc fraction (Q4>0.1) slot1 by quarter: ",
        [round(mean(Q[1, r] .> 0.1); digits=2) for r in Iterators.partition(1:size(Q, 2), size(Q, 2) ÷ 4)])
