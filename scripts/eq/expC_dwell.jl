# Single-replica runs (no exchange) near Tc: how often does Ne55 switch between solid and liquid?
include("setup.jl"); include("driver.jl"); include("eqtools.jl")
using Statistics
pot = ne_potential(); conf = ne55_config(); N = 55
T = parse(Float64, ARGS[1]); n_cycles = parse(Int, ARGS[2])
Random.seed!(round(Int, 100T))
st = MCState(T, conf, NVT(N), pot; max_displ=[0.6, 0.1, 0.1, 0.1])
ms = MoveStrategy(NVT(N))
E = Float64[]
for c in 1:n_cycles
    for _ in 1:N; mc_move!(st, ms); end
    if c % 100 == 0
        update_max_stepsize!(st, 100, NVT(N), 0.4, 0.6)
        push!(E, st.en_tot / 3.16681196e-6)
    end
end
serialize("results/dwell_$(T)_$(n_cycles).jls", E)
# coarse picture: mean energy per 10k cycles
blocks = [round(mean(E[i:(i + 99)]); digits=0) for i in 1:100:(length(E) - 99)]
println("T=$T  E/K per 10k cycles: ", blocks)
