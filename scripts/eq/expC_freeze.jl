# Freezing times: start from a liquid Ne55 (equilibrated at 16 K), quench to T, record when
# the energy first drops to the solid band.
include("setup.jl"); include("driver.jl")
using Statistics
pot = ne_potential(); N = 55
T = parse(Float64, ARGS[1]); n_cycles = parse(Int, ARGS[2]); seed = parse(Int, ARGS[3])
Random.seed!(seed)
ms = MoveStrategy(NVT(N))
st = MCState(16.0, ne55_config(), NVT(N), pot; max_displ=[0.8, 0.1, 0.1, 0.1])
for c in 1:30_000; for _ in 1:N; mc_move!(st, ms); end; end
liquid = Config(copy(st.config.positions), st.config.boundary_condition)
st = MCState(T, liquid, NVT(N), pot; max_displ=[0.6, 0.1, 0.1, 0.1])
E = Float64[]
for c in 1:n_cycles
    for _ in 1:N; mc_move!(st, ms); end
    if c % 100 == 0
        update_max_stepsize!(st, 100, NVT(N), 0.4, 0.6)
        push!(E, st.en_tot / 3.16681196e-6)
    end
end
# solid band: within 250 K of the ground-state-derived solid energy at this T (from dwell runs)
blocks = [mean(E[i:(i + 49)]) for i in 1:50:(length(E) - 49)]   # 5k-cycle blocks
println("T=$T seed=$seed  E/K per 5k cycles: ", round.(Int, blocks))
