# Diagnostics of the shipped production data test/testing_data/neon-55-100K.arrow
using ParallelTemperingMonteCarlo, Arrow, DataFrames, Statistics, Printf
include("eqtools.jl")
df = DataFrame(Arrow.Table(pkgdir(ParallelTemperingMonteCarlo, "test", "testing_data", "neon-55-100K.arrow")))
pairs, n = exch_pairs_from_stats(df)
W = walker_matrix(pairs, n)
flow = flow_fraction(W)
temps = sort(unique(df.temperature))
open("figs/shipped_flow.dat", "w") do io
    println(io, "slot T f"); for s in 1:n; @printf(io, "%d %.4f %.4f\n", s, temps[s], flow[s]); end
end
# positions of 6 walkers over time (every 500 cycles)
pos = zeros(Int, n, size(W, 2)); for c in 1:size(W, 2), s in 1:n; pos[W[s, c], c] = s; end
open("figs/shipped_walkers.dat", "w") do io
    println(io, "cycle w1 w10 w20 w30 w40 w51")
    for c in 500:500:size(W, 2)
        @printf(io, "%d %d %d %d %d %d %d\n", c, pos[1, c], pos[10, c], pos[20, c], pos[30, c], pos[40, c], pos[51, c])
    end
end
bmh = BlockedMultiHistogram(df.trajectory_id, df.temperature, df.cycle, df.hamiltonian; num_bins=1000, num_blocks=110)
eqa = dropmissing(equilibration_analysis(bmh; window_size=10))
open("figs/shipped_eqa.dat", "w") do io
    println(io, "cycle Tc Cmax")
    for r in eachrow(eqa); @printf(io, "%d %.4f %.2f\n", r.cycle_start, r.critical_temperature, r.heat_capacity_maximum / 3.16681196e-6); end
end
println("written; flow at slots 1,25,35,40,51: ", round.(flow[[1, 25, 35, 40, 51]], digits=2))
