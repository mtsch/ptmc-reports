using ParallelTemperingMonteCarlo, Arrow, DataFrames, Statistics
include("eqtools.jl")
df = DataFrame(Arrow.Table(pkgdir(ParallelTemperingMonteCarlo, "test", "testing_data", "neon-55-100K.arrow")))
pairs, n = exch_pairs_from_stats(df)
ncyc = length(pairs)
println("cycles with an accepted exchange: ", count(>(0), pairs) / ncyc)
W = walker_matrix(pairs, n)
rt = round_trips(W)
println("round trips total: ", rt.total, "  cycles per round trip: ", rt.cycles_per_rt)
println("walkers with ≥1 round trip: ", count(>(0), rt.counts), " / ", n)
ft = first_full_traversal(W)
println("first full traversal cycle (median, max): ", median(filter(>(0), ft)), " ", maximum(ft), "  never: ", count(==(0), ft))
temps = sort(unique(df.temperature))
r = exchange_rate(pairs, n, 1:ncyc)
println("accepted exchanges per 1000 cycles, per pair (min / median / max): ", round.(1000 .* (minimum(r), median(r), maximum(r)), digits=2))
println("pair with min rate: ", argmin(r), " T=", temps[argmin(r)])
# energy autocorrelation per slot (production = last 5/6)
sort!(df, [:trajectory_id, :cycle])
prod = (ncyc ÷ 6 + 1):ncyc
for s in (1, 10, 20, 25, 30, 40, 51)
    e = df.hamiltonian[df.trajectory_id .== s][prod]
    println("slot $s T=$(round(temps[s],digits=2)) τ_int(E) ≈ ", round(tau_blocking(e; nblocks=40), digits=1), " cycles   acceptance ", round(mean(df.acceptance[df.trajectory_id .== s][prod]), digits=2))
end
# equilibration analysis from the tools branch
bmh = BlockedMultiHistogram(df.trajectory_id, df.temperature, df.cycle, df.hamiltonian; num_bins=1000, num_blocks=110)
eqa = equilibration_analysis(bmh; window_size=10)
for r in eachrow(eqa)[1:10:end]
    println(r.cycle_start, "  T*=", r.critical_temperature, "  Cvmax=", r.heat_capacity_maximum)
end
