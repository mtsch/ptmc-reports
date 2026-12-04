using ParallelTemperingMonteCarlo, Arrow, DataFrames, Statistics
include("eqtools.jl")
df = DataFrame(Arrow.Table(pkgdir(ParallelTemperingMonteCarlo, "test", "testing_data", "neon-55-100K.arrow")))
n = 51; ncyc = 110000
flags = falses(n, ncyc)
for r in eachrow(df); flags[r.trajectory_id, r.cycle] = r.exchanged; end
cnt = vec(sum(flags; dims=1))
println("flags per cycle histogram: ", [k => count(==(k), cnt) for k in 0:3])
println("cycles with only slot 1 flagged: ", count(c -> cnt[c]==1 && flags[1,c], 1:ncyc))
# energy continuity check: if a swap happened at pair k, E[k,c] should be close to E[k+1,c-1]-ish; skip
pairs, _ = exch_pairs_from_stats(df)
W = walker_matrix(pairs, n)
pos = zeros(Int, n, ncyc); for c in 1:ncyc, s in 1:n; pos[W[s,c], c] = s; end
span = [maximum(pos[w,:]) - minimum(pos[w,:]) for w in 1:n]
println("slots spanned per walker over the whole run: min ", minimum(span), " median ", median(span), " max ", maximum(span), " (of ", n-1, ")")
println("hops per walker: ", median([count(c -> pos[w,c] != pos[w,c-1], 2:ncyc) for w in 1:n]))
r = exchange_rate(pairs, n, 1:ncyc)
println("accepted exchanges per pair per 1000 cycles: min ", round(1000minimum(r),digits=2), " median ", round(1000median(r),digits=2), " max ", round(1000maximum(r),digits=2), " argmin ", argmin(r))
println("implied acceptance per attempt (attempt rate 0.1/50 per cycle): min ", round(minimum(r)/(0.1/50),digits=2), " median ", round(median(r)/(0.1/50),digits=2))
temps = sort(unique(df.temperature))
sort!(df, [:trajectory_id, :cycle])
prod = (ncyc ÷ 6 + 1):ncyc
for s in (1, 10, 20, 25, 30, 40, 51)
    e = df.hamiltonian[df.trajectory_id .== s][prod]
    println("slot $s T=$(round(temps[s],digits=2)) τ(E) ≈ ", round(tau_blocking(e; nblocks=40), digits=0), " cycles; step acceptance ", round(mean(df.acceptance[df.trajectory_id .== s][prod]), digits=2))
end
bmh = BlockedMultiHistogram(df.trajectory_id, df.temperature, df.cycle, df.hamiltonian; num_bins=1000, num_blocks=110)
eqa = equilibration_analysis(bmh; window_size=10)
for r in eachrow(eqa)[1:10:end]
    println(r.cycle_start, "  T*=", r.critical_temperature, "  Cvmax=", r.heat_capacity_maximum)
end
