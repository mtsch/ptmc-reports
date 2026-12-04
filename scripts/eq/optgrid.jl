# Temperature grid with equal increments of ∫ sqrt(Cv/kB) d ln T (≈ constant exchange acceptance)
using ParallelTemperingMonteCarlo, DataFrames, StaticArrays
using Serialization, Statistics
s = deserialize(ARGS[1]); n = parse(Int, ARGS[2]); out = ARGS[3]
kB = 3.16681196e-6
T = s.props.temperature; cv = s.props.heat_capacity ./ kB
f = sqrt.(max.(cv, 1e-12))
cum = [0.0; cumsum([(f[i] + f[i+1]) / 2 * log(T[i+1] / T[i]) for i in 1:length(T)-1])]
targets = range(0, cum[end]; length=n)
grid = [begin j = clamp(searchsortedlast(cum, t), 1, length(T)-1); T[j] * exp(log(T[j+1]/T[j]) * (t - cum[j]) / (cum[j+1] - cum[j] + eps())) end for t in targets]
grid[1] = T[1]; grid[end] = T[end]
serialize(out, grid)
println(round.(grid; digits=2))
