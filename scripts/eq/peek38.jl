using ParallelTemperingMonteCarlo, DataFrames, StaticArrays, Serialization, Statistics, Printf
for f in sort(filter(x->startswith(x,"ne38_") && endswith(x,"3000000.jls"), readdir("results")))
    s = deserialize(joinpath("results", f)); Q = reduce(hcat, s.obs)
    nq = size(Q,2) ÷ 4
    cold = findall(<(5.0), s.temps)
    fr = [mean(Q[cold, (q-1)*nq+1:q*nq] .> 0.1) for q in 1:4]
    # per-slot fcc fraction, last quarter
    ps = [mean(Q[i, 3nq+1:end] .> 0.1) for i in 1:size(Q,1)]
    @printf("%-32s cold slots(T<5K, n=%d) fcc frac by quarter: %s | last-quarter per-slot(1,4,8,12,16): %s\n", f, length(cold), string(round.(fr,digits=2)), string(round.(ps[[1,4,8,12,16]],digits=2)))
end
println(round.(deserialize("results/"*first(filter(x->startswith(x,"ne38_"),readdir("results")))).temps, digits=2))
