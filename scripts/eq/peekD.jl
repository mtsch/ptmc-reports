using ParallelTemperingMonteCarlo, DataFrames, StaticArrays, Serialization, Statistics, Printf
for f in sort(filter(x->startswith(x,"ne32npt_") && endswith(x,"1000000.jls"), readdir("results")))
    s = deserialize(joinpath("results", f)); V = reduce(hcat, s.obs) ./ 1.8897259886^3  # Å^3
    nq = size(V,2) ÷ 4
    println(f, "  N? temps=", round.(s.temps[[1,6,12,18,24]],digits=1))
    for i in [1,6,10,12,14,16,18,20,24]
        @printf("  T=%5.1f  V/atom by quarter: %s  max=%.0f\n", s.temps[i], string(round.([mean(V[i,(q-1)*nq+1:q*nq]) for q in 1:4] ./ 32, digits=1)), maximum(V[i,:])/32)
    end
    println("  Tc=", s.Tc, " rt=", s.rt_total, " flow=", round.(s.flow[[1,6,10,12,14,16,18,20,24]], digits=2))
end
