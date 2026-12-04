using Serialization, DataFrames, ParallelTemperingMonteCarlo, StaticArrays
s = deserialize(ARGS[1])
p = s.props; kB = 3.16681196e-6
for i in 1:max(1, length(p.temperature) ÷ 25):length(p.temperature)
    println(round(p.temperature[i], digits=2), "  Cv/kB=", round(p.heat_capacity[i]/kB, digits=1))
end
println("exch acc: ", round.(s.exch_acc, digits=2))
