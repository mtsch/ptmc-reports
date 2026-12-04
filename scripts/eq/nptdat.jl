using ParallelTemperingMonteCarlo, DataFrames, StaticArrays, Serialization, Statistics, Printf
fs = ["ne32npt_deo_1","ne32npt_package_1","ne32npt_deo_hot_1","ne32npt_deo_hot_2"]
S = [deserialize("results/$(f)_1000000.jls") for f in fs]
open("figs/npt_volume.dat","w") do io
    println(io, "T ", join(replace.(fs, "ne32npt_"=>""), " "))
    for i in eachindex(S[1].temps)
        vals = map(S) do s
            V = reduce(hcat, s.obs) ./ 1.8897259886^3 ./ 32; nq = size(V,2) ÷ 4
            mean(V[i, 3nq+1:end])
        end
        println(io, @sprintf("%.3f ", S[1].temps[i]), join([@sprintf("%.2f", v) for v in vals], " "))
    end
end
