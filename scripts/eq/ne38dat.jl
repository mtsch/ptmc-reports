using ParallelTemperingMonteCarlo, DataFrames, StaticArrays, Serialization, Statistics, Printf
cols = Pair{String,Vector{Float64}}[]
for f in ["ne38_package_fcc_1","ne38_deo_fcc_1","ne38_package_ico_1","ne38_deo_ico_1","ne38_package_ico_2","ne38_deo_ico_2"]
    s = deserialize("results/$(f)_3000000.jls"); Q = reduce(hcat, s.obs)
    cold = findall(<(5.0), s.temps); w = 300; k = size(Q,2) ÷ w
    push!(cols, replace(f, "ne38_"=>"") => [mean(Q[cold, (i-1)*w+1:i*w] .> 0.1) for i in 1:k])
    global kk = k
end
open("figs/ne38_coldfcc.dat","w") do io
    println(io, "cycle ", join(first.(cols), " "))
    for i in 1:kk; println(io, i*300*100, " ", join([@sprintf("%.4f", last(c)[i]) for c in cols], " ")); end
end
