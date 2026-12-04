using Serialization, Statistics, Printf
for T in (11.5, 12.5, 13.5, 14.5)
    E = deserialize("results/dwell_$(T)_1000000.jls")   # every 100 cycles
    open("figs/dwell_$(T).dat", "w") do io
        println(io, "cycle E")
        for i in 1:10:length(E)-9; @printf(io, "%d %.1f\n", i * 100, mean(E[i:i+9])); end
    end
end
r = deserialize("results/wl_1.jls")
open("figs/muca_trace.dat", "w") do io
    println(io, "cycle E"); for i in 1:100:length(r.Es)-99; @printf(io, "%d %.1f\n", i * 10, mean(r.Es[i:i+99])); end
end
