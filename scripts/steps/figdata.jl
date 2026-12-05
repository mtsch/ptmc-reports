using Printf, Serialization, ParallelTemperingMonteCarlo, StaticArrays
kv(l) = Dict(m[1] => m[2] for m in eachmatch(r"(\w+)=(\S+)", l))
# ---- atom scans: acc, relative 1/τ_E, relative ESJD
sets = Dict{String,Vector{NTuple{3,Float64}}}()
for l in filter(l -> startswith(l, "step="), readlines("log3.txt"))
    d = kv(l); τ = parse(Float64, d["tauE"]); τb = parse(Float64, d["tauE_blk"])
    push!(get!(sets, d["system"], NTuple{3,Float64}[]), (parse(Float64, d["acc"]), τb > 50 ? τb : τ, parse(Float64, d["msd"])))
end
for f in filter(f -> startswith(f, "scan_") && occursin("_original_", f) && !endswith(f, "_9.jls"), readdir("results"))
    r = deserialize(joinpath("results", f))
    push!(get!(sets, r.system, NTuple{3,Float64}[]), (r.acc, r.tauE, r.msd))
end
for (s, v) in sets
    sort!(v); inv = [1 / x[2] for x in v]; m = [x[3] for x in v]
    open("figs/atom_$s.dat", "w") do io
        println(io, "acc releff relesjd")
        for (x, a, b) in zip(v, inv ./ maximum(inv), m ./ maximum(m)); @printf(io, "%.4f %.4f %.4f\n", x[1], a, b); end
    end
end
# ---- volume scans
vs = Dict{String,Vector{NTuple{5,Float64}}}()
for l in filter(l -> startswith(l, "vstep="), readlines("log4.txt"))
    d = kv(l)
    push!(get!(vs, d["system"], NTuple{5,Float64}[]), (parse(Float64, d["vstep"]), parse(Float64, d["accV"]),
          parse(Float64, d["tauV"]), parse(Float64, d["tauE"]), parse(Float64, d["esjd_lnV"])))
end
for (s, v) in vs
    sort!(v, by=x -> x[2]); iV = [1 / x[3] for x in v]; iE = [1 / x[4] for x in v]; e = [x[5] for x in v]
    open("figs/vol_$s.dat", "w") do io
        println(io, "vstep accV tauV tauE esjd relV relE relesjd")
        for (k, x) in enumerate(v)
            @printf(io, "%.3f %.4f %.3f %.3f %.4g %.4f %.4f %.4f\n", x..., iV[k] / maximum(iV), iE[k] / maximum(iE), e[k] / maximum(e))
        end
    end
    k = argmax(iV); println(s, ": best accV for τ_V = ", v[k][2], "  for τ_E = ", v[argmax(iE)][2], "  ESJD-optimal accV = ", v[argmax(e)][2])
end
