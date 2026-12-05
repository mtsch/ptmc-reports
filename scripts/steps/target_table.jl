# Relative efficiency (1/τ_E ÷ best) at a given acceptance target, by linear interpolation of
# the fixed-step scans, for every scanned system (uniform proposal). Also the same using ESJD.
using Printf, Serialization, Statistics
include("../eq/eqtools.jl")
sets = Dict{String,Vector{NTuple{4,Float64}}}()   # system => (acc, invtau, msd, tau_blk)
for l in filter(l -> startswith(l, "step="), readlines("log3.txt"))
    d = Dict(m[1] => m[2] for m in eachmatch(r"(\w+)=(\S+)", l))
    push!(get!(sets, d["system"], NTuple{4,Float64}[]),
          (parse(Float64, d["acc"]), 1 / parse(Float64, d["tauE"]), parse(Float64, d["msd"]), parse(Float64, d["tauE_blk"])))
end
using ParallelTemperingMonteCarlo, StaticArrays
for f in filter(f -> startswith(f, "scan_") && occursin("_original_", f) && !endswith(f, "_9.jls"), readdir("results"))
    r = deserialize(joinpath("results", f))
    push!(get!(sets, r.system, NTuple{4,Float64}[]), (r.acc, 1 / r.tauE, r.msd, r.tauE_blk))
end
interp(A, Y, a) = (p = sortperm(A); A = A[p]; Y = Y[p]; j = findfirst(≥(a), A);
                   (j === nothing || j == 1) ? NaN : Y[j - 1] + (Y[j] - Y[j - 1]) * (a - A[j - 1]) / (A[j] - A[j - 1]))
targets = [0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6]
order = ["ne13_solid", "ne13_liquid", "ne32_nvt", "ne32_liquid", "ne64_aniso", "ne55_5", "ne55_8", "ne55_11",
         "ne55_14", "ne55_18", "cu38_eam_400", "cu38_eam_1000", "cu38_runner_600"]
open("figs/target_table.dat", "w") do io
    println(io, "system ", join(targets, " "), " esjd_opt_acc")
    for s in order
        haskey(sets, s) || continue
        A = [x[1] for x in sets[s]]
        # use the blocking estimate where τ is long (it is less noisy there)
        τ = [x[4] > 50 ? x[4] : 1 / x[2] for x in sets[s]]
        Y = 1 ./ τ; Y ./= maximum(Y)
        M = [x[3] for x in sets[s]]
        e = [interp(A, Y, a) for a in targets]
        @printf("%-16s %s   ESJD-optimal acc=%.2f\n", s, join([@sprintf("%5.2f", v) for v in e], " "), A[argmax(M)])
        println(io, s, " ", join([@sprintf("%.3f", v) for v in e], " "), " ", @sprintf("%.3f", A[argmax(M)]))
    end
end
println("targets:          ", join([@sprintf("%5.2f", a) for a in targets], " "))
