# Aggregate experiment summaries into tables (stdout) and pgfplots data files (figs/).
using ParallelTemperingMonteCarlo, DataFrames, StaticArrays, Serialization, Statistics, Printf
const KB = 3.16681196e-6
mkpath("figs")
load(f) = deserialize(joinpath("results", f))
files = filter(endswith(".jls"), readdir("results"))

function writedat(name, cols::Pair...)
    open(joinpath("figs", name), "w") do io
        println(io, join(first.(cols), " "))
        n = length(last(cols[1]))
        for i in 1:n
            println(io, join([x isa Missing ? "nan" : @sprintf("%.6g", x) for x in getindex.(last.(cols), i)], " "))
        end
    end
end
fmt(x) = x isa Missing ? "--" : @sprintf("%.3g", x)
ms(v) = (v = collect(skipmissing(v)); isempty(v) ? "--" : length(v) == 1 ? fmt(v[1]) : @sprintf("%.3g ± %.2g", mean(v), std(v)))

for (system, prefix) in (("Ne55", "ne55_"), ("Ne38", "ne38_"), ("Ne32 NPT", "ne32npt_"))
    fs = filter(f -> startswith(f, prefix) && !occursin("_9_", f) && !occursin("_20000", f), files)
    isempty(fs) && continue
    println("\n=== $system ===")
    groups = Dict{String,Vector{Any}}()
    for f in fs
        s = load(f)
        parts = split(replace(f, ".jls" => ""), "_")
        key = join(parts[2:(end - 2)], "_") * "_" * parts[end]   # variant(+start)_ncycles
        push!(get!(groups, key, Any[]), (f, s))
    end
    for key in sort(collect(keys(groups)))
        runs = groups[key]
        S = last.(runs)
        println(rpad(key, 28), " n=$(length(S))  Tc=", ms([s.Tc for s in S]), "  Cmax/kB=", ms([s.Cmax / KB for s in S]),
                "  hops=", ms([s.hops for s in S]), "  span=", ms([s.span for s in S]), "  rt=", ms([s.rt_total for s in S]),
                "  exch_acc min=", ms([minimum(s.exch_acc) for s in S]), "  never_traversed=", ms([s.never_traversed for s in S]),
                "  tau_max=", ms([maximum(s.taus) for s in S]))
        for (f, s) in runs
            base = replace(f, ".jls" => "")
            eqa = dropmissing(s.eqa)
            writedat("$(base)_eqa.dat", "cycle" => eqa.cycle_start, "Tc" => eqa.critical_temperature,
                     "Cmax" => eqa.heat_capacity_maximum ./ KB)
            writedat("$(base)_cv.dat", "T" => s.props.temperature, "Cv" => s.props.heat_capacity ./ KB)
            if hasproperty(s, :flow)
                writedat("$(base)_flow.dat", "slot" => collect(1:s.n), "T" => s.temps, "f" => s.flow)
            end
            writedat("$(base)_acc.dat", "pair" => collect(1:(s.n - 1)), "T" => s.temps[1:(end - 1)], "acc" => s.exch_acc)
            if !isempty(s.displ_hist)
                D = reduce(hcat, s.displ_hist)
                writedat("$(base)_displ.dat", "cycle" => collect(1000:1000:(1000 * size(D, 2))), "low" => D[1, :],
                         "mid" => D[(s.n + 1) ÷ 2, :], "high" => D[end, :])
            end
            if s.obs !== nothing && !isempty(s.obs)
                O = reduce(hcat, s.obs)
                # running mean of slot-1 observable in windows of 100 observations
                w = 100
                k = size(O, 2) ÷ w
                if occursin("ne38", f)
                    vals = [mean(O[1, ((i - 1) * w + 1):(i * w)] .> 0.1) for i in 1:k]
                    writedat("$(base)_q4.dat", "cycle" => collect(1:k) .* (w * 100), "fccfrac" => vals)
                else
                    vals1 = [mean(O[1, ((i - 1) * w + 1):(i * w)]) for i in 1:k]
                    valsn = [mean(O[end, ((i - 1) * w + 1):(i * w)]) for i in 1:k]
                    writedat("$(base)_obs.dat", "cycle" => collect(1:k) .* (w * 100), "low" => vals1, "high" => valsn)
                end
            end
        end
    end
end
