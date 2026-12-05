using Printf
lines = filter(l -> startswith(l, "step="), readlines("log3.txt"))
kv(l) = Dict(m[1] => m[2] for m in eachmatch(r"(\w+)=(\S+)", l))
data = Dict{String,Vector{NTuple{5,Float64}}}()
for l in lines
    d = kv(l)
    push!(get!(data, d["system"], NTuple{5,Float64}[]),
          (parse(Float64, d["step"]), parse(Float64, d["acc"]), parse(Float64, d["msd"]), parse(Float64, d["tauE"]), parse(Float64, d["t_cycle"])))
end
# cost model from timecost.txt: per-move cost of accepted / rejected moves
cost = Dict{String,Tuple{Float64,Float64}}()
if isfile("timecost.txt")
    for l in readlines("timecost.txt")
        m = match(r"^(.+): (accepted|rejected) ([0-9.e+-]+) µs", l)
        m === nothing && continue
        a, r = get(cost, m[1], (NaN, NaN))
        cost[m[1]] = m[2] == "accepted" ? (parse(Float64, m[3]), r) : (a, parse(Float64, m[3]))
    end
end
costkey(s) = startswith(s, "cu38_runner") ? "Cu38 RuNNer" : startswith(s, "cu38_eam") ? "Cu38 EAM" : s == "ne32_liquid" ? "Ne32 liquid" : "Ne55"
mkpath("figs")
order = ["ne55_5", "ne55_8", "ne55_11", "ne55_14", "ne55_18", "ne13_liquid", "ne32_liquid", "cu38_eam_400", "cu38_eam_1000", "cu38_runner_600"]
open("figs/scan2_summary.dat", "w") do io
    println(io, "system best_acc best_step lo90 hi90 eff_at_055 msd_best_acc time_best_acc")
    for s in order
        haskey(data, s) || continue
        rows = sort(data[s])
        inv = [1 / r[4] for r in rows]; accs = [r[2] for r in rows]
        k = argmax(inv); best = inv[k]
        good = [accs[i] for i in eachindex(rows) if inv[i] ≥ 0.9best]
        # efficiency at acceptance 0.55 by linear interpolation in acceptance
        p = sortperm(accs); A = accs[p]; I = inv[p]
        j = findfirst(≥(0.55), A)
        e55 = (j === nothing || j == 1) ? NaN : I[j - 1] + (I[j] - I[j - 1]) * (0.55 - A[j - 1]) / (A[j] - A[j - 1])
        km = argmax([r[3] for r in rows])
        ca, cr = get(cost, costkey(s), (1.0, 1.0))
        tinv = [1 / (r[4] * (r[2] * ca + (1 - r[2]) * cr)) for r in rows]
        kt = argmax(tinv)
        @printf("%-16s best acc=%.2f (step %.2f)  ≥90%% of best for acc %.2f–%.2f  eff(0.55)/best=%.2f  msd-optimal acc=%.2f  CPU-time-optimal acc=%.2f\n",
                s, accs[k], rows[k][1], minimum(good), maximum(good), e55 / best, accs[km], accs[kt])
        @printf(io, "%s %.3f %.3f %.3f %.3f %.3f %.3f %.3f\n", s, accs[k], rows[k][1], minimum(good), maximum(good), e55 / best, accs[km], accs[kt])
        open("figs/scan2_$s.dat", "w") do f
            println(f, "step acc msd tauE invtau rel")
            for (r, v) in zip(rows, inv)
                @printf(f, "%.3f %.4f %.5f %.3f %.5f %.4f\n", r[1], r[2], r[3], r[4], v, v / best)
            end
        end
    end
end
