using Serialization, Statistics, Printf
fs = filter(f -> endswith(f, ".jls") && !startswith(f, "scan_"), readdir("results"))
R = [deserialize(joinpath("results", f)) for f in fs]
scanfs = filter(f -> startswith(f, "scan_"), readdir("results"))
for sysn in ["ne13_solid", "ne32_nvt", "ne64_aniso"], v in ["original", "gaussian", "scaled"]
    rows = []
    for f in scanfs
        occursin("_$(sysn)_$(v)_", f) || continue
        step = parse(Float64, split(f, "_")[2])
        r = deserialize(joinpath("results", f))
        push!(rows, (step, r.acc, r.msd, r.tauE, r.t_cycle))
    end
    isempty(rows) && continue
    sort!(rows)
    open("figs/scan_$(sysn)_$(v).dat", "w") do io
        println(io, "step acc msd tauE invtau")
        for (st, a, m, t, tc) in rows
            @printf(io, "%.3f %.4f %.5f %.3f %.5f\n", st, a, m, t, 1 / t)
        end
    end
end
systems = ["dimer", "ne13_solid", "ne13_liquid", "ne32_nvt", "ne32_npt", "ne32_liquid", "ne64_aniso"]
variants = ["original", "gaussian", "scaled"]
ms(x) = (mean(x), length(x) > 1 ? std(x) / sqrt(length(x)) : NaN)
mkpath("figs")
open("figs/summary.dat", "w") do io
println(io, "system variant acc step msd tauE tauE_err tcyc_us E E_err eff eff_err msd_rel")
for s in systems
    base = filter(r -> r.system == s && r.variant == "original", R)
    isempty(base) && continue
    eff0 = mean(1 / (r.tauE * r.t_cycle) for r in base)
    msd0 = mean(r.msd for r in base)
    println("\n== $s (T=$(base[1].T) K, N=$(base[1].N))")
    for v in variants
        rs = filter(r -> r.system == s && r.variant == v, R)
        isempty(rs) && continue
        # pooled energy: mean of seeds; error from seed scatter and batch errors
        Em = mean(r.E_mean for r in rs); Ee = sqrt(sum(r.E_err^2 for r in rs)) / length(rs)
        eff = [1 / (r.tauE * r.t_cycle) / eff0 for r in rs]
        τ = ms([r.tauE for r in rs])
        @printf("  %-9s acc=%.3f step=%.3f bohr  msd/cycle=%.4f (×%.2f)  τ_E=%.1f±%.1f cyc  t=%.1f µs/cyc  E=%.2f±%.2f K  efficiency=%.2f±%.2f\n",
                v, mean(r.acc for r in rs), mean(r.step_eff for r in rs), mean(r.msd for r in rs),
                mean(r.msd for r in rs) / msd0, τ..., 1e6mean(r.t_cycle for r in rs), Em, Ee, ms(eff)...)
        @printf(io, "%s %s %.4f %.4f %.5f %.3f %.3f %.3f %.4f %.4f %.4f %.4f %.4f\n", s, v, mean(r.acc for r in rs),
                mean(r.step_eff for r in rs), mean(r.msd for r in rs), τ..., 1e6mean(r.t_cycle for r in rs), Em, Ee,
                ms(eff)..., mean(r.msd for r in rs) / msd0)
    end
end
end
# step-size adaptation transients (effective step in bohr) for seed 1
for s in ["ne64_aniso", "ne32_nvt", "ne13_solid"]
    open("figs/trace_$s.dat", "w") do io
        rs = [only(filter(r -> r.system == s && r.variant == v && r.seed == 1, R)) for v in variants]
        println(io, "cycle ", join(variants, " "))
        L = s == "ne13_solid" ? 1.0 : 16.57  # placeholder, overwritten below
        for k in eachindex(rs[1].displ_trace)
            println(io, 100k, " ", join([@sprintf("%.4f", r.displ_trace[k]) for r in rs], " "))
        end
    end
end
