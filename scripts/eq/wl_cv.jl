using Serialization, Statistics
r = deserialize("results/wl_$(ARGS[1]).jls")
Es = r.Es; lng = r.lng; Elo = r.Elo; dE = r.dE
b = clamp.(floor.(Int, (Es .- Elo) ./ dE) .+ 1, 1, length(lng))
lw = lng[b]                      # sample weight ∝ g(E) ⇒ canonical weight ∝ exp(lng - E/T)
best = (0.0, 0.0)
for T in 10.0:0.05:15.0
    a = lw .- Es ./ T; a .-= maximum(a); w = exp.(a)
    E1 = sum(w .* Es) / sum(w); E2 = sum(w .* Es .^ 2) / sum(w)
    cv = (E2 - E1^2) / T^2
    cv > best[2] && (global best = (T, cv))
end
println("multicanonical reweighted: T* = $(best[1]) K, Cv_max/kB = $(round(best[2], digits=1))")
# split into halves for a crude error estimate
for half in (1:length(Es)÷2, length(Es)÷2+1:length(Es))
    bb = (0.0, 0.0)
    for T in 10.0:0.05:15.0
        a = lw[half] .- Es[half] ./ T; a .-= maximum(a); w = exp.(a)
        E1 = sum(w .* Es[half]) / sum(w); E2 = sum(w .* Es[half] .^ 2) / sum(w)
        cv = (E2 - E1^2) / T^2
        cv > bb[2] && (bb = (T, cv))
    end
    println("  half: T* = $(bb[1]), Cv_max/kB = $(round(bb[2], digits=1))")
end
