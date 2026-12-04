using Serialization, Statistics, Printf
Ts = 9.0:0.05:16.0
cols = map(1:2) do s
    r = deserialize("results/wl_$s.jls"); Es = r.Es
    b = clamp.(floor.(Int, (Es .- r.Elo) ./ r.dE) .+ 1, 1, length(r.lng)); lw = r.lng[b]
    map(Ts) do T
        a = lw .- Es ./ T; a .-= maximum(a); w = exp.(a)
        E1 = sum(w .* Es) / sum(w); E2 = sum(w .* Es .^ 2) / sum(w); (E2 - E1^2) / T^2
    end
end
open("figs/muca_cv.dat", "w") do io
    println(io, "T Cv1 Cv2")
    for (i, T) in enumerate(Ts); @printf(io, "%.3f %.4g %.4g\n", T, cols[1][i], cols[2][i]); end
end
