# r-distribution of an ideal-gas atom in SphericalBC, sampled by the package's moves.
using ParallelTemperingMonteCarlo
using ParallelTemperingMonteCarlo.MCMoves: MoveStrategy, mc_move!
using StaticArrays, Random, Printf
Random.seed!(11); R = 5.0; n = 3
pot = ELJPotentialEven{1}([0.0])
conf = Config([SVector(0.5, 0.0, 0.0) * i for i in 1:n], SphericalBC(; radius=R))
ens = NVT(n); ms = MoveStrategy(ens)
st = MCState(20.0, conf, ens, pot; max_displ=[0.4R, 0.1, 0.1, 0.1])
nb = 25; h = zeros(nb); ns = 0
for c in 1:440_000
    for _ in 1:n; mc_move!(st, ms); end
    c > 40_000 || continue
    for i in 1:n
        x = sqrt(sum(abs2, st.config.positions[i])) / R
        h[min(nb, floor(Int, x * nb) + 1)] += 1
    end
    global ns += n
end
open("figs/idealgas_r.dat", "w") do io
    println(io, "x p exact")
    for k in 1:nb
        x = (k - 0.5) / nb
        @printf(io, "%.3f %.4f %.4f\n", x, h[k] / ns * nb, (k^3 - (k - 1)^3) / nb^3 * nb)
    end
end
