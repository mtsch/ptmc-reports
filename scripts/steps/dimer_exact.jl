using ParallelTemperingMonteCarlo
const KB = 3.16681196e-6
ε, σ = 1e-4, 5.0
pot = ELJPotentialEven{4}([-4ε * σ^6, 0.0, 0.0, 4ε * σ^12])
V(r) = r < 0.7σ ? 0.0 : 4ε * ((σ / r)^12 - (σ / r)^6)
L = 20.0; rc = L / 2; bc = CubicBC(L)
e_lrc = ParallelTemperingMonteCarlo.BoundaryConditions.long_range_correction(bc, pot, 2)
integrate(f, a, b; n=200_001) = (xs = range(a, b; length=n); ys = f.(xs); step(xs) * (sum(ys) - (ys[1] + ys[end]) / 2))
β = 1 / (15.0 * KB)
w(r) = r < 0.7σ ? 0.0 : 4π * r^2 * exp(-β * V(r))
Z = integrate(w, 0, rc) + L^3 - 4π * rc^3 / 3
E = integrate(r -> V(r) * w(r), 0, rc) / Z
println("exact <E>(15 K) = ", (E + e_lrc) / KB, " K")
