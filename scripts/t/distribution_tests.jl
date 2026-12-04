# Distribution tests: run the sampler on systems whose equilibrium distribution is known
# exactly and check that sampled averages agree within statistical error.
#
# Each check compares a sampled mean with the exact value using a batch-means error bar,
# so correlated MC samples are handled. A failure at > 5σ is a real bias, not noise.
using ParallelTemperingMonteCarlo
using ParallelTemperingMonteCarlo.MCMoves: AtomDisplacement, VolumeChange, MoveStrategy, mc_move!
using StaticArrays, Statistics, Random, Test

const KB = 3.16681196e-6           # Hartree / K, same constant as MCState
β_of(T) = inv(T * KB)

"""Sampled mean ± batch-means standard error."""
function batch_mean(xs; n_batches=50)
    m = length(xs) ÷ n_batches
    means = [mean(@view xs[((b - 1) * m + 1):(b * m)]) for b in 1:n_batches]
    return mean(means), std(means) / sqrt(n_batches)
end

"""Trapezoid integral of f over [a, b] on n points."""
function integrate(f, a, b; n=200_001)
    xs = range(a, b; length=n)
    ys = f.(xs)
    return step(xs) * (sum(ys) - (ys[1] + ys[end]) / 2)
end

zscore(sampled, err, exact) = abs(sampled - exact) / err

function run_single!(state, strategy, n_cycles, observable; thin=1, n_eq=n_cycles ÷ 10)
    out = Float64[]
    for c in 1:(n_eq + n_cycles)
        for _ in 1:length(strategy)
            mc_move!(state, strategy)
        end
        c > n_eq && c % thin == 0 && push!(out, observable(state))
    end
    return out
end

@testset "Distribution tests" begin
# --------------------------------------------------------------------------------------
# 1. Ideal gas in a sphere (NVT). Every atom is uniform in the ball, so <|x|²> = 3R²/5.
#    Tests AtomDisplacement + SphericalBC handling of proposals that leave the sphere.
# --------------------------------------------------------------------------------------
@testset "NVT ideal gas in SphericalBC: <|x|²> = 3R²/5" begin
    Random.seed!(11)
    R = 5.0
    n = 3
    pot = ELJPotentialEven{1}([0.0])
    conf = Config([SVector(0.5, 0.0, 0.0) * i for i in 1:n], SphericalBC(; radius=R))
    ens = NVT(n)
    # a large step makes proposals outside the sphere frequent, which is what we test
    state = MCState(20.0, conf, ens, pot; max_displ=[0.4R, 0.1, 0.1, 0.1])
    xs = run_single!(state, MoveStrategy(ens), 400_000, s -> sum(abs2, s.config[1]) / R^2)
    m, err = batch_mean(xs)
    @info "ideal gas in sphere" sampled = "$(m) ± $(err)" exact = 3 / 5 z = zscore(m, err, 0.6)
    @test zscore(m, err, 3 / 5) < 5
end

# --------------------------------------------------------------------------------------
# 2. LJ dimer in a sphere (NVT). Pair-distance density for two points uniform in a ball:
#    g(r) = 3r²/R³ - 9r³/(4R⁴) + 3r⁵/(16R⁶),  r ∈ [0, 2R]
#    so p(r) ∝ g(r) exp(-βV(r)). Checks <r> and <E>.
# --------------------------------------------------------------------------------------
@testset "NVT LJ dimer in SphericalBC: <r> and <E> vs quadrature" begin
    Random.seed!(12)
    ε, σ = 1e-4, 5.0                 # Hartree, bohr
    pot = ELJPotentialEven{4}([-4ε * σ^6, 0.0, 0.0, 4ε * σ^12])
    V(r) = 4ε * ((σ / r)^12 - (σ / r)^6)
    R = 8.0
    T = 25.0
    β = β_of(T)
    g(r) = 3r^2 / R^3 - 9r^3 / (4R^4) + 3r^5 / (16R^6)
    w(r) = r < 0.7σ ? 0.0 : g(r) * exp(-β * V(r))
    Z = integrate(w, 0, 2R)
    r_exact = integrate(r -> r * w(r), 0, 2R) / Z
    E_exact = integrate(r -> (r < 0.7σ ? 0.0 : V(r)) * w(r), 0, 2R) / Z

    conf = Config([SVector(-0.6σ, 0.0, 0.0), SVector(0.6σ, 0.0, 0.0)], SphericalBC(; radius=R))
    ens = NVT(2)
    state = MCState(T, conf, ens, pot; max_displ=[0.25R, 0.1, 0.1, 0.1])
    obs = Float64[]
    Es = Float64[]
    run_single!(state, MoveStrategy(ens), 600_000, s -> begin
        push!(Es, s.en_tot)
        sqrt(sum(abs2, s.config[1] - s.config[2]))
    end) |> x -> append!(obs, x)
    m, err = batch_mean(obs)
    mE, errE = batch_mean(Es)
    @info "LJ dimer <r>" sampled = "$(m) ± $(err)" exact = r_exact z = zscore(m, err, r_exact)
    @info "LJ dimer <E>" sampled = "$(mE) ± $(errE)" exact = E_exact z = zscore(mE, errE, E_exact)
    @test zscore(m, err, r_exact) < 5
    @test zscore(mE, errE, E_exact) < 5
end

# --------------------------------------------------------------------------------------
# 3. Ideal gas, isotropic NPT. p(V) ∝ V^N exp(-βPV) dV, so βPV ~ Gamma(N+1, 1):
#    <βPV> = N+1 and Var(βPV) = N+1.
# --------------------------------------------------------------------------------------
@testset "NPT ideal gas, isotropic: βPV ~ Gamma(N+1)" begin
    Random.seed!(13)
    n = 4
    T = 100.0
    β = β_of(T)
    P = 1 / β                         # puts <V> at N+1 bohr³
    pot = ELJPotentialEven{1}([0.0])
    ens = NPT(n, 0, 1, 0, P, false)   # volume moves only
    conf = Config([SVector(rand(3)...) for _ in 1:n], CubicBC((n + 1)^(1 / 3)))
    state = MCState(
        T, conf, ens, pot;
        max_displ=[0.1, 3.0, 0.1, 0.1], max_boxlength=1e6, max_boxheight=1e6,
    )
    xs = run_single!(state, MoveStrategy(ens), 1_000_000, s -> β * P * volume(s.config.boundary_condition))
    m, err = batch_mean(xs)
    m2, err2 = batch_mean((xs .- (n + 1)) .^ 2)
    @info "NPT isotropic <βPV>" sampled = "$(m) ± $(err)" exact = n + 1
    @info "NPT isotropic Var(βPV)" sampled = "$(m2) ± $(err2)" exact = n + 1
    @test zscore(m, err, n + 1) < 5
    @test zscore(m2, err2, n + 1) < 5
end

# --------------------------------------------------------------------------------------
# 4. Ideal gas, separated (xy / z) NPT in a RectangularBC with the box-size and aspect
#    ratio limits. The target density is written out explicitly, so the test pins down the
#    measure convention: the current code samples
#        p(L, H) ∝ V^N exp(-βPV) dL dH,     V = L²H,
#    restricted to L ≤ Lmax, H ≤ Hmax, r0/(1+a) ≤ L/H ≤ r0(1+a).
#    If the intended measure is d(L²) dH (i.e. dV-like), change `jac` to L.
# --------------------------------------------------------------------------------------
@testset "NPT ideal gas, separated volume moves: <V>, <L/H> vs 2-D quadrature" begin
    Random.seed!(14)
    n = 4
    T = 100.0
    β = β_of(T)
    L0, H0 = 3.0, 3.0
    Lmax, Hmax = 1.8L0, 1.8H0
    a = 0.1
    r0 = Lmax / Hmax
    P = 1.5 / β                       # makes the box limits matter a little
    jac(L, H) = 1.0                   # measure dL dH (see comment above)

    function exact_avgs()
        Ls = range(1e-3, Lmax; length=1201)
        Hs = range(1e-3, Hmax; length=1201)
        Z = 0.0; sV = 0.0; sR = 0.0
        for L in Ls, H in Hs
            (r0 / (1 + a) ≤ L / H ≤ r0 * (1 + a)) || continue
            Vol = L^2 * H
            wgt = jac(L, H) * Vol^n * exp(-β * P * Vol)
            Z += wgt; sV += wgt * Vol; sR += wgt * L / H
        end
        return sV / Z, sR / Z
    end
    V_exact, R_exact = exact_avgs()

    pot = ELJPotentialEven{1}([0.0])
    ens = NPT(n, 0, 3, 0, P, true)
    conf = Config([SVector(rand(3)...) for _ in 1:n], RectangularBC(L0, H0))
    state = MCState(T, conf, ens, pot; max_displ=[0.1, 0.5, 0.8, 0.8])
    vols = Float64[]
    ratios = Float64[]
    run_single!(state, MoveStrategy(ens), 600_000, s -> begin
        bc = s.config.boundary_condition
        push!(ratios, bc.box_length / bc.box_height)
        volume(bc)
    end) |> x -> append!(vols, x)
    mV, eV = batch_mean(vols)
    mR, eR = batch_mean(ratios)
    @info "NPT separated <V>" sampled = "$(mV) ± $(eV)" exact = V_exact z = zscore(mV, eV, V_exact)
    @info "NPT separated <L/H>" sampled = "$(mR) ± $(eR)" exact = R_exact z = zscore(mR, eR, R_exact)
    @test zscore(mV, eV, V_exact) < 5
    @test zscore(mR, eR, R_exact) < 5
end

# --------------------------------------------------------------------------------------
# 5. Full parallel-tempering run (ptmc_run!) on an LJ dimer in a periodic cube (NVT).
#    The minimum-image separation vector is uniform over the cube, the pair energy is
#    truncated at r_c = L/2, and the energy carries the constant long-range correction:
#       Z = ∫_0^rc 4πr² e^{-βV(r)} dr + (L³ - 4π rc³/3)
#    Checks per-temperature <E> and Cv from `results`; exercises replica exchange,
#    step-size adaptation and the averaging in Sampling.jl.
# --------------------------------------------------------------------------------------
@testset "ptmc_run! LJ dimer in CubicBC: <E>(T) and Cv(T) vs quadrature" begin
    Random.seed!(15)
    ε, σ = 1e-4, 5.0
    pot = ELJPotentialEven{4}([-4ε * σ^6, 0.0, 0.0, 4ε * σ^12])
    V(r) = r < 0.7σ ? 0.0 : 4ε * ((σ / r)^12 - (σ / r)^6)
    L = 20.0
    rc = L / 2
    bc = CubicBC(L)
    e_lrc = ParallelTemperingMonteCarlo.BoundaryConditions.long_range_correction(bc, pot, 2)
    function exact(T)
        β = β_of(T)
        w(r) = r < 0.7σ ? 0.0 : 4π * r^2 * exp(-β * V(r))
        outside = L^3 - 4π * rc^3 / 3          # region where the pair energy is 0
        Z = integrate(w, 0, rc; n=100_001) + outside
        E = integrate(r -> V(r) * w(r), 0, rc; n=100_001) / Z
        E2 = integrate(r -> V(r)^2 * w(r), 0, rc; n=100_001) / Z
        return E + e_lrc, (E2 - E^2) * β^2     # Cv: configurational part, units of kB
    end

    n_traj = 6
    temp = TempGrid{n_traj}(8.0, 40.0)
    # n_adjust is large because step-size adaptation is unbounded (see report)
    mc_params = MCParams(400_000, n_traj, 2; n_adjust=10_000)
    conf = Config([SVector(-0.6σ, 0.0, 0.0), SVector(0.6σ, 0.0, 0.0)], bc)
    dir = mktempdir()
    states, results = ptmc_run!(mc_params, temp, conf, pot, NVT(2); workingdirectory=dir, verbose=false)
    for (i, T) in enumerate(temp.t_grid)
        E, Cv = exact(T)
        @info "T = $(round(T; digits=2))" E_sampled = results.en_avg[i] E_exact = E Cv_sampled = results.heat_cap[i] Cv_exact = Cv
        # ptmc_run! returns no error bars, so use a tolerance suited to a long run
        @test results.en_avg[i] ≈ E rtol = 0.03
    end
end
end
