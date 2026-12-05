# Compare AtomDisplacement proposals: original (uniform cube), gaussian, scaled (step ∝ box).
# Usage: julia --project=<repo> compare.jl <system> <variant> <seed>
include("../eq/setup.jl")
using ParallelTemperingMonteCarlo.MCMoves: MoveStrategy, mc_move!
using Statistics, Serialization, Random, LinearAlgebra
include("../eq/eqtools.jl")
const KBK = 3.16681196e-6
system, variant, seed = ARGS[1], ARGS[2], parse(Int, ARGS[3])
gaussian, scaled = Dict("original" => (false, false), "gaussian" => (true, false), "scaled" => (false, true))[variant]
pot = ne_potential()
P1atm = 101325 * 2.2937122783969076e-13 / AtoBohr^3
fcc32 = face_centred_cubic(1; r_min=3.1 * AtoBohr)
L32 = fcc32.boundary_condition.box_length
conf, ens, T = if system == "ne13_solid"
    ne13_config(), NVT(13), 4.0
elseif system == "ne13_liquid"
    ne13_config(), NVT(13), 9.0
elseif system == "ne32_nvt"
    fcc32, NVT(32), 20.0
elseif system == "ne32_npt"
    fcc32, NPT(32, P1atm), 20.0
elseif system == "ne32_npt_liquid"
    fcc32, NPT(32, P1atm), 34.0
elseif system == "ne32_slab"
    Config(fcc32.positions, RectangularBC(L32, 2L32)), NVT(32), 15.0
elseif system == "ne32_liquid"
    sc = (28 / 21.1)^(1 / 3)
    Config([x * sc for x in fcc32.positions], CubicBC(L32 * sc)), NVT(32), 34.0
elseif system == "ne64_aniso"
    a = sqrt(2) * 3.1 * AtoBohr
    basis = [SVector(0.0, 0.0, 0.0), SVector(0.0, 0.5, 0.5), SVector(0.5, 0.0, 0.5), SVector(0.5, 0.5, 0.0)]
    pos = [a * (SVector(i, j, k) + b) for i in 0:1, j in 0:1, k in 0:3, b in basis][:]
    c = sum(pos) / length(pos)
    Config([p - c for p in pos], RectangularBC(2a, 4a)), NVT(64), 20.0
elseif system == "dimer"
    σ = 5.0; ε = 1e-4
    Config([SVector(-0.6σ, 0.0, 0.0), SVector(0.6σ, 0.0, 0.0)], CubicBC(20.0)), NVT(2), 15.0
end
if system == "dimer"
    pot = ELJPotentialEven{4}([-4 * 1e-4 * 5.0^6, 0.0, 0.0, 4 * 1e-4 * 5.0^12])
end
N = length(conf)
Random.seed!(seed)
ms = MoveStrategy(ens; gaussian, scaled)
st = MCState(T, conf, ens, pot)          # package default max_displ = [0.1, 0.1, 1.0, 1.0]
n_eq, n_prod = parse(Int, get(ENV, "NEQ", "20000")), parse(Int, get(ENV, "NPROD", "100000"))
displ_trace = Float64[]
fixstep = parse(Float64, get(ENV, "FIXSTEP", "0"))
L0 = ismissing(box_size(conf.boundary_condition)) ? 1.0 : box_size(conf.boundary_condition)[1]
fixstep > 0 && (st.max_displ[1] = scaled ? fixstep / L0 : fixstep)
for c in 1:n_eq
    for _ in 1:length(ms); mc_move!(st, ms); end
    if c % 100 == 0 && fixstep == 0
        update_max_stepsize!(st, 100, ens, 0.4, 0.6)
        push!(displ_trace, st.max_displ[1])
    end
end
bs(bc) = ismissing(box_size(bc)) ? 1.0 : box_size(bc)[1]
function mindiff(a, b, bc)
    d = a - b
    bc isa SphericalBC && return d
    s = box_size(bc)
    return d .- s .* round.(d ./ s)
end
E = zeros(n_prod); V = zeros(n_prod); msd = zeros(n_prod)
acc0 = st.count_atom[1]
prev = copy(st.config.positions)
t = @elapsed for c in 1:n_prod
    for _ in 1:length(ms); mc_move!(st, ms); end
    E[c] = st.en_tot / KBK
    v = volume(st.config.boundary_condition); V[c] = ismissing(v) ? NaN : v
    pos = st.config.positions
    # scale-invariant positions for NPT: compare in units of the current box
    msd[c] = sum(sum(abs2, mindiff(pos[i], prev[i], st.config.boundary_condition)) for i in 1:N) / N
    prev .= pos
end
acc = (st.count_atom[1] - acc0) / (n_prod * ens.n_atom_moves)
step_eff = st.max_displ[1] * (scaled ? bs(st.config.boundary_condition) : 1.0)
nb = 50; m = n_prod ÷ nb
bm = [mean(E[((b - 1) * m + 1):(b * m)]) for b in 1:nb]
res = (; system, variant, seed, T, N, displ_trace, final_displ=st.max_displ[1], step_eff, acc,
       E_mean=mean(E), E_err=std(bm) / sqrt(nb), tauE=tau_int(E), tauE_blk=tau_blocking(E),
       V_mean=mean(V), tauV=tau_int(V), msd=mean(msd), t_cycle=t / n_prod)
mkpath("results")
tag = fixstep > 0 ? "scan_$(fixstep)_" : ""
serialize("results/$(tag)$(system)_$(variant)_$(seed).jls", res)
println(join(["$k=$(v isa Float64 ? round(v, sigdigits=4) : v)" for (k, v) in pairs(res) if k != :displ_trace], " "))
