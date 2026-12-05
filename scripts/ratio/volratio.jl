# Volume moves less often than once per N atom moves (not possible through MoveStrategy, M8).
# Usage: volratio.jl <system> <p_volume_per_sweep> <seed>
include("../eq/setup.jl"); include("../eq/eqtools.jl")
include("../perf/systems.jl")
using ParallelTemperingMonteCarlo.MCMoves: AtomDisplacement, VolumeChange, mc_move!
system, p, seed = ARGS[1], parse(Float64, ARGS[2]), parse(Int, ARGS[3])
P1 = 101325 * 2.2937122783969076e-13 / AtoBohr^3
fcc32 = face_centred_cubic(1; r_min=3.1 * AtoBohr)
conf, T, da, dv = system == "ne32_npt" ? (fcc32, 20.0, 0.4, 0.12) :
                  system == "ne108_npt" ? (ne_fcc_config(3), 20.0, 0.4, 0.07) : (fcc32, 34.0, 0.6, 0.2)
N = length(conf); ens = NPT(N, P1); pot = ne_potential()
Random.seed!(seed)
am, vm = AtomDisplacement(), VolumeChange()
if system == "ne32_npt_vliq"
    s0 = MCState(36.0, conf, ens, pot; max_displ=[0.3, 0.05, 0.1, 0.1])
    for _ in 1:30_000
        for _ in 1:N; s0.ensemble_variables.index = rand(1:N); mc_move!(am, s0, nothing); end
        mc_move!(vm, s0, nothing)
    end
    conf = Config(copy(s0.config.positions), s0.config.boundary_condition)
end
st = MCState(T, conf, ens, pot; max_displ=[da, dv, 0.1, 0.1])
function sweep!(st)
    for _ in 1:N
        st.ensemble_variables.index = rand(1:N)
        mc_move!(am, st, nothing)
    end
    rand() < p && mc_move!(vm, st, nothing)
end
for _ in 1:5000; sweep!(st); end
n = parse(Int, get(ENV, "NS", "80000")); E = zeros(n); V = zeros(n)
for c in 1:n
    sweep!(st); E[c] = st.en_tot; V[c] = volume(st.config.boundary_condition)
end
tE, tV = tau_int(E), tau_int(V)
tEb, tVb = tau_blocking(E), tau_blocking(V)
println("system=$system p=$p seed=$seed tauE=$(round(tE,sigdigits=4)) tauE_blk=$(round(tEb,sigdigits=4)) tauV=$(round(tV,sigdigits=4)) tauV_blk=$(round(tVb,sigdigits=4)) V=$(round(mean(V)/AtoBohr^3/N,digits=2))")
