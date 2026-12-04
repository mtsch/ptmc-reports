include("/tmp/claude-0/s/602108032885/scratchpad/eq/setup.jl")
using DelimitedFiles
const PT = ParallelTemperingMonteCarlo
const MV = PT.MCMoves
const DATA = joinpath(REPO, "scripts", "data")

fcc_positions(nc, a) = [SVector{3,Float64}((i + di) * a, (j + dj) * a, (k + dk) * a)
    for i in 0:nc-1, j in 0:nc-1, k in 0:nc-1
    for (di, dj, dk) in ((0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5))][:]
function ne_fcc_config(nc)  # 4nc^3 atoms, Ne fcc lattice a=4.3837Å
    a = 4.3837 * AtoBohr
    pos = fcc_positions(nc, a)
    L = nc * a
    pos = [p .- L / 2 for p in pos]
    Config(pos, CubicBC(L))
end
npt_ensemble(n) = NPT(n, 101325 * 2.2937122783969076e-13 / AtoBohr^3, false)

function eam_cu()
    evtohartree = 0.0367493; nmtobohr = 18.8973
    EmbeddedAtomPotential(8.482, 4.692, evtohartree * 0.0370, 27.561, 0.25 * nmtobohr)
end
function cu38_config()
    src = read(joinpath(REPO, "scripts", "cu38.jl"), String)
    i = findfirst("pos_cu38 = [", src); j = findnext("\n]", src, last(i))
    pos = eval(Meta.parse(src[first(i):last(j)]).args[2])
    Config(pos, SphericalBC(; radius=6.0 * AtoBohr))
end
function runner_cu()
    X = [11 0.001 0.000 11.338; 10 0.001 0.000 11.338; 11 0.020 0.000 11.338; 10 0.020 0.000 11.338;
         11 0.035 0.000 11.338; 10 0.035 0.000 11.338; 11 0.100 0.000 11.338; 10 0.100 0.000 11.338;
         11 0.400 0.000 11.338; 10 0.400 0.000 11.338]
    V = [[0.0001, 1, 1], [0.0001, -1, 2], [0.003, -1, 1], [0.003, -1, 2], [0.008, -1, 1], [0.008, -1, 2],
         [0.008, 1, 2], [0.015, 1, 1], [0.015, -1, 2], [0.015, -1, 4], [0.015, -1, 16], [0.025, -1, 1],
         [0.025, 1, 1], [0.025, 1, 2], [0.025, -1, 4], [0.025, -1, 16], [0.025, 1, 16], [0.045, 1, 1],
         [0.045, -1, 2], [0.045, -1, 4], [0.045, 1, 4], [0.045, 1, 16], [0.08, 1, 1], [0.08, -1, 2],
         [0.08, -1, 4], [0.08, 1, 4]]
    T = [111, 110, 100]
    sv = readdlm(joinpath(DATA, "scaling.data"))
    G = [[row[4], row[3]] for row in eachrow(sv[1:88, :])]
    rad = [RadialType2{Float64}(X[i, 2], X[i, 4], Int(X[i, 1]), G[i]) for i in 1:10]
    ang = AngularType3{Float64}[]
    n = 10
    for e in V, t in T
        n += 1
        push!(ang, AngularType3{Float64}(e[1], e[2], e[3], 11.338, t, G[n]))
    end
    w = vec(readdlm(joinpath(DATA, "weights.029.data")))
    nnp = NeuralNetworkPotential(Int32[88, 20, 20, 1], Int32[1, 2, 2, 1], w)
    RuNNerPotential(nnp, rad, ang)
end

# (name, config, ensemble, potential)
function systems(; which=:all)
    ne = ne_potential()
    s = Any[]
    push!(s, ("Ne13 sph NVT", ne13_config(), NVT(13), ne))
    push!(s, ("Ne55 sph NVT", ne55_config(), NVT(55), ne))
    push!(s, ("Ne32 cubic NPT", ne_fcc_config(2), npt_ensemble(32), ne))
    push!(s, ("Ne108 cubic NPT", ne_fcc_config(3), npt_ensemble(108), ne))
    push!(s, ("Cu38 EAM NVT", cu38_config(), NVT(38), eam_cu()))
    which == :all && push!(s, ("Cu38 RuNNer NVT", cu38_config(), NVT(38), runner_cu()))
    s
end

# Recompute energy from scratch for verification
fresh_energy(st) = MCState(st.temp, st.config, st.ensemble, st.potential).en_tot
