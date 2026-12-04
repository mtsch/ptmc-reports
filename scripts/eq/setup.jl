# Test systems for the equilibration study. Units: bohr, Hartree, K.
using ParallelTemperingMonteCarlo, StaticArrays, LinearAlgebra, Random

const AtoBohr = 1.8897259886
const NE_COEFF = [
    -10.5097942564988, 989.725135614556, -101383.865938807,
    3918846.12841668, -56234083.4334278, 288738837.441765,
]
ne_potential() = ELJPotentialEven{6}(NE_COEFF)
const REPO = "/home/user/ParallelTemperingMonteCarlo.jl"

function ne13_positions()
    p = [
        [2.825384495892464, 0.928562467914040, 0.505520149314310],
        [2.023342172678102, -2.136126268595355, 0.666071287554958],
        [2.033761811732818, -0.643989413759464, -2.133000349161121],
        [0.979777205108572, 2.312002562803556, -1.671909307631893],
        [0.962914279874254, -0.102326586625353, 2.857083360096907],
        [0.317957619634043, 2.646768968413408, 1.412132053672896],
        [-2.825388342924982, -0.928563755928189, -0.505520471387560],
        [-0.317955944853142, -2.646769840660271, -1.412131825293682],
        [-0.979776174195320, -2.312003751825495, 1.671909138648006],
        [-0.962916072888105, 0.102326392265998, -2.857083272537599],
        [-2.023340541398004, 2.136128558801072, -0.666071089291685],
        [-2.033762834001679, 0.643989905095452, 2.132999911364582],
        [0.000002325340981, 0.000000762100600, 0.000000414930733],
    ]
    return [SVector{3}(x .* AtoBohr) for x in p]
end
ne13_config() = Config(ne13_positions(), SphericalBC(; radius=5.32 * AtoBohr))

"""Ne55 exactly as in scripts/ne55.jl (positions in bohr, 14 Å container)."""
function ne55_config()
    src = read(joinpath(REPO, "scripts", "ne55.jl"), String)
    i = findfirst("pos_ne55 = [", src)
    j = findnext("\n]", src, last(i))
    expr = Meta.parse(src[first(i):last(j)])
    pos = eval(expr.args[2])
    pos = [SVector{3}(Float64.(x)) for x in pos]
    c = sum(pos) / length(pos)
    pos = [x - c for x in pos]
    return Config(pos, SphericalBC(; radius=14 * AtoBohr))
end

"""38-atom fcc truncated octahedron (LJ38 global-minimum structure), nn distance r."""
function to38_positions(r)
    pts = SVector{3,Float64}[]
    for x in -3:3, y in -3:3, z in -3:3
        isodd(x + y + z) && push!(pts, SVector(x, y, z))
    end
    sort!(pts; by=norm)
    return [p * r / √2 for p in pts[1:38]]
end
"""38 atoms cut from a Mackay icosahedron: centre + 12 + the 25 outer-shell atoms closest
to one direction (a compact icosahedral-funnel structure)."""
function ico38_positions(r)
    ico55 = magic_cluster(2; r_min=r).positions
    c = sum(ico55) / length(ico55)
    ico55 = [p - c for p in ico55]
    sort!(ico55; by=norm)
    core = ico55[1:13]
    shell = ico55[14:end]
    d = normalize(SVector(0.3, 0.5, 0.8))
    sort!(shell; by=p -> -dot(p, d))
    return vcat(core, shell[1:25])
end
const NE_RNN = 3.13 * AtoBohr      # ~ Ne–Ne distance in clusters (bohr)
ne38_config(kind=:fcc; radius=8.0 * AtoBohr) = Config(
    kind === :fcc ? to38_positions(NE_RNN) : ico38_positions(NE_RNN),
    SphericalBC(; radius),
)

"""Bond-orientational order parameter Q_l of a cluster (bonds shorter than rc)."""
function Q_l(positions, rc; l=4)
    bonds = SVector{3,Float64}[]
    n = length(positions)
    for i in 1:n, j in (i + 1):n
        d = positions[j] - positions[i]
        norm(d) < rc && push!(bonds, normalize(d))
    end
    P(x) = l == 4 ? (35x^4 - 30x^2 + 3) / 8 : (231x^6 - 315x^4 + 105x^2 - 5) / 16
    s = 0.0
    for a in bonds, b in bonds
        s += P(dot(a, b))
    end
    return sqrt(max(s, 0.0)) / length(bonds)
end
