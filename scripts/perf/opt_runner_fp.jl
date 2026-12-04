# Prototype 4b (on top of opt_runner.jl): native Julia forward pass (BLAS gemm on the whole
# Ng x N G-matrix, weights unpacked once) instead of the Fortran ccall; and (1+λθ)^ζ by
# repeated squaring for integer ζ.
using LinearAlgebra
BLAS.set_num_threads(1)
struct NNCache
    Ws::Vector{Matrix{Float64}}
    bs::Vector{Vector{Float64}}
    acts::Vector{Int32}
    bufs::Vector{Matrix{Float64}}
end
const NNC = IdDict{Any,NNCache}()
function nncache(nnp, N)
    get!(NNC, nnp) do
        w = nnp.parameters; nn = Int.(nnp.num_nodes); p = 0
        Ws = Matrix{Float64}[]; bs = Vector{Float64}[]
        for l in 1:length(nn)-1
            a, b = nn[l], nn[l+1]
            push!(Ws, collect(reshape(w[p+1:p+a*b], b, a))); p += a * b
            push!(bs, w[p+1:p+b]); p += b
        end
        NNCache(Ws, bs, copy(nnp.activation_functions), [zeros(size(W, 1), N) for W in Ws])
    end
end
function jl_forward!(out, G, c::NNCache)
    x = G
    for l in eachindex(c.Ws)
        y = c.bufs[l]
        mul!(y, c.Ws[l], x)
        if c.acts[l+1] == 2
            y .= tanh.(y .+ c.bs[l])
        else
            y .+= c.bs[l]
        end
        x = y
    end
    copyto!(out, x)
    out
end
@eval PT.EnergyEvaluation function calc_new_runner_energy!(pv::NNPVariables, pot::RuNNerPotential)
    Main.jl_forward!(pv.new_en_atom, pv.new_g_matrix, Main.nncache(pot.nnp, length(pv.en_atom_vec)))
    return sum(pv.new_en_atom)
end
@eval PT.MachineLearningPotential.SymmetryFunctions @inline function theta_part(θ, λ, ζ)
    x = 1 + λ * θ
    if ζ == 1.0
        return x
    elseif ζ == 2.0
        return x * x
    elseif ζ == 4.0
        x2 = x * x; return x2 * x2
    elseif ζ == 16.0
        x2 = x * x; x4 = x2 * x2; x8 = x4 * x4; return x8 * x8
    else
        return x^ζ
    end
end
