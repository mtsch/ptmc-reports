include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools, LinearAlgebra
pot = runner_cu(); nnp = pot.nnp
println(nnp.num_nodes, " ", nnp.activation_functions, " nparams=", nnp.n_params)
cfg = cu38_config()
st = MCState(600.0, cfg, NVT(38), pot)
G = st.potential_variables.g_matrix
ref = PT.MachineLearningPotential.ForwardPass.forward_pass(G, 38, nnp)
function build(nnp; order=:jfast)
    w = nnp.parameters; nn = Int.(nnp.num_nodes); p = 0
    Ws = Matrix{Float64}[]; bs = Vector{Float64}[]
    for l in 1:length(nn)-1
        a, b = nn[l], nn[l+1]
        if order == :jfast
            W = permutedims(reshape(w[p+1:p+a*b], b, a)); W = permutedims(W)  # b×a
        else
            W = reshape(w[p+1:p+a*b], a, b) |> permutedims
            W = permutedims(reshape(w[p+1:p+a*b], b, a))' |> collect
        end
        p += a*b
        push!(Ws, W); push!(bs, w[p+1:p+b]); p += b
    end
    @assert p == length(w)
    Ws, bs
end
function fwd!(out, Ws, bs, acts, G, bufs)
    x = G
    for l in eachindex(Ws)
        y = bufs[l]
        mul!(y, Ws[l], x)
        y .+= bs[l]
        if acts[l+1] == 2
            y .= tanh.(y)
        end
        x = y
    end
    out .= vec(x)
    out
end
for order in (:jfast, :ifast)
    Ws, bs = build(nnp; order)
    bufs = [zeros(size(W,1), 38) for W in Ws]
    out = zeros(38)
    fwd!(out, Ws, bs, nnp.activation_functions, G, bufs)
    println(order, " maxdiff=", maximum(abs.(out .- ref)), "  sum diff=", sum(out) - sum(ref))
    if order == :jfast
        @btime fwd!($out, $Ws, $bs, $(nnp.activation_functions), $G, $bufs)
    end
end
eat = zeros(38)
@btime PT.MachineLearningPotential.ForwardPass.forward_pass($eat, $G, 38, $nnp)
println(BLAS.get_num_threads())
