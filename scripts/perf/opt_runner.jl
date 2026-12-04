# Prototype 4: RuNNer single-species delta update.
#  - triple loop reordered: (j,k) pair outer, symmetry functions inner, so the geometry
#    (angles, distance sums) is computed once per pair instead of once per function;
#  - exp(-η Σr²) cached per distinct η, (1+λθ)^ζ cached per distinct (λ,ζ) (same
#    expressions -> bitwise identical values);
#  - pairs whose old and new cutoff products are both exactly zero are skipped (exact);
#  - no row copies of g_matrix, no nested Threads.@threads, no copy(g_matrix) / broadcast
#    allocations; forward pass writes into the preallocated new_en_atom.
const DM = PT.MachineLearningPotential.DeltaMatrix
const SF = PT.MachineLearningPotential.SymmetryFunctions
const CO = PT.MachineLearningPotential.Cutoff

struct AngPlan
    rows::Vector{Int}      # g_matrix row of each active (type 111) angular function
    eta_idx::Vector{Int}   # index into etas
    lz_idx::Vector{Int}    # index into lz
    tpz::Vector{Float64}
    lam::Vector{Float64}
    zeta::Vector{Float64}
    etas::Vector{Float64}
    lz::Vector{Tuple{Float64,Float64}}
end
const PLANS = IdDict{Any,AngPlan}()
function angplan(ang, Nrad)
    get!(PLANS, ang) do
        rows = Int[]; ei = Int[]; li = Int[]; tpz = Float64[]; lam = Float64[]; zet = Float64[]
        etas = Float64[]; lz = Tuple{Float64,Float64}[]
        for s in eachindex(ang)
            sf = ang[s]
            sf.type_vec == 111 || continue
            push!(rows, Nrad + s)
            e = findfirst(==(sf.eta), etas); e === nothing && (push!(etas, sf.eta); e = length(etas))
            l = findfirst(==((sf.lambda, sf.zeta)), lz); l === nothing && (push!(lz, (sf.lambda, sf.zeta)); l = length(lz))
            push!(ei, e); push!(li, l); push!(tpz, sf.tpz); push!(lam, sf.lambda); push!(zet, sf.zeta)
        end
        AngPlan(rows, ei, li, tpz, lam, zet, etas, lz)
    end
end

@eval DM function total_thr_symm!(g::Matrix{Float64}, position, new_position, d2::Matrix{Float64},
        nd2::Vector{Float64}, f::Matrix{Float64}, nf::Vector{Float64}, i::Int,
        rad, ang, Nrad, Nang)
    N = size(g, 2)
    @inbounds for s in 1:Nrad
        sf = rad[s]
        sf.type_vec == 11 || continue
        η, gn = sf.eta, sf.G_norm
        for j in 1:N
            j == i && continue
            g1, g2 = adjust_radial_symm_val!(g[s, i], g[s, j], nd2[j], d2[i, j], nf[j], f[i, j], η, gn)
            g[s, i] = g1; g[s, j] = g2
        end
    end
    plan = Main.angplan(ang, Nrad)
    ne = length(plan.etas); nl = length(plan.lz)
    expn = Vector{Float64}(undef, ne); expo = similar(expn)   # tiny; could be preallocated
    tn = Matrix{Float64}(undef, 3, nl); to = similar(tn)
    p_i = position[i]
    @inbounds for j in 1:N
        j == i && continue
        p_j = position[j]
        for k in (j + 1):N
            k == i && continue
            fn_ij, fn_ik, f_jk = nf[j], nf[k], f[j, k]
            f_ij, f_ik = f[i, j], f[i, k]
            zero_new = (fn_ij == 0) | (fn_ik == 0) | (f_jk == 0)
            zero_old = (f_ij == 0) | (f_ik == 0) | (f_jk == 0)
            (zero_new & zero_old) && continue
            p_k = position[k]
            rn_ij, rn_ik = nd2[j], nd2[k]
            r_ij, r_ik, r_jk = d2[i, j], d2[i, k], d2[j, k]
            θn = all_angular_measure(new_position, p_j, p_k, rn_ij, rn_ik, r_jk)
            θo = all_angular_measure(p_i, p_j, p_k, r_ij, r_ik, r_jk)
            for e in 1:ne
                η = plan.etas[e]
                expn[e] = exponential_part(η, rn_ij, rn_ik, r_jk, fn_ij, fn_ik, f_jk)
                expo[e] = exponential_part(η, r_ij, r_ik, r_jk, f_ij, f_ik, f_jk)
            end
            for l in 1:nl
                λ, ζ = plan.lz[l]
                for a in 1:3
                    tn[a, l] = theta_part(θn[a], λ, ζ)
                    to[a, l] = theta_part(θo[a], λ, ζ)
                end
            end
            for q in eachindex(plan.rows)
                row = plan.rows[q]; en = expn[plan.eta_idx[q]]; eo = expo[plan.eta_idx[q]]
                l = plan.lz_idx[q]; tpz = plan.tpz[q]
                g[row, i] = adjust_angular_symm_val!(g[row, i], tn[1, l], to[1, l], en, eo, tpz)
                g[row, j] = adjust_angular_symm_val!(g[row, j], tn[2, l], to[2, l], en, eo, tpz)
                g[row, k] = adjust_angular_symm_val!(g[row, k], tn[3, l], to[3, l], en, eo, tpz)
            end
        end
    end
    return g
end

@eval PT.EnergyEvaluation begin
    function get_new_state_vars!(trial_pos::PositionVector, atomindex::Int, config::Config,
            pv::NNPVariables, dist2_mat::Matrix{Float64}, new_dist2_vec::Vector{Float64},
            pot::RuNNerPotential{Nrad,Nang}) where {Nrad,Nang}
        @inbounds for j in eachindex(new_dist2_vec)
            pv.new_f_vec[j] = cutoff_function(sqrt(new_dist2_vec[j]), pot.r_cut)
        end
        copyto!(pv.new_g_matrix, pv.g_matrix)
        total_thr_symm!(pv.new_g_matrix, config, trial_pos, dist2_mat, new_dist2_vec,
            pv.f_matrix, pv.new_f_vec, atomindex, pot.radsymfunctions, pot.angsymfunctions,
            Nrad, Nang)
        return pv
    end
    function calc_new_runner_energy!(pv::NNPVariables, pot::RuNNerPotential)
        forward_pass(pv.new_en_atom, pv.new_g_matrix, length(pv.en_atom_vec), pot.nnp)
        return sum(pv.new_en_atom)
    end
end
