# A/B for small LJ clusters: opt_elj (division-free) vs opt_elj + cached pair-energy matrix
# (old-atom energy = column sum of cached pair energies; row/col updated on accept).
# Prototype keeps the cache in globals (single state at a time).
include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
include("opt_elj.jl")
function runmoves!(st, ms, n)
    acc = 0
    for _ in 1:n; acc += MV.mc_move!(st, ms); end
    acc
end
function measure(cfg, pot, init!; n=300_000, reps=5)
    st = MCState(10.0, cfg, NVT(length(cfg)), pot; max_displ=[0.3, 0.1, 0.1, 0.1])
    ms = MV.MoveStrategy(NVT(length(cfg)))
    best = Inf; s = st
    for r in 1:reps
        Random.seed!(42); s = deepcopy(st); init!(s)
        t = @elapsed runmoves!(s, ms, n)
        best = min(best, t)
    end
    best / n * 1e9, s.en_tot, s
end
res = Dict()
for (name, cfg) in (("Ne13", ne13_config()), ("Ne55", ne55_config()))
    res[name] = measure(cfg, ne_potential(), s -> nothing)
end
const PE = Ref(zeros(0, 0)); const NEW = Ref(zeros(0))
function init_cache!(s)
    d2 = s.dist2_mat; N = size(d2, 1); c = PT.BoundaryConditions.r_cut(s.config.boundary_condition)
    PE[] = [(i != j && d2[i, j] ≤ c) ? PT.EnergyEvaluation.dimer_energy(s.potential, d2[i, j]) : 0.0 for i in 1:N, j in 1:N]
    NEW[] = zeros(N)
end
@eval PT.EnergyEvaluation function energy_update!(ev, config, pv, dist2_mat, new_dist2_vec, total_energy,
        potential::AbstractDimerPotential)
    index = ev.index; cutoff = r_cut(config.boundary_condition)
    E = Main.PE[]; newE = Main.NEW[]
    enew = 0.0; eold = 0.0
    @inbounds @simd for j in eachindex(new_dist2_vec)
        r2 = new_dist2_vec[j]
        e = ifelse((j ≠ index) & (r2 ≤ cutoff), dimer_energy(potential, r2), 0.0)
        newE[j] = e; enew += e; eold += E[j, index]
    end
    return total_energy + (enew - eold)
end
@eval MV function swap_config!(::AtomDisplacement, mc_state::MCState{BC,P}) where {BC,P<:AbstractDimerPotential}
    i = mc_state.ensemble_variables.index
    mc_state.config[i] = mc_state.ensemble_variables.trial_move
    mc_state.dist2_mat[i, :] = mc_state.new_dist2_vec
    mc_state.dist2_mat[:, i] = mc_state.new_dist2_vec
    E = Main.PE[]; E[i, :] = Main.NEW[]; E[:, i] = Main.NEW[]
    mc_state.en_tot, mc_state.new_en = mc_state.new_en, mc_state.en_tot
    mc_state.count_atom[1] += 1; mc_state.count_atom[2] += 1
    return nothing
end
for (name, cfg) in (("Ne13", ne13_config()), ("Ne55", ne55_config()))
    a = res[name]; b = measure(cfg, ne_potential(), init_cache!)
    println(name, ": opt_elj ", round(a[1], digits=1), " ns/move | +pair cache ", round(b[1], digits=1),
        " ns/move | x", round(a[1] / b[1], digits=2), " | dE=", abs(a[2] - b[2]),
        " max|dpos|=", maximum(norm.(a[3].config.positions .- b[3].config.positions)))
end
