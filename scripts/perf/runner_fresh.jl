include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
include("opt_runner.jl"); include("opt_runner_fp.jl")
cfg = cu38_config(); pot = runner_cu()
function drift()
    Random.seed!(3)
    st = MCState(600.0, cfg, NVT(38), pot; max_displ=[0.3,0.1,0.1,0.1]); ms = MV.MoveStrategy(NVT(38))
    for _ in 1:300; MV.mc_move!(st, ms); end
    abs(st.en_tot - fresh_energy(st))
end
println("drift with package total_symm_calc: ", drift())
@eval PT.MachineLearningPotential.SymmetryFunctions function total_symm_calc(positions, dist2_mat, f_mat, radsymmfunctions, angsymmfunctions, Nrad, Nang)
    g_mat = zeros(Nrad + Nang, length(positions))
    for g_index in 1:Nrad
        g_mat[g_index, :] = calc_symm_vals!(positions, dist2_mat, f_mat, g_mat[g_index, :], radsymmfunctions[g_index])
    end
    for g_index in (Nrad + 1):(Nrad + Nang)
        g_mat[g_index, :] = calc_symm_vals!(positions, dist2_mat, f_mat, g_mat[g_index, :], angsymmfunctions[g_index - Nrad])
    end
    return g_mat
end
println("drift with loop fixed to (Nrad+1):(Nrad+Nang): ", drift())
