include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools
pot = ne_potential()
for cfg in (ne13_config(), ne55_config())
    st = MCState(10.0, cfg, NVT(length(cfg)), pot)
    v = st.dist2_mat[:, 3]
    print(length(cfg), " atom sum: "); @btime PT.EnergyEvaluation.dimer_energy_atom($pot, 3, Inf, $v)
    print("  view: "); @btime PT.EnergyEvaluation.dimer_energy_atom($pot, 3, Inf, $(view(st.dist2_mat, :, 3)))
    st.ensemble_variables.index = 3
    print("  get_energy!: "); @btime MV.get_energy!($(MV.AtomDisplacement()), $st)
    print("  energy_update!: "); @btime PT.EnergyEvaluation.energy_update!($(st.ensemble_variables), $(st.config), $(st.potential_variables), $(st.dist2_mat), $(st.new_dist2_vec), $(st.en_tot), $pot)
end
