include("setup.jl"); include("driver.jl")
pot = ne_potential()
for (name, conf, n_traj) in (("ne13", ne13_config(), 25), ("ne38fcc", ne38_config(:fcc), 32), ("ne38ico", ne38_config(:ico), 32), ("ne55", ne55_config(), 51))
    N = length(conf)
    st = MCState(5.0, conf, NVT(N), pot)
    temps = TempGrid{n_traj}(5.0, 15.0).t_grid
    run_pt(fill(conf, n_traj), temps, NVT(N), pot, 20, PTOptions())
    t = @elapsed run_pt(fill(conf, n_traj), temps, NVT(N), pot, 300, PTOptions())
    println(name, ": E0 = ", st.en_tot, " Ha = ", st.en_tot/3.16681196e-6, " K;  ms/cycle = ", 1000t/300, "  Q4 = ", Q_l(conf.positions, 1.39*NE_RNN))
end
