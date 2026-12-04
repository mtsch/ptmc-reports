include("setup.jl"); include("driver.jl"); include("eqtools.jl")
pot = ne_potential(); conf = ne55_config(); n=51
temps = collect(TempGrid{n}(5.0, 20.0).t_grid)
res = run_pt(fill(conf, n), temps, NVT(55), pot, 20000, PTOptions(exchange=:deo); seed=3)
println("acc per pair: ", round.(res.accepts ./ res.attempts, digits=2))
pos = zeros(Int, n, 20000); for c in 1:20000, s in 1:n; pos[res.W[s,c], c] = s; end
println("walker 26 positions, cycles 10001:10060: ", pos[26, 10001:10060])
println("walker 1 positions every 500: ", pos[1, 500:500:20000])
println(round_trips(res.W))
