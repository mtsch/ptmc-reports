# Experiment D: bulk Ne32, isotropic NPT at 1 atm, CubicBC, fcc start at the T=0 lattice.
# Usage: julia -t 4 expD_ne32npt.jl <scheme: package|deo> <seed> <n_cycles>
include("setup.jl"); include("driver.jl"); include("analyse.jl")
scheme, seed, n_cycles = ARGS[1], parse(Int, ARGS[2]), parse(Int, ARGS[3])
pot = ne_potential()
conf = face_centred_cubic(1; r_min=3.1 * AtoBohr)
N = length(conf)
pressure = 101325 * 2.2937122783969076e-13 / AtoBohr^3   # Pa → Hartree/bohr³ (as in scripts)
ens = NPT(N, pressure)
n_traj = 24
temps = collect(TempGrid{n_traj}(15.0, 45.0).t_grid)
if endswith(scheme, "_hot")
    # all replicas start from a liquid equilibrated at 36 K (NPT, same pressure)
    let st = MCState(36.0, conf, ens, pot; max_displ=[0.3, 0.05, 0.1, 0.1]), ms = MoveStrategy(ens)
        Random.seed!(seed + 5000)
        for _ in 1:(30_000 * length(ms)); mc_move!(st, ms); end
        global conf = Config(copy(st.config.positions), st.config.boundary_condition)
        println("hot start: V/atom = ", volume(conf.boundary_condition) / AtoBohr^3 / N, " Å^3")
    end
end
opts = startswith(scheme, "package") ? PTOptions() : PTOptions(exchange=:deo)
vol(st) = volume(st.config.boundary_condition)
t = @elapsed res = run_pt(fill(conf, n_traj), temps, ens, pot, n_cycles, opts; seed, observe=vol, observe_every=100)
s = summarise(res; label="ne32npt $scheme seed=$seed")
mkpath("results")
serialize("results/ne32npt_$(scheme)_$(seed)_$(n_cycles).jls", s)
println("ne32npt $scheme seed=$seed time=$(round(t))s rt=$(s.rt_total) cyc/rt=$(round(s.cycles_per_rt)) span=$(s.span) Tc=$(s.Tc) Cmax=$(s.Cmax) final vol-step(slot1/top)=$(round(res.states[1].max_displ[2],sigdigits=3))/$(round(res.states[end].max_displ[2],sigdigits=3))")
