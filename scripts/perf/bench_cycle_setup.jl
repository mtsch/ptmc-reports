# Per-cycle cost of the full driver (mc_cycle! incl. threads, exchange, step-size update,
# reporter, sampling) vs. the bare moves. Usage: julia -t K bench_cycle.jl [ALL=1]
include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
const OPT = get(ENV, "OPT", "")
isempty(OPT) || include(OPT)
const MR = PT.MCRun
cd("/tmp/claude-0/s/602108032885/scratchpad/perf/runs")

function setup(cfg, ens, pot, n_traj, Tlo, Thi, ncyc)
    temp = TempGrid{n_traj}(Tlo, Thi)
    mcp = MCParams(ncyc, n_traj, length(cfg); mc_sample=1, n_adjust=100)
    rep = MR.Reporter(cfg, pot, ens, mcp; filename=nothing, flush_interval=10^9,
        verbose=false, return_stats=true, extra_metadata=nothing)
    states, ms, results, n_steps, _ = PT.Initialization.initialisation(mcp, temp, cfg, pot, ens)
    for s in states; push!(s.ham, 0.0, 0.0); end
    PT.MCSampling.initialise_histograms!(mcp, results, [states[1].en_tot * 1.2, states[1].en_tot * 0.5],
        states[1].config.boundary_condition)
    return states, ms, mcp, results, n_steps, rep
end
function bare!(states, ms, n_steps, ncyc)
    for _ in 1:ncyc, s in states, _ in 1:n_steps
        MV.mc_move!(s, ms)
    end
end
function full!(states, ms, mcp, results, n_steps, rep, ncyc)
    for i in 1:ncyc
        MR.mc_cycle!(states, ms, mcp, n_steps, results, i, false, nothing, rep)
    end
end
