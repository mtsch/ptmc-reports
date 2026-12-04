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

temps = Dict("Ne13 sph NVT" => (4.0, 16.0), "Ne55 sph NVT" => (4.0, 16.0), "Ne32 cubic NPT" => (10.0, 25.0),
    "Ne108 cubic NPT" => (10.0, 25.0), "Cu38 EAM NVT" => (300.0, 1200.0), "Cu38 RuNNer NVT" => (300.0, 1200.0))
ntraj = parse(Int, get(ENV, "NTRAJ", "16"))
println("threads=", Threads.nthreads(), " n_traj=", ntraj)
for (name, cfg, ens, pot) in filter(s -> occursin(get(ENV, "ONLY", ""), s[1]), systems(which=get(ENV, "ALL", "0") == "1" ? :all : :noRunner))
    ncyc = occursin("RuNNer", name) ? 3 : (occursin("108", name) ? 300 : 2000)
    lo, hi = temps[name]
    st = setup(cfg, ens, pot, ntraj, lo, hi, ncyc)
    states, ms, mcp, results, n_steps, rep = st
    full!(states, ms, mcp, results, n_steps, rep, 2); bare!(states, ms, n_steps, 1)
    Random.seed!(7)
    s1 = deepcopy(states)
    GC.gc()
    tb = @timed bare!(s1, ms, n_steps, ncyc)
    s2 = deepcopy(states)
    GC.gc()
    tf = @timed full!(s2, ms, mcp, results, n_steps, rep, ncyc)
    nrow = length(rep.stats)
    println(rpad(name, 18), " bare=", round(tb.time / ncyc * 1e6, digits=1), " us/cyc (",
        round(tb.bytes / ncyc / 1e3, digits=2), " kB)  full=", round(tf.time / ncyc * 1e6, digits=1),
        " us/cyc (", round(tf.bytes / ncyc / 1e3, digits=2), " kB/cyc, gc ", round(100tf.gctime / tf.time, digits=1),
        "%)  ratio=", round(tf.time / tb.time, digits=2), "  stats rows=", nrow,
        " (", round(Base.summarysize(rep.stats) / max(nrow, 1), digits=0), " B/row)")
end
