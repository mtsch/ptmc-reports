# Pure driver overhead per cycle: mc_cycle! with n_steps = 0 (threads, last_stats NamedTuple,
# exchange attempt, step-size update, report!, sampling_step!).
include("/tmp/claude-0/s/602108032885/scratchpad/perf/bench_cycle_setup.jl")
for (name, cfg, ens, pot) in filter(s -> occursin(get(ENV, "ONLY", "Ne13"), s[1]), systems(which=:noRunner))
    states, ms, mcp, results, n_steps, rep = setup(cfg, ens, pot, 16, 4.0, 16.0, 20000)
    full!(states, ms, mcp, results, 0, rep, 10)
    GC.gc()
    t = @timed full!(states, ms, mcp, results, 0, rep, 20000)
    println(rpad(name, 16), " threads=", Threads.nthreads(), " overhead=", round(t.time / 20000 * 1e6, digits=2),
        " us/cycle (16 replicas), alloc ", round(t.bytes / 20000), " B/cycle")
    # empty threaded loop alone
    f(n) = for _ in 1:n; Threads.@threads for i in 1:16; end; end
    f(10); t2 = @timed f(20000)
    println("   empty @threads over 16: ", round(t2.time / 20000 * 1e6, digits=2), " us")
end
