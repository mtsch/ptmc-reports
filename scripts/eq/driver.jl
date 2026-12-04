# Experimental PT driver built from the package's own building blocks (MCState, mc_move!,
# exc_acceptance, exc_trajectories!, update_max_stepsize!, hamiltonian). With
# `exchange=:package, adapt=:always` it reproduces the logic of MCRun.mc_cycle!.
using ParallelTemperingMonteCarlo, Statistics, Random, Serialization, DataFrames, Arrow
using ParallelTemperingMonteCarlo.MCMoves: MoveStrategy, mc_move!
using ParallelTemperingMonteCarlo.Exchange: exc_acceptance, exc_trajectories!

Base.@kwdef struct PTOptions
    exchange::Symbol = :package     # :package (p=0.1, one random pair) or :deo
    exch_every::Int = 1             # for :deo, attempt all even/odd pairs every k cycles
    adapt::Symbol = :always         # :always (package), :eq_only, :none
    n_adjust::Int = 100
    min_acc::Float64 = 0.4
    max_acc::Float64 = 0.6
    max_displ0::Float64 = 0.1       # initial atom step (bohr); package default 0.1
    max_displ_cap::Float64 = Inf
    eq_cycles::Int = 0              # only used for adapt = :eq_only
end

"""
    run_pt(configs, temps, ensemble, pot, n_cycles, opts; seed, observe, observe_every)

`configs[i]` is the starting configuration of slot i. Returns a NamedTuple with the
per-cycle hamiltonian matrix (slot × cycle), walker matrix, exchange attempt/accept counts
per pair, final step sizes and observables.
"""
function run_pt(configs, temps, ensemble, pot, n_cycles, opts::PTOptions;
                seed=1, observe=nothing, observe_every=100)
    Random.seed!(seed)
    n = length(temps)
    states = [MCState(temps[i], configs[i], ensemble, pot; max_displ=[opts.max_displ0, 0.1, 0.1, 0.1]) for i in 1:n]
    ms = MoveStrategy(ensemble)
    n_steps = length(ms)
    H = Matrix{Float64}(undef, n, n_cycles)
    W = Matrix{Int16}(undef, n, n_cycles)
    walker = collect(Int16, 1:n)
    attempts = zeros(Int, n - 1)
    accepts = zeros(Int, n - 1)
    obs = observe === nothing ? nothing : Vector{Vector{Float64}}()
    displ_hist = Vector{Vector{Float64}}()
    rngs = [Xoshiro(seed * 1000 + i) for i in 1:n]

    function try_swap!(k)
        attempts[k] += 1
        a = exc_acceptance(states[k].beta, states[k + 1].beta,
                           hamiltonian(states[k], ensemble), hamiltonian(states[k + 1], ensemble))
        if rand() < a
            accepts[k] += 1
            exc_trajectories!(states[k], states[k + 1])
            walker[k], walker[k + 1] = walker[k + 1], walker[k]
        end
    end

    for c in 1:n_cycles
        Threads.@threads :static for i in 1:n
            # task-local RNG would be fine too; explicit per-slot RNG keeps runs reproducible
            Random.seed!(rand(rngs[i], UInt64))
            st = states[i]
            for _ in 1:n_steps
                mc_move!(st, ms)
            end
        end
        if opts.exchange === :package
            if rand() < 0.1
                try_swap!(rand(1:(n - 1)))
            end
        elseif opts.exchange === :deo
            if c % opts.exch_every == 0
                parity = (c ÷ opts.exch_every) % 2
                for k in (1 + parity):2:(n - 1)
                    try_swap!(k)
                end
            end
        end
        adapt_now = c % opts.n_adjust == 0 &&
                    (opts.adapt === :always || (opts.adapt === :eq_only && c ≤ opts.eq_cycles))
        if adapt_now
            for st in states
                update_max_stepsize!(st, opts.n_adjust, ensemble, opts.min_acc, opts.max_acc)
                st.max_displ[1] = min(st.max_displ[1], opts.max_displ_cap)
            end
        elseif c % opts.n_adjust == 0
            for st in states
                st.count_atom[2] = 0
            end
        end
        for i in 1:n
            H[i, c] = hamiltonian(states[i], ensemble)
            W[i, c] = walker[i]
        end
        if observe !== nothing && c % observe_every == 0
            push!(obs, [observe(states[i]) for i in 1:n])
        end
        c % 1000 == 0 && push!(displ_hist, [st.max_displ[1] for st in states])
    end
    return (; H, W, attempts, accepts, obs, displ_hist, temps=collect(temps),
            final_displ=[st.max_displ[1] for st in states], states)
end

"""Long-format table for BlockedMultiHistogram / thermodynamic_properties."""
function to_table(res)
    n, m = size(res.H)
    return DataFrame(
        trajectory_id=repeat(1:n, m),
        temperature=repeat(res.temps, m),
        cycle=repeat(1:m; inner=n),
        hamiltonian=vec(res.H),
    )
end
