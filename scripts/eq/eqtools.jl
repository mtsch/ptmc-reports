# Diagnostics for parallel-tempering mixing and equilibration.
using Statistics, DataFrames

"""
    walker_matrix(exch_pair, n_traj)

`exch_pair[c]` = lower slot of the pair exchanged in cycle c (0 if none).
Returns W[slot, c] = walker id sitting in `slot` after cycle c.
"""
function walker_matrix(exch_pair::AbstractVector{<:Integer}, n_traj)
    n = length(exch_pair)
    W = Matrix{Int16}(undef, n_traj, n)
    cur = collect(Int16, 1:n_traj)
    for c in 1:n
        k = exch_pair[c]
        if k > 0
            cur[k], cur[k + 1] = cur[k + 1], cur[k]
        end
        for s in 1:n_traj
            W[s, c] = cur[s]
        end
    end
    return W
end

"""Reconstruct exchanged pair per cycle from a package stats DataFrame (works around the
slot-1 flag set when no exchange happened)."""
function exch_pairs_from_stats(df)
    n_traj = maximum(df.trajectory_id)
    n_cyc = maximum(df.cycle)
    flags = falses(n_traj, n_cyc)
    for r in eachrow(df)
        flags[r.trajectory_id, r.cycle] = r.exchanged
    end
    pairs = zeros(Int, n_cyc)
    for c in 1:n_cyc
        f = findall(@view flags[:, c])
        if length(f) == 2 && f[2] == f[1] + 1
            pairs[c] = f[1]
        end
    end
    return pairs, n_traj
end

"""
    round_trips(W; from=1)

Count completed round trips 1 → n → 1 for each walker and return
(n_round_trips_total, mean cycles per round trip, per-walker counts).
Cycles per round trip = n_walkers * n_cycles / n_round_trips.
"""
function round_trips(W)
    n_traj, n = size(W)
    # position of each walker over time
    pos = zeros(Int16, n_traj, n)
    for c in 1:n, s in 1:n_traj
        pos[W[s, c], c] = s
    end
    counts = zeros(Int, n_traj)
    for w in 1:n_traj
        state = 0 # 0 = unknown, 1 = last touched bottom, 2 = touched top after bottom
        for c in 1:n
            p = pos[w, c]
            if p == 1
                state == 2 && (counts[w] += 1)
                state = 1
            elseif p == n_traj && state == 1
                state = 2
            end
        end
    end
    tot = sum(counts)
    return (; total=tot, cycles_per_rt=tot == 0 ? Inf : n_traj * n / tot, counts)
end

"""Fraction of walkers that have visited both the lowest and highest slot by cycle c."""
function first_full_traversal(W)
    n_traj, n = size(W)
    seen_lo = falses(n_traj); seen_hi = falses(n_traj)
    done = zeros(Int, n_traj)
    for c in 1:n
        seen_lo[W[1, c]] = true
        seen_hi[W[n_traj, c]] = true
        for w in 1:n_traj
            if done[w] == 0 && seen_lo[w] && seen_hi[w]
                done[w] = c
            end
        end
    end
    return done
end

"""Accepted exchanges per cycle for each neighbouring pair."""
exchange_rate(pairs, n_traj, range) = [count(==(k), @view pairs[range]) / length(range) for k in 1:(n_traj - 1)]

"""Integrated autocorrelation time (in samples) by Sokal's automatic windowing."""
function tau_int(x; c=6.0)
    x = x .- mean(x)
    n = length(x)
    v = sum(abs2, x) / n
    v == 0 && return NaN
    τ = 0.5
    for t in 1:(n ÷ 2)
        ρ = sum(x[i] * x[i + t] for i in 1:(n - t)) / (n - t) / v
        τ += ρ
        t ≥ c * τ && return τ
    end
    return τ
end
"""Fast τ_int via FFT-free blocking estimate: τ ≈ (var of block means * B / var) / 2."""
function tau_blocking(x; nblocks=50)
    m = length(x) ÷ nblocks
    bm = [mean(@view x[((b - 1) * m + 1):(b * m)]) for b in 1:nblocks]
    return var(bm) * m / var(x) / 2
end

"""
Flow fraction f(slot): fraction of time a slot holds a walker whose last visited extreme
was the bottom (slot 1) rather than the top (slot n). Ideal PT gives a straight line from
1 to 0; a sharp step marks a bottleneck.
"""
function flow_fraction(W)
    n_traj, n = size(W)
    label = zeros(Int8, n_traj)  # per walker: 0 unknown, 1 = came from bottom, 2 = from top
    up = zeros(Int, n_traj); down = zeros(Int, n_traj)
    for c in 1:n
        label[W[1, c]] = 1
        label[W[n_traj, c]] = 2
        for s in 1:n_traj
            l = label[W[s, c]]
            l == 1 && (up[s] += 1)
            l == 2 && (down[s] += 1)
        end
    end
    return up ./ max.(up .+ down, 1)
end
