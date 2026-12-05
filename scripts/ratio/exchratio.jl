# PT with DEO exchange every m atom moves per replica (m = N/4 ... 4N). Ne13, 16 replicas.
# Usage: exchratio.jl <m_over_N> <seed>
include("../eq/setup.jl"); include("../eq/eqtools.jl")
using ParallelTemperingMonteCarlo.MCMoves: AtomDisplacement, mc_move!
using ParallelTemperingMonteCarlo.Exchange: exc_acceptance, exc_trajectories!
r, seed = parse(Float64, ARGS[1]), parse(Int, ARGS[2])
conf = ne13_config(); N = 13; ens = NVT(N); pot = ne_potential()
temps = collect(TempGrid{16}(4.0, 14.0).t_grid); n = length(temps)
m = round(Int, r * N)                       # atom moves per replica between exchange rounds
Random.seed!(seed)
st = [MCState(temps[i], conf, ens, pot; max_displ=[0.1, 0.1, 0.1, 0.1]) for i in 1:n]
am = AtomDisplacement()
walker = collect(1:n)
rtstate = zeros(Int, n); rtcount = Ref(0); counting = Ref(false)
function track!()
    # walker[k] is the walker in slot k; round trip = slot 1 -> slot n -> slot 1
    w1 = walker[1]; wn = walker[n]
    rtstate[wn] == 1 && (rtstate[wn] = 2)
    if rtstate[w1] == 2
        counting[] && (rtcount[] += 1)
    end
    rtstate[w1] = 1
end
function block!(nmoves)
    for s in st, _ in 1:nmoves
        s.ensemble_variables.index = rand(1:N); mc_move!(am, s, nothing)
    end
end
function exch!(parity)
    for k in (1 + parity):2:(n - 1)
        a = exc_acceptance(st[k].beta, st[k + 1].beta, st[k].en_tot, st[k + 1].en_tot)
        if rand() < a
            exc_trajectories!(st[k], st[k + 1]); walker[k], walker[k + 1] = walker[k + 1], walker[k]
        end
    end
    track!()
end
# equilibration with the package's adaptation (per N moves), then fixed steps
for c in 1:20_000
    block!(N); exch!(c % 2)
    if c % 100 == 0
        for s in st; update_max_stepsize!(s, 100, ens, 0.4, 0.6); end
    end
end
sweeps = parse(Int, get(ENV, "SWEEPS", "400000"))                             # total atom moves per replica = sweeps * N
nblocks = round(Int, sweeps * N / m)
rec = max(1, round(Int, N / m))              # record about once per sweep
E1 = Float64[]; Em = Float64[]; counting[] = true
t = @elapsed for b in 1:nblocks
    block!(m); exch!(b % 2)
    if b % rec == 0
        push!(E1, st[1].en_tot); push!(Em, st[8].en_tot)
    end
end
units = rec * m / N                          # sweeps per record
rtot = rtcount[]
println("r=$r seed=$seed m=$m tau1=$(round(tau_int(E1)*units,sigdigits=4)) tau1_blk=$(round(tau_blocking(E1)*units,sigdigits=4)) tau8=$(round(tau_int(Em)*units,sigdigits=4)) roundtrips=$rtot per_1e5_sweeps=$(round(rtot/sweeps*1e5,sigdigits=3)) time=$(round(t,digits=1))")
