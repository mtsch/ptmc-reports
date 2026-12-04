# Prototype: Wang–Landau / multicanonical sampling of Ne55 across the solid–liquid range,
# using the package's move machinery. Measures the solid↔liquid tunnelling time.
# Usage: julia wl.jl <wl_cycles> <muca_cycles> <seed>
include("setup.jl")
using ParallelTemperingMonteCarlo.MCMoves: AtomDisplacement, generate_move!, get_energy!, swap_config!
using Statistics, Serialization, Random
wl_cycles, muca_cycles, seed = parse.(Int, ARGS[1:3])
Random.seed!(seed)
const KBK = 3.16681196e-6
pot = ne_potential(); N = 55
st = MCState(10.0, ne55_config(), NVT(N), pot; max_displ=[0.5, 0.1, 0.1, 0.1])
mv = AtomDisplacement()
Elo, Ehi, dE = -10060.0, -8400.0, 10.0          # K
nb = round(Int, (Ehi - Elo) / dE)
bin(E) = floor(Int, (E / KBK - Elo) / dE) + 1
lng = zeros(nb); H = zeros(Int, nb)

function step!(st, lng, f; update=true)
    st.ensemble_variables.index = rand(1:N)
    generate_move!(mv, st)
    get_energy!(mv, st)
    b0 = bin(st.en_tot); b1 = bin(st.new_en)
    acc = 1 ≤ b1 ≤ nb && (b0 < 1 || b0 > nb || log(rand()) < lng[b0] - lng[b1])
    acc && swap_config!(mv, st)
    b = bin(st.en_tot)
    if update && 1 ≤ b ≤ nb
        lng[b] += f; H[b] += 1
    end
    return b
end

function run_all(st, lng, H, wl_cycles, muca_cycles)
# start: ground state is at the bottom of the range; walk in with the WL bias
f = 1.0; t = 0; stage = 0
for c in 1:wl_cycles
    for _ in 1:N; step!(st, lng, f); end
    t += N
    if c % 1000 == 0
        visited = H .> 0
        if count(visited) > 0.95nb && minimum(H[visited]) > 0.7mean(H[visited])
            f /= 2; fill!(H, 0); stage += 1
        end
        # 1/t switch (Belardinelli–Pereyra)
        if f < nb / t
            f = nb / t
        end
    end
end
println("WL done: stages=$stage f=$f visited bins=$(count(lng .> 0))/$nb")

# multicanonical production with fixed weights: measure tunnelling
E_solid = -9750.0; E_liquid = -8700.0      # K, from the dwell/freeze runs
state = 0; last = 0; tunnels = Int[]
Es = Float64[]
for c in 1:muca_cycles
    for _ in 1:N; step!(st, lng, 0.0; update=false); end
    E = st.en_tot / KBK
    c % 10 == 0 && push!(Es, E)
    if E < E_solid && state != 1
        state == 2 && push!(tunnels, c - last)
        state = 1; last = c
    elseif E > E_liquid && state != 2
        state == 1 && push!(tunnels, c - last)
        state = 2; last = c
    end
end
    return Es, tunnels, f, stage
end
Es, tunnels, f, stage = run_all(st, lng, H, wl_cycles, muca_cycles)
serialize("results/wl_$(seed).jls", (; lng, Elo, dE, Es, tunnels))
println("multicanonical: one-way tunnels=$(length(tunnels)) in $muca_cycles cycles; mean one-way time=$(isempty(tunnels) ? Inf : round(mean(tunnels))) cycles; round trip ≈ $(isempty(tunnels) ? Inf : round(2mean(tunnels)))")
