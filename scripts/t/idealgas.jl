# Ideal-gas NPT check: zero potential, isotropic volume moves only.
# Standard NPT (measure dV): p(V) ∝ V^N exp(-βPV)  =>  <βPV> = N+1
using ParallelTemperingMonteCarlo, StaticArrays, Random, Statistics
Random.seed!(1)
N = 4
temp = 100.0
beta = inv(temp * 3.16681196E-6)
P = 1 / beta              # so that <V> = N+1 (standard)
pot = ELJPotentialEven{1}([0.0])
ens = NPT(N, 0, 1, 0, P, false)
pos = [SVector(rand(3)...) for _ in 1:N]
conf = Config(pos, CubicBC(5.0^(1/3)))
st = MCState(temp, conf, ens, pot; max_displ=[0.1, 2.0, 0.1, 0.1], max_boxlength=1e9, max_boxheight=1e9)
ms = MoveStrategy(ens)
vs = Float64[]
for i in 1:2_000_000
    mc_move!(st, ms)
    i % 10 == 0 && push!(vs, volume(st.config.boundary_condition))
end
println("<βPV> = ", mean(vs) * beta * P, "   (standard NPT expects N+1 = ", N + 1, "; N+1/3 = ", N + 1/3, ")")
