# Does MoveStrategy(AtomDisplacement() => 30, ...) on a 55-atom cluster ever move atoms 31–55?
include("../eq/setup.jl")
using ParallelTemperingMonteCarlo.MCMoves: AtomDisplacement, MoveStrategy, mc_move!
conf = ne55_config(); st = MCState(10.0, conf, NVT(55), ne_potential())
ms = MoveStrategy(AtomDisplacement() => 30)
p0 = copy(st.config.positions)
for _ in 1:100_000; mc_move!(st, ms); end
moved = [st.config.positions[i] != p0[i] for i in 1:55]
println("atoms moved: 1–30: ", count(moved[1:30]), "/30;  31–55: ", count(moved[31:55]), "/25")
