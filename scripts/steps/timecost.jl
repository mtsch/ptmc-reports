# Cost of a forced-accepted vs forced-rejected atom move (serial, idle machine).
include("../perf/systems.jl")
using ParallelTemperingMonteCarlo.MCMoves: MoveStrategy, mc_move!
for (name, conf, ens, pot, T, n) in [("Ne55", ne55_config(), NVT(55), ne_potential(), 10.0, 200_000),
                                      ("Ne32 liquid", Config([x * (28 / 21.1)^(1 / 3) for x in face_centred_cubic(1; r_min=3.1 * AtoBohr).positions], CubicBC(face_centred_cubic(1; r_min=3.1 * AtoBohr).boundary_condition.box_length * (28 / 21.1)^(1 / 3))), NVT(32), ne_potential(), 34.0, 200_000),
                                      ("Cu38 EAM", cu38_config(), NVT(38), eam_cu(), 600.0, 50_000),
                                      ("Cu38 RuNNer", cu38_config(), NVT(38), runner_cu(), 600.0, 400)]
    st = MCState(T, conf, ens, pot; max_displ=[0.1, 0.1, 0.1, 0.1]); ms = MoveStrategy(ens)
    for acc in (false, true, false, true)
        mc_move!(st, ms, acc)
        t = @elapsed for _ in 1:n; mc_move!(st, ms, acc); end
        acc == true && println(name, ": accepted ", round(1e6t / n, sigdigits=3), " µs")
        acc == false && println(name, ": rejected ", round(1e6t / n, sigdigits=3), " µs")
    end
end
