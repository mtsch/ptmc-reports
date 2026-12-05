# Cost of atom vs volume moves (accepted / rejected), serial on an idle machine.
include("../perf/systems.jl")
using ParallelTemperingMonteCarlo.MCMoves: AtomDisplacement, VolumeChange, MoveStrategy, mc_move!
P1 = 101325 * 2.2937122783969076e-13 / AtoBohr^3
for (name, conf, ens) in [("Ne32 NPT", face_centred_cubic(1; r_min=3.1 * AtoBohr), NPT(32, P1)),
                          ("Ne108 NPT", ne_fcc_config(3), npt_ensemble(108))]
    st = MCState(20.0, conf, ens, ne_potential(); max_displ=[0.3, 0.02, 0.1, 0.1])
    for (mvname, mv, n) in (("atom", AtomDisplacement(), 200_000), ("volume", VolumeChange(), 20_000))
        ms = MoveStrategy(mv => 1)
        for acc in (false, true, false, true)
            mc_move!(st, ms, acc)
            t = @elapsed for _ in 1:n; mc_move!(st, ms, acc); end
            println(name, " ", mvname, acc ? " accepted " : " rejected ", round(1e6t / n, sigdigits=3), " µs")
        end
    end
end
