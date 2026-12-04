using ParallelTemperingMonteCarlo, StaticArrays
pot = ELJPotentialEven{2}([-1.0, 1.0])
ens = NVT(4)
conf = Config([SVector(rand(3)...) .* 3 for _ in 1:4], CubicBC(6.0))
st = MCState(10.0, conf, ens, pot)
for (g, s) in ((false,false),(true,false),(false,true),(true,true))
    ms = MoveStrategy(ens; gaussian=g, scaled=s)
    try
        for i in 1:100; mc_move!(st, ms); end
        println("gaussian=$g scaled=$s OK")
    catch e
        println("gaussian=$g scaled=$s FAILED: ", sprint(showerror, e)[1:min(end,120)])
    end
end
