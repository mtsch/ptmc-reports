using ParallelTemperingMonteCarlo, ParallelTemperingMonteCarlo.MCMoves, StaticArrays, Statistics, Random
Random.seed!(3)
R = 5.0
# (a) reference: hand-written Metropolis that REJECTS out-of-sphere proposals
function ref(step, n)
    x = SVector(0.0,0.0,0.0); acc = 0.0
    for i in 1:n
        y = x + step * (2 .* @SVector(rand(3)) .- 1)
        sum(abs2, y) <= R^2 && (x = y)
        acc += sum(abs2, x)
    end
    acc / n / R^2
end
# (b) the package, ideal gas
function pkg(step, n)
    st = MCState(20.0, Config([SVector(0.5i,0,0) for i in 1:3], SphericalBC(; radius=R)), NVT(3), ELJPotentialEven{1}([0.0]); max_displ=[step,0.1,0.1,0.1])
    ms = MoveStrategy(NVT(3)); acc = 0.0
    for i in 1:n; mc_move!(st, ms); acc += sum(abs2, st.config[1]); end
    acc / n / R^2
end
for f in (0.4, 0.1, 0.02)
    println("step = $(f)R   reference = $(round(ref(f*R, 3_000_000), digits=4))   package = $(round(pkg(f*R, 3_000_000), digits=4))   exact = 0.6")
end
