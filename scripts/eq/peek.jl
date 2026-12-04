using ParallelTemperingMonteCarlo, Arrow, DataFrames
t = Arrow.Table(pkgdir(ParallelTemperingMonteCarlo, "test", "testing_data", "neon-55-100K.arrow"))
println(Arrow.getmetadata(t))
df = DataFrame(t)
println(names(df)); println(size(df)); println(first(df, 3))
println(extrema(df.cycle), " ", length(unique(df.trajectory_id)), " T: ", extrema(df.temperature))
