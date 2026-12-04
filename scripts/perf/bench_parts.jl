include("/tmp/claude-0/s/602108032885/scratchpad/perf/systems.jl")
using BenchmarkTools
const OPT = get(ENV, "OPT", "")
isempty(OPT) || include(joinpath(@__DIR__, OPT))
for (name, cfg, ens, pot) in systems(which=get(ENV,"ALL","0")=="1" ? :all : :noRunner)
    st = MCState(10.0, cfg, ens, pot; max_displ=[0.3, 0.05, 0.05, 0.05])
    ad = MV.AtomDisplacement()
    st.ensemble_variables.index = 3
    tg = @belapsed MV.generate_move!($ad, $st)
    te = @belapsed MV.get_energy!($ad, $st)
    ae = @allocated MV.get_energy!(ad, st)
    ts = @belapsed MV.swap_config!($ad, $st)
    line = "$(rpad(name,18)) atom: gen=$(round(tg*1e9,digits=1))ns energy=$(round(te*1e9,digits=1))ns ($(ae)B) swap=$(round(ts*1e9,digits=1))ns"
    if ens isa NPT
        vm = MV.VolumeChange()
        tvg = @belapsed MV.generate_move!($vm, $st)
        tve = @belapsed MV.get_energy!($vm, $st)
        tvs = @belapsed MV.swap_config!($vm, $st)
        av = @allocated MV.generate_move!(vm, st); av2 = @allocated MV.swap_config!(vm, st)
        line *= "\n   vol: gen=$(round(tvg*1e6,digits=2))us ($(av)B) energy=$(round(tve*1e6,digits=2))us swap=$(round(tvs*1e6,digits=2))us ($(av2)B)"
    end
    println(line)
end
