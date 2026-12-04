include("eqtools.jl")
using ParallelTemperingMonteCarlo, DataFrames, Statistics
using ParallelTemperingMonteCarlo.MultiHistogramAnalysis: collapse

"""Summaries for one run (everything needed later; the raw matrix is not kept)."""
function summarise(res; label="", block=1000, window=10, eq_frac=1 / 6, num_bins=1000)
    n, m = size(res.H)
    rt = round_trips(res.W)
    pos = zeros(Int16, n, m)
    for c in 1:m, s in 1:n
        pos[res.W[s, c], c] = s
    end
    hops = median([count(c -> pos[w, c] != pos[w, c - 1], 2:m) for w in 1:n])
    span = median([maximum(@view pos[w, :]) - minimum(@view pos[w, :]) for w in 1:n])
    ft = first_full_traversal(res.W)
    flow = flow_fraction(res.W)
    acc = res.accepts ./ max.(res.attempts, 1)
    tbl = to_table(res)
    bmh = BlockedMultiHistogram(tbl.trajectory_id, tbl.temperature, tbl.cycle, tbl.hamiltonian;
                                num_bins, num_blocks=m ÷ block)
    eqa = equilibration_analysis(bmh; window_size=window)
    eqb = round(Int, eq_frac * length(bmh))
    mh = collapse(bmh, (eqb + 1):length(bmh))
    props = thermodynamic_properties(mh; show_progress=false)
    Tc, Cmax = heat_capacity_peak(props; warn=false)
    prod = (round(Int, eq_frac * m) + 1):m
    taus = [tau_blocking(res.H[s, prod]; nblocks=40) for s in 1:n]
    return (; label, n, m, rt_total=rt.total, cycles_per_rt=rt.cycles_per_rt,
            walkers_with_rt=count(>(0), rt.counts), hops, span,
            first_traversal_median=median_or(ft[ft .> 0], missing), never_traversed=count(==(0), ft),
            flow, exch_acc=acc, exch_attempt_rate=sum(res.attempts) / m,
            eqa, Tc, Cmax, props=props[:, [:temperature, :heat_capacity]], taus,
            displ_hist=res.displ_hist, final_displ=res.final_displ, temps=res.temps, obs=res.obs)
end
median_or(x, d) = isempty(x) ? d : Statistics.median(x)
