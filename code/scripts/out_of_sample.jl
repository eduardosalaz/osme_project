#=
Out-of-sample test of the day-ahead decisions on the 24-bus case.

ImpD and the market with virtual bidding both rest on someone knowing the distribution of
the wind: the central dispatcher that picks the cap, the arbitrager that equates the
day-ahead price to the expected balancing price. In the experiments that knowledge is the
100 reduced scenarios, and the costs reported are computed on the same 100. Here every
day-ahead decision is still taken on the 100 scenarios (base seed), and then evaluated on
N_SAMPLES fresh draws from the distribution the scenarios were reduced from (same Beta
marginals and correlation, another random seed, no reduction):

  ConvD    wind cleared at the forecast of the 100 scenarios
  StochD   the first-stage dispatch of the stochastic program on the 100 scenarios
  ImpD     the wind the bilevel MILP cleared (results/results_rts24.csv)
  VB       the price-consistent q of results/virtual_summary_<case>.csv (cases without
           congestion; in the congested case the grid point of smallest gap, "VBgrid")

For each: the in-sample cost (recomputed here, as a check on the evaluator), the
out-of-sample mean cost with its standard error, and the probability of load shedding.
Differences between designs are reported with paired standard errors, since all designs
face the same samples. Without congestion a sweep of q on the fresh samples also gives
the q that would have been best out of sample, i.e. what ImpD would cost with the sample
itself as its scenario set, and hence the regret of deciding on 100 scenarios.

One balancing LP is kept in memory per dispatch and re-solved from a warm start for each
sample (scenario_costs in src/virtual.jl: the wind enters only the right-hand side and the
spillage bounds).

Run: julia out_of_sample.jl            all three cases
     julia out_of_sample.jl fig2a      one case by its file stem
Writes results/out_of_sample_<case>.csv.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "scenarios.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))

const WANTED = ARGS
const N_SAMPLES = 5000
const SAMPLE_SEED = 20261126        # not one of the scenario seeds (2014, 1 to 4)
const Q_STEP = 5.0                  # MW, sweep of q on the fresh samples
gurobi_log!(results_path("gurobi_out_of_sample" * (isempty(WANTED) ? "" : "_" * join(WANTED, "_")) * ".txt"))

"The system with its scenarios replaced by per-unit samples scaled to the farms' capacities."
function with_samples(sys::System, wind5_pu::AbstractVector{<:Real}, wind7_pu::AbstractVector{<:Real})
    W = permutedims(hcat(sys.wind[1].cap .* wind5_pu, sys.wind[2].cap .* wind7_pu))
    return System(; nnodes = sys.nnodes, ref = sys.ref, lines = sys.lines, blocks = sys.blocks, Rup = sys.Rup,
                  Rdn = sys.Rdn, demand = sys.demand, wind = sys.wind, W, prob = fill(1 / length(wind5_pu), length(wind5_pu)),
                  voll = sys.voll)
end

mean_and_se(x::AbstractVector{<:Real}) = (mean(x), std(x) / sqrt(length(x)))

reference = Dict((row["case"], num(row["penetration"])) => row for row in read_csv(results_path("results_rts24.csv")))

for case in CASES
    (isempty(WANTED) || case.file in WANTED) || continue
    wind5_pu, wind7_pu = sample_wind(normal_space_rho(case.rho, MARG), MARG, N_SAMPLES, Xoshiro(SAMPLE_SEED))
    virtual = Dict(num(row["penetration"]) => row for row in read_csv(results_path("virtual_summary_$(case.file).csv")))
    out = open(results_path("out_of_sample_$(case.file).csv"), "w")
    println(out, "case,penetration,design,wind_bus5,wind_bus7,in_sample,in_sample_reported,out_of_sample,standard_error,",
            "shed_probability,minus_impd,minus_impd_se,forecast_in_sample,forecast_out_of_sample")
    println("\n== $(case.label): decisions on the 100 scenarios, cost on $N_SAMPLES fresh samples (mean ± standard error)")
    @printf("  %5s | %-22s | %-22s | %-22s | %-22s | %-18s | %s\n", "pen", "StochD  in / out", "ImpD  in / out",
            "VB  in / out", "ConvD  in / out", "VB - ImpD out", "best q out of sample")
    for penetration in case.pens
        t_start = time()
        sys = load_case(case, penetration)
        fresh = with_samples(sys, wind5_pu, wind7_pu)
        ref, row = reference[(case.label, penetration)], virtual[penetration]
        vb_caps = case.congested ? [num(row["mingap_cap5"]), num(row["mingap_cap7"])] : split_caps(sys, num(row["vb_q_lo"]))
        vb_name = case.congested ? "VBgrid" : "VB"
        stochastic = stochd(sys)
        decisions = [("StochD", stochastic.p, stochastic.pw, num(ref["stochd"])),
                     ("ImpD", clear_dayahead(sys, [num(ref["impd_wind_bus5"]), num(ref["impd_wind_bus7"])]), num(ref["impd"])),
                     (vb_name, clear_dayahead(sys, vb_caps), case.congested ? num(row["mingap_cost"]) : num(row["vb_cost_lo"])),
                     ("ConvD", clear_dayahead(sys, forecast(sys)), num(ref["convd"]))]
        decisions = [length(d) == 4 ? d : (d[1], d[2].p, d[2].pw, d[3]) for d in decisions]
        results = Dict{String, NamedTuple}()
        for (name, dispatch, wind_cleared, reported) in decisions
            in_costs, _ = scenario_costs(sys, dispatch)
            out_costs, out_shed = scenario_costs(fresh, dispatch)
            in_sample = sum(sys.prob .* in_costs)
            abs(in_sample - reported) > 0.5 && @warn "in-sample cost differs from the reported one" case.label penetration name in_sample reported
            results[name] = (; wind_cleared, in_sample, reported, out_costs, shed = mean(out_shed))
        end
        for (name, _, _, _) in decisions
            r = results[name]
            mean_out, se_out = mean_and_se(r.out_costs)
            difference, difference_se = mean_and_se(r.out_costs .- results["ImpD"].out_costs)
            println(out, join((case.label, penetration, name, r.wind_cleared..., r.in_sample, r.reported, mean_out, se_out, r.shed,
                               difference, difference_se, sum(forecast(sys)), sum(forecast(fresh))), ","))
        end
        # the q that would have been best on the fresh samples (no congestion: only q matters)
        best_text = ""
        if !case.congested
            q_low = max(0.0, min(sum(results["ImpD"].wind_cleared), sum(results["VB"].wind_cleared)) - 80)
            best = (q = NaN, cost = Inf, costs = Float64[], shed = 0.0)
            for q in q_low:Q_STEP:sum(forecast(sys)) + 20
                clearing = clear_dayahead(sys, split_caps(sys, q))
                costs, shed = scenario_costs(fresh, clearing.p)
                mean(costs) < best.cost && (best = (q = sum(clearing.pw), cost = mean(costs), costs = costs, shed = mean(shed)))
            end
            difference, difference_se = mean_and_se(best.costs .- results["ImpD"].out_costs)
            println(out, join((case.label, penetration, "best q out of sample", split_caps(sys, best.q)..., NaN, NaN, best.cost,
                               std(best.costs) / sqrt(N_SAMPLES), best.shed, difference, difference_se,
                               sum(forecast(sys)), sum(forecast(fresh))), ","))
            best_text = @sprintf("q %6.1f cost %7.1f (ImpD q %6.1f)", best.q, best.cost, sum(results["ImpD"].wind_cleared))
        end
        flush(out)
        cell(name) = @sprintf("%7.1f / %7.1f ± %-4.1f", results[name].in_sample, mean_and_se(results[name].out_costs)...)
        difference, difference_se = mean_and_se(results[vb_name].out_costs .- results["ImpD"].out_costs)
        @printf("  %5.3f | %s | %s | %s | %s | %7.1f ± %-6.1f | %s  (%.0f s)\n", penetration, cell("StochD"), cell("ImpD"),
                cell(vb_name), cell("ConvD"), difference, difference_se, best_text, time() - t_start)
    end
    close(out)
end
println("\nWrote out_of_sample_<case>.csv")
