#=
Robustness checks for the replication of Morales et al. (2014), all from one sweep:

  1. Scenario-set fragility. The whole 24-bus sweep (Figs. 2a, 2b, 3) and the StochD part
     of Table 7 are repeated with several independent scenario draws (seeds). The paper's
     own scenarios are one such draw, so the spread across seeds shows how much of any
     difference from the paper is sampling noise.
  2. Price consistency (Morales and Pineda 2017). At every point and for every model:
     gap_n = lambda_D,n - E[lambda_B,n], the day-ahead price minus the expected balancing
     price at each bus. Reported as the load-weighted mean and the max over buses.
  3. Cost recovery per scenario. The paper claims ConvD and ImpD guarantee non-negative
     profit for flexible producers in every scenario, and StochD only in expectation.
     At every point and for every model: the minimum profit of any flexible unit in any
     scenario, and the largest probability of a loss among flexible units. Wind producers
     are reported too, since they bear the balancing cost under ConvD.

Caveat for 2 and 3: balancing prices are not unique when a unit is at a limit, and the
solver returns one valid value. Gaps and profits depend on that choice; costs do not.

Seed 2014 regenerates exactly the base scenarios of data/ (same procedure as make_scenarios.jl).

Run:  julia -t auto robustness.jl                 seeds 2014 1 2 3 4, full grids (about 30 min)
      julia -t auto robustness.jl 2014 7 8        chosen seeds
      julia -t auto robustness.jl quick           seeds 2014 and 1, coarse grids
      (quick and chosen-seed runs add _quick or _seeds_<list> to the file names)
Output: robustness_points.csv, robustness_breakpoints.csv, robustness_table7.csv, and a
summary printed at the end, all in results/. Scenario files go to data/scenarios/.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "scenarios.jl"))
using Statistics

const QUICK = "quick" in ARGS
const SEEDS = QUICK ? [2014, 1] :
              (isempty(filter(arg -> arg != "quick", ARGS)) ? [2014, 1, 2, 3, 4] : parse.(Int, ARGS))
# quick runs and runs on chosen seeds write to their own files, never over the full ones
const SUFFIX = QUICK ? "_quick" : (SEEDS == [2014, 1, 2, 3, 4] ? "" : "_seeds_" * join(SEEDS, "_"))
const LOSS_TOL = 0.01       # $: profits below -LOSS_TOL count as a loss
const BREAK_REL = 0.05      # breaking point: first penetration where ConvD exceeds StochD by 5%

# coarse grid in quick mode: every other penetration
# (label, rho, congested, penetrations, paper breaking point)
cases = [(case.label, case.rho, case.congested, collect(pens_of(case; quick = QUICK)), case.paper_break)
         for case in CASES]

# ------------------------------------------------------------------ metrics

"Day-ahead price minus expected balancing price, per bus: load-weighted mean and max |gap|."
function price_gap(sys::System, result)
    gap = result.λD .- result.λB * sys.prob
    w = sys.demand ./ sum(sys.demand)
    return (; mean = sum(w .* gap), maxabs = maximum(abs.(gap)))
end

"Worst-case profit and largest loss probability among flexible units; same for wind."
function recovery(sys::System, result)
    profit = profits(sys, result)
    flexible = findall(>(0), sys.Rup)
    profit_flexible = profit.gen[flexible, :]
    stats_flexible = profit_stats(profit_flexible, sys.prob; tol = LOSS_TOL)
    stats_wind = profit_stats(profit.wind, sys.prob; tol = LOSS_TOL)
    return (; flex_min = minimum(profit_flexible), flex_ploss = maximum(stats_flexible.ploss),
            wind_exp = sum(stats_wind.expected), wind_ploss = maximum(stats_wind.ploss))
end

# ------------------------------------------------------------------ sweep

rows = NamedTuple[]
failures = String[]
out_csv = open(results_path("robustness_points$(SUFFIX).csv"), "w")
println(out_csv, "seed,case,penetration,model,cost,gap_mean,gap_maxabs,flex_min_profit,flex_max_ploss,wind_exp_profit,wind_max_ploss,impd_wind_total")

for seed in SEEDS
    println("\n=== seed $seed")
    for (label, rho, congested, penetrations, _) in cases
        scenario_path = scenario_file(rho, seed)
        @printf("  %s\n", label)
        for penetration in penetrations
            try
                log_note("== seed $seed, $label, penetration $penetration")
                sys = load_rts24(scenario_path; penetration, congested)
                results = (ConvD = convd(sys), StochD = stochd(sys), ImpD = impd(sys))
                for (model_name, result) in pairs(results)
                    gap, cost_recovery = price_gap(sys, result), recovery(sys, result)
                    wind_total = model_name == :ImpD ? sum(result.pw) : NaN
                    row = (; seed, case = label, pen = penetration, model = String(model_name), cost = result.total,
                           gap_mean = gap.mean, gap_maxabs = gap.maxabs, cost_recovery..., wtot = wind_total)
                    push!(rows, row)
                    println(out_csv, join(values(row), ","))
                end
                flush(out_csv)
                @printf("    %.3f  ConvD %8.1f  StochD %8.1f  ImpD %8.1f\n",
                        penetration, results.ConvD.total, results.StochD.total, results.ImpD.total)
            catch err
                message = "seed $seed, $label, pen $penetration: $(sprint(showerror, err))"
                push!(failures, message)
                @warn message
            end
        end
    end
end
close(out_csv)

# ------------------------------------------------------------------ Table 7 (StochD) per seed

table7_csv = open(results_path("robustness_table7$(SUFFIX).csv"), "w")
println(table7_csv, "seed,unit,stochd_expected,stochd_avgloss,stochd_ploss")
table7_by_seed = Dict{Int,NamedTuple}()
for seed in SEEDS
    sys = load_rts24(scenario_file(0.35, seed); penetration = 0.38)
    stats = profit_stats(profits(sys, stochd(sys)).gen, sys.prob; tol = LOSS_TOL)
    table7_by_seed[seed] = stats
    for unit in (1, 6, 11, 12)
        println(table7_csv, join((seed, unit, stats.expected[unit], stats.avgloss[unit], stats.ploss[unit]), ","))
    end
end
close(table7_csv)

# ------------------------------------------------------------------ breaking points

breaks_csv = open(results_path("robustness_breakpoints$(SUFFIX).csv"), "w")
println(breaks_csv, "seed,case,breakpoint_5pct,convd_argmin")
breaks_by_case = Dict{String,Vector{Tuple{Float64,Float64}}}()
for seed in SEEDS, (label, _, _, _, _) in cases
    select(model_name) = sort(filter(row -> row.seed == seed && row.case == label && row.model == model_name, rows);
                              by = row -> row.pen)
    conv_rows, stoch_rows = select("ConvD"), select("StochD")
    (isempty(conv_rows) || length(conv_rows) != length(stoch_rows)) && continue
    penetrations = [row.pen for row in conv_rows]
    break_5pct = rel_break(penetrations, [row.cost for row in conv_rows], [row.cost for row in stoch_rows]; rel = BREAK_REL)
    conv_argmin = 100 * penetrations[argmin([row.cost for row in conv_rows])]
    push!(get!(breaks_by_case, label, Tuple{Float64,Float64}[]), (break_5pct, conv_argmin))
    println(breaks_csv, join((seed, label, break_5pct, conv_argmin), ","))
end
close(breaks_csv)

# ------------------------------------------------------------------ summary

println("\n\n================ SUMMARY (seeds: ", join(SEEDS, ", "), ")")

println("\n1. Breaking points across seeds (%): ConvD 5% above StochD | ConvD minimum")
for (label, _, _, _, paper_break) in cases
    per_seed = get(breaks_by_case, label, Tuple{Float64,Float64}[])
    isempty(per_seed) && continue
    breaks_5pct = first.(per_seed); argmins = last.(per_seed)
    @printf("  %-26s %5.1f [%5.1f, %5.1f]  |  %5.1f [%5.1f, %5.1f]   paper ~%d\n",
            label, mean(breaks_5pct), minimum(breaks_5pct), maximum(breaks_5pct),
            mean(argmins), minimum(argmins), maximum(argmins), paper_break)
end

println("\n   Table 7, StochD across seeds: mean [min, max]           paper")
paper_table7 = Dict(1 => (45.6, 0.81), 6 => (48.4, 0.71), 11 => (99.7, 0.71), 12 => (64.9, 0.75))
for unit in (1, 6, 11, 12)
    expected = [table7_by_seed[seed].expected[unit] for seed in SEEDS]
    loss_prob = [table7_by_seed[seed].ploss[unit] for seed in SEEDS]
    @printf("  unit %2d  E[profit] %6.1f [%6.1f, %6.1f]   P(loss) %.2f [%.2f, %.2f]   %6.1f  %.2f\n",
            unit, mean(expected), minimum(expected), maximum(expected), mean(loss_prob), minimum(loss_prob),
            maximum(loss_prob), paper_table7[unit][1], paper_table7[unit][2])
end

println("\n2. Price consistency, lambda_D - E[lambda_B] over all points (\$/MWh)")
for model_name in ("ConvD", "StochD", "ImpD")
    model_rows = filter(row -> row.model == model_name, rows)
    isempty(model_rows) && continue
    gap_means = [row.gap_mean for row in model_rows]
    @printf("  %-6s  load-weighted gap: mean %8.3f, range [%8.3f, %8.3f]   max |gap| at a bus %8.3f   points with |gap| > 0.01: %d of %d\n",
            model_name, mean(gap_means), minimum(gap_means), maximum(gap_means),
            maximum(row.gap_maxabs for row in model_rows),
            count(row -> row.gap_maxabs > 0.01, model_rows), length(model_rows))
end

println("\n3. Cost recovery per scenario")
for model_name in ("ConvD", "StochD", "ImpD")
    model_rows = filter(row -> row.model == model_name, rows)
    isempty(model_rows) && continue
    @printf("  %-6s  flexible units: worst profit %9.2f, max P(loss) %.2f, points with a loss %d of %d   |   wind: max P(loss) %.2f\n",
            model_name, minimum(row.flex_min for row in model_rows), maximum(row.flex_ploss for row in model_rows),
            count(row -> row.flex_min < -LOSS_TOL, model_rows), length(model_rows),
            maximum(row.wind_ploss for row in model_rows))
end

if !isempty(failures)
    println("\nFAILED POINTS:")
    foreach(message -> println("  ", message), failures)
end
println("\nWrote robustness_points$(SUFFIX).csv, robustness_breakpoints$(SUFFIX).csv, robustness_table7$(SUFFIX).csv")
