#=
The four designs on the single-hour RTS-GMLC case (73 buses, three areas, 46 merged units
with 126 offer blocks, 120 lines, four wind farms with scenarios from a year of real
forecasts and outcomes; see scripts/build_rts_gmlc.jl), and a test of whether the methods
of the 24-bus study scale to it.

At every penetration:
  ConvD, StochD   as on the 24-bus case
  q sweep         the curve cost(q) with the wind split in proportion to the forecasts, the
                  interval of the load-weighted price gap at every q, the minimum of the
                  cost refined to Q_REFINE MW and every sign change of the gap bisected:
                  ImpD on that line of caps, and the market with virtual bidding (VB).
                  If no day-ahead line is at its limit on the sweep, only q matters and the
                  minimum of the curve is ImpD.
  cap search      a pattern search over the four caps from the sweep minimum (steps of
                  CAP_STEP down to 1 MW along each cap): a better ImpD when day-ahead
                  congestion makes the split matter. A local search, so an upper bound.
  ImpD MILP       the bilevel MILP over the four caps (SOS1), started from the best caps
                  found, with a time limit: incumbent, best bound and gap. At the
                  penetrations of COLD_PENS also without a start, and big-M with
                  IntegralityFocus with a start, to see what the formulation does unaided.
  out of sample   every day-ahead dispatch evaluated on all the real hours the 100
                  scenarios were reduced from (data/rts_gmlc/wind_hours.csv)
The tie-breaking analysis on this case is scripts/gmlc_ties.jl, run after this script.

Run: julia run_gmlc.jl              (writes results/gmlc_*.csv; a few hours)
     julia run_gmlc.jl load=0.9     demand at 0.9 of the annual peak instead of 0.6, a tight
                                    system; the files get the suffix _load90
     julia run_gmlc.jl quick        (one penetration, short time limits)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc.jl"))
using Statistics, Logging

const QUICK = "quick" in ARGS
const PENS = QUICK ? [0.30] : collect(0.10:0.05:0.45)
const COLD_PENS = QUICK ? [0.30] : [0.20, 0.35]
const Q_STEP = 20.0
const Q_REFINE = 1.0
const MILP_TIME = QUICK ? 120.0 : 900.0
const COLD_TIME = QUICK ? 60.0 : 300.0
const CAP_STEP = 40.0
const LOAD_FACTOR = let chosen = filter(arg -> startswith(arg, "load="), ARGS)
    isempty(chosen) ? 0.6 : parse(Float64, split(chosen[1], "=")[2])
end
const SUFFIX = (LOAD_FACTOR == 0.6 ? "" : @sprintf("_load%02d", round(Int, 100LOAD_FACTOR))) *
               (QUICK ? "_quick" : "")                 # quick runs never overwrite the full files
gurobi_log!(results_path("gurobi_run_gmlc$(SUFFIX).txt"))
gmlc_file(name) = open(results_path("gmlc_$(name)$(SUFFIX).csv"), "w")

"Pattern search of the expected cost over the caps, each kept in [0, installed]."
function cap_search(pool::MarketPool, start::AbstractVector{<:Real})
    sys = pool.sys
    installed = wind_caps(sys)
    cost(caps) = market_point(pool, caps; gap = false).total
    caps = clamp.(start, 0.0, installed)
    value = cost(caps)
    step = CAP_STEP
    evaluations = 1
    while step >= 1.0
        improved = false
        for j in eachindex(caps), direction in (1.0, -1.0)
            candidate = copy(caps)
            candidate[j] = clamp(candidate[j] + direction * step, 0.0, installed[j])
            candidate == caps && continue
            candidate_value = cost(candidate)
            evaluations += 1
            if candidate_value < value - 1e-6
                caps, value, improved = candidate, candidate_value, true
            end
        end
        improved || (step /= 2)
    end
    return caps, value, evaluations
end

"Conventional auction at the given caps, balanced: the common result record."
function auction(sys::System, caps::AbstractVector{<:Real})
    clearing = clear_dayahead(sys, caps)
    return make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
end

"Run the bilevel MILP; returns incumbent (re-cleared true cost), bound, status and seconds, NaN where there is none."
function try_milp(sys::System; kw...)
    seconds = @elapsed outcome = try
        with_logger(SimpleLogger(devnull)) do
            impd_milp(sys; kw...)
        end
    catch err
        sprint(showerror, err)
    end
    outcome isa AbstractString && return (; cost = NaN, obj = NaN, bound = NaN, gap = NaN, status = "no feasible point", caps = fill(NaN, length(sys.wind)), seconds, note = outcome)
    caps = clamp.(outcome.pw, 0.0, wind_caps(sys))
    result = auction(sys, caps)
    return (; cost = result.total, obj = outcome.obj, bound = outcome.bound, gap = (outcome.obj - outcome.bound) / abs(outcome.obj),
            status = string(outcome.status), caps, seconds, note = @sprintf("MILP minus re-clear %.3f", outcome.obj - result.offer_total))
end

summary = gmlc_file("summary")
println(summary, "penetration,demand,forecast,installed,stochd,convd,sweep_min,sweep_min_q,search_cost,search_caps,search_evaluations,vb_cost,vb_q,n_consistent_sets,",
        "convd_gap_lo,convd_gap_hi,sweep_min_gap_lo,sweep_min_gap_hi,da_congested_points,vb_rt_congested_prob,",
        "milp_cost,milp_obj,milp_bound,milp_gap,milp_status,milp_seconds,milp_caps,",
        "stochd_seconds,convd_seconds,sweep_seconds")
sweep = gmlc_file("sweep")
println(sweep, "penetration,q,q_cleared,total,dacost,reg,lost,gap_lo,gap_hi,min_abs_gap,da_congested,rt_congested_prob,shed_prob")
formulations = gmlc_file("formulations")
println(formulations, "penetration,formulation,start,time_limit,status,incumbent_cost,objective,bound,gap,seconds,caps,note")
oos = gmlc_file("out_of_sample")
println(oos, "penetration,design,in_sample,out_of_sample,standard_error,shed_probability,minus_sweep_min,minus_sweep_min_se,n_hours")
solutions = gmlc_file("dispatch")
println(solutions, "penetration,design,block,unit,bus_index,size_MW,cost_USD_per_MWh,dispatch_MW")
wind_out = gmlc_file("wind")
println(wind_out, "penetration,design,farm,bus_index,capacity_MW,forecast_MW,cleared_MW")

for penetration in PENS
    println("\n================ RTS-GMLC, penetration $(penetration)")
    sys = load_gmlc(; penetration, load_factor = LOAD_FACTOR)
    q_forecast = sum(forecast(sys))
    log_note("== RTS-GMLC, penetration $penetration")
    convd_seconds = @elapsed conv = convd(sys)
    stochd_seconds = @elapsed stoch = stochd(sys)
    @printf("  demand %.0f MW, forecast %.0f MW, installed %.0f MW | ConvD %.1f (%.1f s) | StochD %.1f (%.1f s)\n",
            sum(sys.demand), q_forecast, sum(wind_caps(sys)), conv.total, convd_seconds, stoch.total, stochd_seconds)

    # ---- the curve cost(q)
    sweep_seconds = @elapsed begin
        pool = MarketPool(sys)
        cache = Dict{Float64, NamedTuple}()
        point_at(q) = get!(() -> market_point(pool, split_caps(sys, q)), cache, Float64(q))
        must_take = sum(block.size for block in sys.blocks if block.price < 0; init = 0.0)
        q_top = min(sum(sys.demand) - must_take, 1.25 * q_forecast)
        qs = collect(0.0:Q_STEP:q_top)
        points = point_at.(qs)
        best = argmin(point.total for point in points)
        fine = collect(max(qs[best] - Q_STEP, 0.0):Q_REFINE:min(qs[best] + Q_STEP, q_top))
        fine_cost = [market_point(pool, split_caps(sys, q); gap = false).total for q in fine]
        q_best = fine[argmin(fine_cost)]
        best_point, convd_point = point_at(q_best), point_at(q_forecast)
        sets = consistent_sets(point_at, qs, gap_sign.(points))
    end
    vb_q = isempty(sets) ? NaN : sets[argmin([point_at(set.q_lo).total for set in sets])].q_lo
    vb_point = isnan(vb_q) ? nothing : point_at(vb_q)
    n_da_congested = count(point -> point.da_congested, points)
    for q in sort(collect(keys(cache)))
        pt = cache[q]
        println(sweep, join((penetration, q, pt.q, pt.total, pt.dacost, pt.reg, pt.lost, pt.gap_lo, pt.gap_hi, min_abs_gap(pt),
                             pt.da_congested, pt.rt_congested_prob, pt.shed_prob), ","))
    end
    flush(sweep)
    @printf("  sweep (%.0f s, %d points): minimum %.1f at q = %.0f | VB %s at q = %s (%d consistent sets) | day-ahead congestion at %d of %d grid points\n",
            sweep_seconds, length(cache), best_point.total, best_point.q, vb_point === nothing ? "none" : @sprintf("%.1f", vb_point.total),
            isnan(vb_q) ? "-" : @sprintf("%.1f", vb_q), length(sets), n_da_congested, length(points))
    @printf("  gap range: ConvD [%.2f, %.2f], sweep minimum [%.2f, %.2f]\n", convd_point.gap_lo, convd_point.gap_hi, best_point.gap_lo, best_point.gap_hi)
    abs(convd_point.total - conv.total) > 0.5 && @warn "ConvD on the curve differs from convd()" convd_point.total conv.total

    # ---- ImpD over the four caps: local search, then the bilevel MILP started from it
    line_caps = split_caps(sys, q_best)
    search_seconds = @elapsed best_caps, search_cost, search_evaluations = cap_search(pool, line_caps)
    @printf("  cap search (%.0f s, %d evaluations): %.1f at caps %s (on the line: %.1f at %s)\n", search_seconds, search_evaluations,
            search_cost, join(round.(best_caps; digits = 0), "/"), best_point.total, join(round.(line_caps; digits = 0), "/"))
    log_note("ImpD MILP, SOS1, started from the best caps found")
    milp = try_milp(sys; start_caps = best_caps, time_limit = MILP_TIME)
    println(formulations, join((penetration, "SOS1", "cap search", MILP_TIME, milp.status, milp.cost, milp.obj, milp.bound, milp.gap,
                                milp.seconds, join(round.(milp.caps; digits = 1), "/"), milp.note), ","))
    @printf("  ImpD MILP, SOS1, warm start: %s after %.0f s, incumbent %.1f, bound %.1f, gap %.2f%%, caps %s\n", milp.status, milp.seconds,
            milp.cost, milp.bound, 100milp.gap, join(round.(milp.caps; digits = 0), "/"))
    if penetration in COLD_PENS
        for (compl, name, params, start) in ((:sos1, "SOS1", Dict{String, Any}(), nothing),
                                             (:bigM, "big-M + IntegralityFocus", Dict{String, Any}("IntegralityFocus" => 1), nothing),
                                             (:bigM, "big-M + IntegralityFocus", Dict{String, Any}("IntegralityFocus" => 1), best_caps))
            log_note("ImpD MILP, $name, $(start === nothing ? "no start" : "started from the best caps found")")
            run = try_milp(sys; compl, params, start_caps = start, time_limit = COLD_TIME)
            println(formulations, join((penetration, name, start === nothing ? "none" : "cap search", COLD_TIME, run.status, run.cost, run.obj,
                                        run.bound, run.gap, run.seconds, join(round.(run.caps; digits = 1), "/"), run.note), ","))
            @printf("  ImpD MILP, %s, %s: %s after %.0f s, incumbent %.1f, bound %.1f\n", name, start === nothing ? "no start" : "warm start",
                    run.status, run.seconds, run.cost, run.bound)
        end
    end
    flush(formulations)

    # ---- out of sample: all the real hours behind the scenarios
    hours = load_gmlc(; penetration, load_factor = LOAD_FACTOR, scenario_file = joinpath(GMLC_DIR, "wind_hours.csv"), equiprobable = true,
                      capacity_factor = gmlc_capacity_factor(sys))
    designs = [("StochD", stoch.p, stoch.pw), ("ConvD", conv.p, conv.pw)]
    line_clearing = clear_dayahead(sys, line_caps)
    push!(designs, ("ImpD (sweep minimum)", line_clearing.p, line_clearing.pw))
    if search_cost < best_point.total - 0.5
        search_clearing = clear_dayahead(sys, best_caps)
        push!(designs, ("ImpD (cap search)", search_clearing.p, search_clearing.pw))
    end
    if vb_point !== nothing
        vb_clearing = clear_dayahead(sys, split_caps(sys, vb_q))
        push!(designs, ("VB", vb_clearing.p, vb_clearing.pw))
    end
    if !isnan(milp.cost) && milp.cost < search_cost - 0.5
        milp_clearing = clear_dayahead(sys, milp.caps)
        push!(designs, ("ImpD (MILP incumbent)", milp_clearing.p, milp_clearing.pw))
    end
    out_costs = Dict(name => scenario_costs(hours, dispatch) for (name, dispatch, _) in designs)
    for (name, dispatch, wind_cleared) in designs
        in_sample = sum(sys.prob .* scenario_costs(sys, dispatch)[1])
        costs, shed = out_costs[name]
        difference = costs .- out_costs["ImpD (sweep minimum)"][1]
        println(oos, join((penetration, name, in_sample, mean(costs), std(costs) / sqrt(length(costs)), mean(shed), mean(difference),
                           std(difference) / sqrt(length(costs)), length(costs)), ","))
        @printf("  %-22s in sample %9.1f | on the %d real hours %9.1f ± %.1f, load shed in %.1f%% of them\n", name, in_sample,
                length(costs), mean(costs), std(costs) / sqrt(length(costs)), 100mean(shed))
        for (k, block) in enumerate(sys.blocks)
            println(solutions, join((penetration, name, k, block.gen, block.node, block.size, block.cost, dispatch[k]), ","))
        end
        for (j, farm) in enumerate(sys.wind)
            println(wind_out, join((penetration, name, j, farm.node, farm.cap, forecast(sys)[j], wind_cleared[j]), ","))
        end
    end
    flush(oos); flush(solutions); flush(wind_out)

    println(summary, join((penetration, sum(sys.demand), q_forecast, sum(wind_caps(sys)), stoch.total, conv.total, best_point.total,
                           best_point.q, search_cost, join(round.(best_caps; digits = 1), "/"), search_evaluations, vb_point === nothing ? NaN : vb_point.total, vb_q, length(sets), convd_point.gap_lo,
                           convd_point.gap_hi, best_point.gap_lo, best_point.gap_hi, n_da_congested,
                           vb_point === nothing ? NaN : vb_point.rt_congested_prob, milp.cost, milp.obj, milp.bound, milp.gap,
                           milp.status, milp.seconds, join(round.(milp.caps; digits = 1), "/"), stochd_seconds, convd_seconds, sweep_seconds), ","))
    flush(summary)
end
foreach(close, (summary, sweep, formulations, oos, solutions, wind_out))
println("\nWrote results/gmlc_*$(SUFFIX).csv")
