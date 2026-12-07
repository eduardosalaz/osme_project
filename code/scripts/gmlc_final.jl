#=
The final solutions of the RTS-GMLC case, stored in full. Run after run_gmlc.jl and
gmlc_milp_long.jl.

For every penetration and design the auction is cleared and balanced again and written
out: ConvD (caps at the forecast), StochD, VB (the price-consistent q of
results/gmlc_summary<suffix>.csv on the line of proportional caps) and ImpD at the best
caps known, i.e. the cheapest of the cap search, the 900 s MILP of run_gmlc.jl and the
longer MILP of gmlc_milp_long.jl, with the status of the MILP that produced or proved it.
The caps in those files are rounded (to 0.1 or 0.01 MW) and the optimum sits at a kink of
the cost, so the best candidate is polished by a coordinate search in steps down to
0.005 MW before it is stored; the polished caps are written with full precision.

Written to results/solutions_gmlc<suffix>/:
  costs.csv               expected cost and its parts in sample, the cost on the 620 real
                          hours with its standard error and shedding probability, wind
                          cleared per farm, and for ImpD the source and proof status
  dayahead_dispatch.csv   per offer block
  dayahead_prices.csv     per bus
  balancing_scenarios.csv per scenario: probability, wind per farm, regulation cost, lost
                          load cost, load shed, wind spilled
  balancing_regulation.csv  net regulation per unit and scenario (non-zero only)
  balancing_prices.csv    per bus and scenario
  out_of_sample_hours.csv the cost of every design in each of the 620 real hours
Prices are the duals the solver returns: one valid choice where they are not unique.

Run: julia gmlc_final.jl            (demand 0.6 of peak)
     julia gmlc_final.jl load=0.9   (the tight variant)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc.jl"))
using Statistics

const LOAD_FACTOR = let chosen = filter(arg -> startswith(arg, "load="), ARGS)
    isempty(chosen) ? 0.6 : parse(Float64, split(chosen[1], "=")[2])
end
const SUFFIX = LOAD_FACTOR == 0.6 ? "" : @sprintf("_load%02d", round(Int, 100LOAD_FACTOR))
const OUT_DIR = joinpath(RESULTS_DIR, "solutions_gmlc$(SUFFIX)")
mkpath(OUT_DIR)
gurobi_log!(results_path("gurobi_gmlc_final$(SUFFIX).txt"))
file(name) = open(joinpath(OUT_DIR, name), "w")
caps_of(text) = parse.(Float64, split(text, "/"))

"Coordinate search of the expected cost from `start`, steps from 0.2 down to 0.005 MW."
function polish_caps(pool::MarketPool, start::AbstractVector{<:Real})
    installed = wind_caps(pool.sys)
    cost(caps) = market_point(pool, caps; gap = false).total
    caps = clamp.(start, 0.0, installed)
    value = cost(caps)
    step = 0.2
    while step >= 0.005
        improved = false
        for j in eachindex(caps), direction in (1.0, -1.0)
            candidate = copy(caps)
            candidate[j] = clamp(candidate[j] + direction * step, 0.0, installed[j])
            candidate == caps && continue
            candidate_value = cost(candidate)
            if candidate_value < value - 1e-7
                caps, value, improved = candidate, candidate_value, true
            end
        end
        improved || (step /= 2)
    end
    return caps
end

"Conventional auction at the given caps, balanced: the common result record."
function auction(sys::System, caps::AbstractVector{<:Real})
    clearing = clear_dayahead(sys, caps)
    return make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
end

long_runs = isfile(results_path("gmlc_milp_long$(SUFFIX).csv")) ?
            Dict(num(row["penetration"]) => row for row in read_csv(results_path("gmlc_milp_long$(SUFFIX).csv"))) : Dict{Float64, Any}()

costs = file("costs.csv")
println(costs, "penetration,design,total,dayahead,regulation,lost_load,out_of_sample,out_of_sample_se,shed_probability_out,",
        "wind_cleared,source,milp_status,milp_bound,caps")
dispatch = file("dayahead_dispatch.csv"); println(dispatch, "penetration,design,block,unit,bus_index,size_MW,cost_USD_per_MWh,dispatch_MW")
dayahead_prices = file("dayahead_prices.csv"); println(dayahead_prices, "penetration,design,bus_index,lambdaD")
scenarios = file("balancing_scenarios.csv")
println(scenarios, "penetration,design,scenario,prob,wind_MW,regulation_cost,lost_load_cost,shed_MW,spill_MW")
regulation = file("balancing_regulation.csv"); println(regulation, "penetration,design,scenario,unit,net_regulation_MW")
balancing_prices = file("balancing_prices.csv"); println(balancing_prices, "penetration,design,scenario,bus_index,lambdaB")
hours_out = file("out_of_sample_hours.csv"); println(hours_out, "penetration,design,hour_index,cost")

@printf("%5s | %-7s %10s %22s | %s\n", "pen", "design", "in sample", "620 real hours", "ImpD source")
for row in read_csv(results_path("gmlc_summary$(SUFFIX).csv"))
    penetration = num(row["penetration"])
    sys = load_gmlc(; penetration, load_factor = LOAD_FACTOR)
    hours = load_gmlc(; penetration, load_factor = LOAD_FACTOR, scenario_file = joinpath(GMLC_DIR, "wind_hours.csv"),
                      equiprobable = true, capacity_factor = gmlc_capacity_factor(sys))
    # ImpD: the cheapest caps known, re-evaluated here (the caps in the CSV files are rounded)
    candidates = [("cap search", caps_of(row["search_caps"]), "", NaN)]
    all(isfinite, caps_of(row["milp_caps"])) &&
        push!(candidates, ("MILP with a 900 s limit", caps_of(row["milp_caps"]), row["milp_status"], num(row["milp_bound"])))
    if haskey(long_runs, penetration)
        long = long_runs[penetration]
        push!(candidates, ("MILP with a $(round(Int, num(long["time_limit"]))) s limit", caps_of(long["caps"]), long["status"], num(long["bound"])))
    end
    candidates = [(name, clamp.(caps, 0.0, wind_caps(sys)), status, bound) for (name, caps, status, bound) in candidates]
    results = [auction(sys, caps) for (_, caps, _, _) in candidates]
    best = argmin([result.total for result in results])
    impd_caps = polish_caps(MarketPool(sys), candidates[best][2])
    impd_result = auction(sys, impd_caps)
    impd_result.total <= results[best].total + 1e-6 || ((impd_caps, impd_result) = (candidates[best][2], results[best]))
    # a proof of optimality by any MILP run holds for the best caps
    proven = any(status == "OPTIMAL" for (_, _, status, _) in candidates)
    bounds = [bound for (_, _, _, bound) in candidates if isfinite(bound)]
    designs = [("ConvD", convd(sys), "", "", NaN),
               ("StochD", stochd(sys), "", "", NaN),
               ("VB", auction(sys, split_caps(sys, num(row["vb_q"]))), "", "", NaN),
               ("ImpD", impd_result, candidates[best][1], proven ? "OPTIMAL" : "TIME_LIMIT", isempty(bounds) ? NaN : maximum(bounds))]
    for (name, result, source, status, bound) in designs
        out_costs, out_shed = scenario_costs(hours, result.p)
        println(costs, join((penetration, name, result.total, result.dacost, result.reg, result.lost, mean(out_costs),
                             std(out_costs) / sqrt(length(out_costs)), mean(out_shed), join(round.(result.pw; digits = 2), "/"),
                             source, status, bound, name == "ImpD" ? join(impd_caps, "/") : ""), ","))
        @printf("%5.3f | %-7s %10.1f %10.1f ± %-8.1f | %s %s\n", penetration, name, result.total, mean(out_costs),
                std(out_costs) / sqrt(length(out_costs)), source, status)
        for (k, block) in enumerate(sys.blocks)
            println(dispatch, join((penetration, name, k, block.gen, block.node, block.size, block.cost, result.p[k]), ","))
        end
        for n in 1:sys.nnodes
            println(dayahead_prices, join((penetration, name, n, result.λD[n]), ","))
        end
        for scen in 1:nscen(sys)
            regulation_cost = sum(sys.blocks[k].up * max(result.rblk[k, scen], 0.0) + sys.blocks[k].dn * min(result.rblk[k, scen], 0.0)
                                  for k in eachindex(sys.blocks))
            println(scenarios, join((penetration, name, scen, sys.prob[scen], join(round.(sys.W[:, scen]; digits = 2), "/"), regulation_cost,
                                     sys.voll * sum(result.shed[:, scen]), sum(result.shed[:, scen]), sum(result.spill[:, scen])), ","))
            for g in 1:ngen(sys)
                abs(result.netreg[g, scen]) > 1e-9 && println(regulation, join((penetration, name, scen, g, result.netreg[g, scen]), ","))
            end
            for n in 1:sys.nnodes
                println(balancing_prices, join((penetration, name, scen, n, result.λB[n, scen]), ","))
            end
        end
        for (h, cost) in enumerate(out_costs)
            println(hours_out, join((penetration, name, h, cost), ","))
        end
    end
    foreach(flush, (costs, dispatch, dayahead_prices, scenarios, regulation, balancing_prices, hours_out))
end
foreach(close, (costs, dispatch, dayahead_prices, scenarios, regulation, balancing_prices, hours_out))
println("Wrote ", OUT_DIR)
