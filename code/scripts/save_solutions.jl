#=
Stores the solutions behind the reported numbers, which the experiment scripts only
summarise: for every point of the three sweeps (base seed) and every design, the
day-ahead dispatch per block, the wind cleared, the day-ahead prices per bus, and per
scenario the balancing cost, load shed, spillage, net regulation per unit and balancing
prices per bus.

Designs: ConvD, StochD, ImpD (re-cleared at the wind the MILP cleared, from
results/results_rts24.csv, so no MILP is solved here) and, in the two cases without
congestion, VB, the conventional market with virtual bidding at its price-consistent q
(results/virtual_summary_<case>.csv). In the congested case "VBgrid" is the grid point of
smallest load-weighted gap of the restricted two-cap version.

Also stored, for the sweep without tie-breaking offsets: the best, pro-rata and worst
tied dispatch at the optimistic ImpD cap (results/pessimistic_rules_<case>.csv), per block.

Prices are the duals the solver returns: one valid choice where they are not unique.

Run: julia save_solutions.jl        (writes results/solutions/*.csv, about 5 minutes)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))
include(joinpath(@__DIR__, "..", "src", "ties_exact.jl"))

const SOLUTIONS_DIR = joinpath(RESULTS_DIR, "solutions")
mkpath(SOLUTIONS_DIR)
solution_file(name) = open(joinpath(SOLUTIONS_DIR, name), "w")

"Conventional auction at the given caps, balanced: the common result record."
function auction(sys::System, caps::AbstractVector{<:Real})
    clearing = clear_dayahead(sys, caps)
    return make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
end

reference = Dict((row["case"], num(row["penetration"])) => row for row in read_csv(results_path("results_rts24.csv")))

costs = solution_file("costs.csv")
println(costs, "case,penetration,design,total,dayahead,regulation,lost_load,wind_bus5,wind_bus7")
dispatch = solution_file("dayahead_dispatch.csv")
println(dispatch, "case,penetration,design,block,unit,bus,size_MW,cost_USD_per_MWh,dispatch_MW")
dayahead_prices = solution_file("dayahead_prices.csv")
println(dayahead_prices, "case,penetration,design,bus,lambdaD")
scenarios = solution_file("balancing_scenarios.csv")
println(scenarios, "case,penetration,design,scenario,prob,wind_bus5,wind_bus7,regulation_cost,lost_load_cost,shed_MW,spill_MW")
regulation = solution_file("balancing_regulation.csv")
println(regulation, "case,penetration,design,scenario,unit,net_regulation_MW")
balancing_prices = solution_file("balancing_prices.csv")
println(balancing_prices, "case,penetration,design,scenario,bus,lambdaB")

function store(sys::System, label, penetration, design, result)
    println(costs, join((label, penetration, design, result.total, result.dacost, result.reg, result.lost, result.pw...), ","))
    for (k, block) in enumerate(sys.blocks)
        println(dispatch, join((label, penetration, design, k, block.gen, block.node, block.size, block.cost, result.p[k]), ","))
    end
    for n in 1:sys.nnodes
        println(dayahead_prices, join((label, penetration, design, n, result.λD[n]), ","))
    end
    for scen in 1:nscen(sys)
        regulation_cost = sum(sys.blocks[k].up * max(result.rblk[k, scen], 0.0) + sys.blocks[k].dn * min(result.rblk[k, scen], 0.0)
                              for k in eachindex(sys.blocks))
        println(scenarios, join((label, penetration, design, scen, sys.prob[scen], sys.W[:, scen]..., regulation_cost,
                                 sys.voll * sum(result.shed[:, scen]), sum(result.shed[:, scen]), sum(result.spill[:, scen])), ","))
        for g in 1:ngen(sys)
            abs(result.netreg[g, scen]) > 1e-9 &&
                println(regulation, join((label, penetration, design, scen, g, result.netreg[g, scen]), ","))
        end
        for n in 1:sys.nnodes
            println(balancing_prices, join((label, penetration, design, scen, n, result.λB[n, scen]), ","))
        end
    end
end

for case in CASES
    virtual = Dict(num(row["penetration"]) => row for row in read_csv(results_path("virtual_summary_$(case.file).csv")))
    for penetration in case.pens
        sys = load_case(case, penetration)
        ref = reference[(case.label, penetration)]
        log_note("== $(case.label), penetration $penetration, stored solutions")
        store(sys, case.label, penetration, "ConvD", convd(sys))
        store(sys, case.label, penetration, "StochD", stochd(sys))
        impd_result = auction(sys, [num(ref["impd_wind_bus5"]), num(ref["impd_wind_bus7"])])
        abs(impd_result.total - num(ref["impd"])) > 1e-3 && @warn "ImpD re-cleared differs from results_rts24.csv" case.label penetration
        store(sys, case.label, penetration, "ImpD", impd_result)
        row = virtual[penetration]
        if case.congested
            store(sys, case.label, penetration, "VBgrid", auction(sys, [num(row["mingap_cap5"]), num(row["mingap_cap7"])]))
        else
            store(sys, case.label, penetration, "VB", auction(sys, split_caps(sys, num(row["vb_q_lo"]))))
        end
        @printf("%-26s %5.3f stored\n", case.label, penetration)
    end
end
foreach(close, (costs, dispatch, dayahead_prices, scenarios, regulation, balancing_prices))

# tied dispatches at the optimistic cap, no offsets
tied = solution_file("tied_dispatch.csv")
println(tied, "case,penetration,rule,expected_cost,block,unit,bus,size_MW,dispatch_MW")
for case in CASES, row in read_csv(results_path("pessimistic_rules_$(case.file).csv"))
    penetration = num(row["penetration"])
    sys = load_case(case, penetration; tiebreak = false)
    pool = MarketPool(sys)
    cap = [num(row["cap_opt5"]), num(row["cap_opt7"])]
    face = face_bounds(sys, cap)
    rules = (("best", optimistic_inner(sys, cap).p),
             ("pro rata", prorata_dispatch(sys, cap, face).p),
             ("worst", pessimistic_exact(sys, cap; face, balancing_cost = p -> expected_balancing(pool, p)).p))
    for (rule, p) in rules
        expected_cost = sum(block.cost * p[k] for (k, block) in enumerate(sys.blocks)) + expected_balancing(pool, p)
        for (k, block) in enumerate(sys.blocks)
            block.gen in (8, 9, 10) && continue          # must-take units: always full
            println(tied, join((case.label, penetration, rule, expected_cost, k, block.gen, block.node, block.size, p[k]), ","))
        end
    end
end
close(tied)
println("Wrote ", SOLUTIONS_DIR)
