#=
Settlement of the conventional market with virtual bidding at its price-consistent point,
for the two cases without congestion: the q of results/virtual_summary_<case>.csv is
cleared, balanced and settled exactly as ConvD and ImpD are (energy-only, Section 2.4 of
Morales et al. 2014), with the prices the solver returns.

  cost recovery     worst profit of a flexible unit in any scenario, and the largest
                    probability of a loss: the auction is the merit-order one, so the
                    guarantee of ConvD and ImpD should carry over
  revenue adequacy  the operator's surplus day-ahead and in every scenario
  arbitrager        expected profit of the virtual position q - forecast,
                    (q - forecast) * (λD - E[λB]): zero when the solver's duals are the
                    consistent ones, and in any case bounded by the gap interval

The consistent q is a kink of the price curves, so the solver's duals there are one valid
choice and its gap need not be the zero that the interval of virtual_bidding.jl contains.

Run: julia virtual_settlement.jl        (writes results/virtual_settlement.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))

const LOSS_TOL = 0.01

out = open(results_path("virtual_settlement.csv"), "w")
println(out, "case,penetration,q,cost,flex_min_profit,flex_max_ploss,wind_plus_virtual_expected_profit,dayahead_surplus,balancing_surplus_min,",
        "solver_gap,virtual_position,arbitrager_expected_profit")
@printf("%-16s %5s %7s %8s | %9s %6s | %9s %9s | %8s %8s %9s\n", "case", "pen", "q", "cost", "flex min", "P(loss)",
        "DA surpl.", "min bal.", "gap", "position", "arb. E[π]")
for case in CASES
    case.congested && continue
    for row in read_csv(results_path("virtual_summary_$(case.file).csv"))
        penetration, q = num(row["penetration"]), num(row["vb_q_lo"])
        sys = load_case(case, penetration)
        clearing = clear_dayahead(sys, split_caps(sys, q))
        result = make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
        profit = profits(sys, result)
        flexible = findall(>(0), sys.Rup)
        stats = profit_stats(profit.gen[flexible, :], sys.prob; tol = LOSS_TOL)
        # operator's surplus, as in scripts/revenue_adequacy.jl
        node_of_block = [block.node for block in sys.blocks]
        node_of_farm = [farm.node for farm in sys.wind]
        dayahead = sum(result.λD .* sys.demand) - sum(result.λD[node_of_block] .* result.p) - sum(result.λD[node_of_farm] .* result.pw)
        balancing = [-sum(result.λB[:, s] .* result.shed[:, s]) - sum(result.λB[node_of_block, s] .* result.rblk[:, s]) -
                     sum(result.λB[node_of_farm, s] .* (sys.W[:, s] .- result.pw .- result.spill[:, s])) for s in 1:nscen(sys)]
        w = sys.demand ./ sum(sys.demand)
        gap = sum(w .* (result.λD .- result.λB * sys.prob))
        position = sum(result.pw) - sum(forecast(sys))
        @printf("%-16s %5.3f %7.1f %8.1f | %9.2f %6.2f | %9.2e %9.2e | %8.3f %8.1f %9.1f\n", case.file, penetration,
                sum(result.pw), result.total, minimum(profit.gen[flexible, :]), maximum(stats.ploss), dayahead,
                minimum(balancing), gap, position, position * gap)
        println(out, join((case.label, penetration, sum(result.pw), result.total, minimum(profit.gen[flexible, :]),
                           maximum(stats.ploss), sum(profit.wind * sys.prob), dayahead, minimum(balancing), gap,
                           position, position * gap), ","))
    end
end
close(out)
println("Wrote virtual_settlement.csv")
