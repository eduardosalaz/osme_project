#=
Table 7 of Morales et al. (2014), the dual-choice test: the range of each unit's expected
profit over ALL valid prices at our ConvD and ImpD dispatches (38%, rho = 0.35, base seed).

The balancing LPs are degenerate wherever a unit sits at a regulation limit, so the
balancing prices, and with them the profits of Table 7, are one choice among many. With
the primal fixed at the solver's, each unit's expected profit is linear in the prices and
its range over the dual sets is exact (src/dualrange.jl). If the paper's ImpD profit of a
unit lies outside the range at our cap, the choice of duals cannot explain the gap and
the paper's MILP must have returned a different cap (or dispatch).

Run: julia table7_profit_bounds.jl     (writes results/table7_profit_bounds.csv)

Result (2026-10-29, results/table7_profit_bounds.log): every range is a single point. In all 100
scenarios, at the nodes of all 12 flexible units, under ConvD and ImpD, the balancing price is
unique (some unit is strictly inside its regulation limits and pins it), and so is the day-ahead
price. The profits of Table 7 are not a dual choice at this point; the paper's 170.2 for unit 1
is unreachable from our cap. Validated on the two-bus example, where the method returns [40, 200]
for the low-scenario price and [40, 1320] for G1's ImpD profit.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "dualrange.jl"))

sys::System = load_case(CASES[1], 0.38)      # rho = 0.35, base seed
units = [1, 6, 11, 12]
paper = Dict("ConvD" => [379.8, 359.7, 724.9, 389.1], "ImpD" => [170.2, 263.7, 531.6, 178.7])
nodes = unique(node_of(sys, g) for g in 1:ngen(sys))

out_csv = open(results_path("table7_profit_bounds.csv"), "w")
println(out_csv, "model,unit,node,output,solver,lo_balancing_only,hi_balancing_only,lo_all,hi_all,paper,paper_inside_all,lambdaD_solver,lambdaD_lo,lambdaD_hi")

for (name, solve_model, cap_of) in (("ConvD", convd, result -> forecast(sys)), ("ImpD", impd, result -> result.pmax))
    log_note("== $name, Table 7 point (38%, rho = 0.35), profit ranges over valid duals")
    result = solve_model(sys)
    pmax = cap_of(result)
    name == "ImpD" && @printf("ImpD cap (%.2f, %.2f) MW, expected cost %.2f\n", pmax[1], pmax[2], result.total)
    seconds = @elapsed ranges = dual_ranges(sys, pmax, result.p, nodes)
    profit = profit_ranges(sys, result, ranges)
    @printf("\n%s: expected profit (\$) over all valid prices, %d nodes x %d scenarios, %.0f s, %d shift mismatches\n",
            name, length(nodes), nscen(sys), seconds, ranges.n_mismatch)
    @printf("  %-5s %4s %7s %9s   %-23s %-23s %8s %s\n", "unit", "node", "output", "solver",
            "balancing duals free", "all duals free", "paper", "paper inside")
    for g in 1:ngen(sys)
        n = node_of(sys, g)
        i = findfirst(==(g), units)
        paper_value = i === nothing ? NaN : paper[name][i]
        inside = i === nothing ? "" : (profit.lo_all[g] - 1e-3 <= paper_value <= profit.hi_all[g] + 1e-3 ? "yes" : "no")
        @printf("  %-5d %4d %7.1f %9.1f   [%9.1f, %9.1f]   [%9.1f, %9.1f]   %8s %s\n", g, n, result.g[g], profit.solver[g],
                profit.lo_bal[g], profit.hi_bal[g], profit.lo_all[g], profit.hi_all[g],
                i === nothing ? "" : @sprintf("%.1f", paper_value), inside)
        println(out_csv, join((name, g, n, result.g[g], profit.solver[g], profit.lo_bal[g], profit.hi_bal[g],
                               profit.lo_all[g], profit.hi_all[g], paper_value, inside,
                               result.λD[n], ranges.λD_lo[n], ranges.λD_hi[n]), ","))
    end
    println("  day-ahead price ranges at the units' nodes:")
    for n in nodes
        @printf("    node %2d  solver %8.4f  valid [%8.4f, %8.4f]\n", n, result.λD[n], ranges.λD_lo[n], ranges.λD_hi[n])
    end
    # How degenerate are the balancing duals at the nodes of the four units?
    for g in units
        n = node_of(sys, g)
        width = ranges.λB_hi[n, :] .- ranges.λB_lo[n, :]
        @printf("  unit %2d (node %2d): balancing dual non-unique in %d of %d scenarios, max width %.1f \$/MWh\n",
                g, n, count(>(1e-6), width), nscen(sys), maximum(width))
    end
    flush(out_csv)
end
close(out_csv)
println("\nWrote table7_profit_bounds.csv")
