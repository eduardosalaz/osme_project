#=
Revenue adequacy of the market operator under the energy-only settlement of Section 2.4
of Morales et al. (2014), for ConvD, StochD and ImpD at every point of the three sweeps.

The merchandising surplus is what loads pay minus what producers receive. Day-ahead:
sum_n lambda_D,n D_n - sum_k lambda_D,n(k) p_k - sum_j lambda_D,n(j) pW_j. In scenario w:
- sum_n lambda_B,nw l_nw (shed load is refunded) - sum_k lambda_B,n(k),w r_kw
- sum_j lambda_B,n(j),w (W_jw - pW_j - s_jw). When the prices are the duals of the LP
whose dispatch is settled, each surplus is a congestion rent and is non-negative; the
paper claims this holds for ConvD and ImpD day-ahead and in every scenario, and for
StochD only in expectation.

Run: julia revenue_adequacy.jl          (writes results/revenue_adequacy.csv)
     julia revenue_adequacy.jl quick    (one point per case)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const QUICK = "quick" in ARGS
const TOL = 1e-4

"Day-ahead surplus and the balancing surplus of every scenario, in dollars."
function surplus(sys::System, result)
    node_of_block = [block.node for block in sys.blocks]
    node_of_farm = [farm.node for farm in sys.wind]
    dayahead = sum(result.λD .* sys.demand) -
               sum(result.λD[node_of_block] .* result.p) -
               sum(result.λD[node_of_farm] .* result.pw)
    balancing = [-sum(result.λB[:, scen] .* result.shed[:, scen]) -
                 sum(result.λB[node_of_block, scen] .* result.rblk[:, scen]) -
                 sum(result.λB[node_of_farm, scen] .* (sys.W[:, scen] .- result.pw .- result.spill[:, scen]))
                 for scen in 1:nscen(sys)]
    return dayahead, balancing
end

out_csv = open(results_path(QUICK ? "revenue_adequacy_quick.csv" : "revenue_adequacy.csv"), "w")
println(out_csv, "case,penetration,model,dayahead_surplus,balancing_expected,balancing_min,balancing_neg_prob,total_expected,total_min")
failures = Dict(name => 0 for name in ("ConvD", "StochD", "ImpD"))
points = 0
for case in CASES
    println("\n== $(case.label)")
    @printf("  %5s %-6s %10s %10s %10s %8s\n", "pen", "model", "DA", "E[bal]", "min bal", "P(bal<0)")
    for penetration in (QUICK ? [case.quick_pen] : case.pens)
        global points += 1
        log_note("== $(case.label), penetration $penetration, revenue adequacy")
        sys = load_case(case, penetration)
        for (name, solve_model) in (("ConvD", convd), ("StochD", stochd), ("ImpD", impd))
            result = solve_model(sys)
            dayahead, balancing = surplus(sys, result)
            expected = sum(sys.prob .* balancing)
            neg_prob = sum(sys.prob[scen] for scen in 1:nscen(sys) if balancing[scen] < -TOL; init = 0.0)
            total = dayahead .+ balancing
            (dayahead < -TOL || minimum(total) < -TOL) && (failures[name] += 1)
            @printf("  %5.3f %-6s %10.2f %10.2f %10.2f %8.2f\n", penetration, name, dayahead, expected,
                    minimum(balancing), neg_prob)
            println(out_csv, join((case.label, penetration, name, dayahead, expected, minimum(balancing), neg_prob,
                                   dayahead + expected, minimum(total)), ","))
            flush(out_csv)
        end
    end
end
close(out_csv)
println("\nPoints where the day-ahead surplus or the total surplus of some scenario is below -$(TOL) \$, of $points:")
for name in ("ConvD", "StochD", "ImpD")
    println("  $name: $(failures[name])")
end
println("wrote results/revenue_adequacy$(QUICK ? "_quick" : "").csv")
