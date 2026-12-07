#=
Numerical check of the relation between the slope of the cost curve and the price gap
that the report uses to explain why ImpD and the market with virtual bidding differ:

    d cost / dq  =  -(λD - E[λB])  -  E[α_m]  +  E[β_m]

where m is the marginal block of the day-ahead auction (the one displaced by one more MW
of zero-price energy), λD and λB are the prices at its bus, and α_m, β_m are the
multipliers, in the balancing LP of each scenario, of the block's limits on upward
regulation (p_m + r+ <= size) and on downward regulation (r- <= p_m).

At points q where the curve is differentiable (checked by comparing the left and the
right finite difference), for the two 24-bus cases without congestion:
  left side   finite difference of the expected cost in q, step STEP MW
  right side  λD from the clearing LP, and E[λB], E[α_m], E[β_m] from the dual of the
              balancing LPs (add_balancing_dual! in src/ties.jl), with the dispatch fixed
The offers carry the tie-breaking offsets (at most 1.2e-3 \$/MWh), so λD differs from the
true cost of the marginal block by that much; the cost uses true costs.

Run: julia verify_slope.jl        (writes results/verify_slope.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))

const STEP = 0.01      # MW
const PENETRATIONS = [0.30, 0.375, 0.45]
const OFFSETS = [-60.0, -35.0, -12.0, 9.0, 27.0, 48.0]      # q relative to the q of ImpD, MW

"Expected value of the balancing duals of block m and of the price at its bus, with the dispatch fixed."
function balancing_duals(sys::System, dispatch::AbstractVector{<:Real}, m::Int)
    model = new_model()
    duals = [add_balancing_dual!(model, sys, dispatch, scen) for scen in 1:nscen(sys)]
    @objective(model, Max, sum(sys.prob[scen] * duals[scen].obj for scen in 1:nscen(sys)))
    optimize!(model); assert_optimal(model)
    node = sys.blocks[m].node
    expected(field) = sum(sys.prob[scen] * value(field(duals[scen])) for scen in 1:nscen(sys))
    return (; α = expected(d -> d.α[m]), β = expected(d -> d.β[m]), λB = expected(d -> d.λ[node]))
end

out = open(results_path("verify_slope.csv"), "w")
println(out, "case,penetration,q,marginal_block,unit,slope_left,slope_right,lambdaD,ElambdaB,Ealpha,Ebeta,formula,difference")
@printf("%-16s %5s %7s %5s | %10s %10s | %7s %8s %8s %8s | %10s %10s\n", "case", "pen", "q", "unit", "slope left", "slope right",
        "λD", "E[λB]", "E[α_m]", "E[β_m]", "formula", "difference")
worst = 0.0
n_checked, n_kinks = 0, 0
for case in CASES
    case.congested && continue
    summary = Dict(num(row["penetration"]) => row for row in read_csv(results_path("virtual_summary_$(case.file).csv")))
    for penetration in PENETRATIONS
        sys = load_case(case, penetration)
        pool = MarketPool(sys)
        cost(q) = market_point(pool, split_caps(sys, q); gap = false).total
        for offset in OFFSETS
            q = num(summary[penetration]["impd_sweep_q"]) + offset
            slope_left = (cost(q) - cost(q - STEP)) / STEP
            slope_right = (cost(q + STEP) - cost(q)) / STEP
            if abs(slope_left - slope_right) > 1e-4          # a kink within the step: the formula does not apply
                global n_kinks += 1
                continue
            end
            clearing = clear_dayahead(sys, split_caps(sys, q))
            partial = [k for (k, block) in enumerate(sys.blocks) if 1e-6 < clearing.p[k] < block.size - 1e-6]
            length(partial) == 1 || continue                 # no single marginal block (e.g. wind marginal)
            m = partial[1]
            duals = balancing_duals(sys, clearing.p, m)
            λD = clearing.λ[sys.blocks[m].node]
            formula = -(λD - duals.λB) - duals.α + duals.β
            difference = slope_right - formula
            global worst = max(worst, abs(difference))
            global n_checked += 1
            @printf("%-16s %5.3f %7.1f %5d | %10.4f %10.4f | %7.3f %8.3f %8.3f %8.3f | %10.4f %10.1e\n", case.file, penetration, q,
                    sys.blocks[m].gen, slope_left, slope_right, λD, duals.λB, duals.α, duals.β, formula, difference)
            println(out, join((case.label, penetration, q, m, sys.blocks[m].gen, slope_left, slope_right, λD, duals.λB, duals.α, duals.β,
                               formula, difference), ","))
        end
    end
end
close(out)
@printf("\n%d points checked, %d skipped at a kink; largest |slope - formula| = %.1e \$/MWh\n", n_checked, n_kinks, worst)
println("Wrote verify_slope.csv")
