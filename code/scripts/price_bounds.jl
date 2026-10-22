#=
Exact bounds on the price-consistency gap of ConvD and ImpD over all valid prices.

The day-ahead and balancing prices are duals of LPs, and they are not unique when the LP
is degenerate (e.g. a unit exactly at a limit). robustness.jl measured the gap with the
duals the solver happened to return. Here we compute the full range.

Method. For an LP with optimal cost v(D) as a function of demand, the set of optimal duals
is the subdifferential of v, so for a direction w
    max over valid prices of w'λ = right derivative of v along  w   = lim (v(D + e w) - v(D)) / e
    min over valid prices of w'λ = left derivative               = lim (v(D) - v(D - e w)) / e
With w = load shares, w'λ is the load-weighted price. Since v is piecewise linear, a small
e gives the derivative exactly; we use e = 1e-3 MW and check it against e = 4e-3 (a
mismatch means a kink within 4e-3 MW, and the 1e-3 value is the one to trust). Only the
balance right-hand sides are shifted, not the load-shedding bounds.

Day-ahead and balancing prices come from separate LPs, so they can be chosen independently:
    gap in [lambdaD_min - E[lambdaB]_max,  lambdaD_max - E[lambdaB]_min]
and E[lambdaB]_max is the probability-weighted sum of each scenario's maximum.

If 0 lies in the interval, the operator could have chosen valid prices that make the design
price consistent; if not, the design is inconsistent whatever prices are chosen.

Base scenario set (seed 2014). Run: julia price_bounds.jl [quick]   (writes results/price_bounds.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const QUICK = "quick" in ARGS
const EPS = 1e-3        # MW: demand shift for the directional derivative
const EPS_CHECK = 4e-3  # MW: second shift, to detect a kink close by
# (label, scenario file, congested, penetrations)
cases = [(case.label, scen_file(case), case.congested, collect(pens_of(case; quick = QUICK))) for case in CASES]

"A clearing or balancing LP with tight tolerances, since finite differences divide by 1e-3."
function lp_model()
    model = new_model()
    set_attribute(model, "OptimalityTol", 1e-9)
    set_attribute(model, "FeasibilityTol", 1e-9)
    return model
end

"Optimal value of `objective` in `model`, or NaN if the LP is not solved to optimality."
function solve_value(model::Model, objective)
    @objective(model, Min, objective)
    optimize!(model)
    termination_status(model) == OPTIMAL || return NaN     # e.g. infeasible after the shift
    return objective_value(model)
end

"Day-ahead clearing cost with the demand shifted by `dshift`."
function clearing_cost_shifted(sys::System, pmax::AbstractVector{<:Real}, dshift::AbstractVector{<:Real})
    model = lp_model()
    clearing = add_clearing!(model, sys, pmax; dshift)
    return solve_value(model, clearing.cost)
end

"Balancing cost of scenario `scen` with the demand shifted by `dshift`."
function balancing_cost_shifted(sys::System, dispatch::AbstractVector{<:Real}, scen::Int, dshift::AbstractVector{<:Real})
    model = lp_model()
    balancing = add_balancing!(model, sys, dispatch, scen; dshift)
    return solve_value(model, balancing.reg + balancing.lost)
end

"""
(max, min) of w'λ over all optimal duals of the LP whose value is `lp_value(shift)`, and
whether the check with the second shift agrees.
"""
function price_range(lp_value, w::AbstractVector{<:Real})
    value_at_zero = lp_value(zero(w))
    right_derivative(e) = (lp_value(e .* w) - value_at_zero) / e
    left_derivative(e) = (value_at_zero - lp_value(-e .* w)) / e
    hi, lo = right_derivative(EPS), left_derivative(EPS)
    agree = abs(hi - right_derivative(EPS_CHECK)) <= 0.01 + 1e-4abs(hi) &&
            abs(lo - left_derivative(EPS_CHECK)) <= 0.01 + 1e-4abs(lo)
    return hi, lo, agree
end

"Range of the load-weighted price gap λD - E[λB] over all valid prices, for a model result."
function gap_bounds(sys::System, result, pmax::AbstractVector{<:Real})
    w = sys.demand ./ sum(sys.demand)
    clearing_hi, clearing_lo, clearing_agree = price_range(dshift -> clearing_cost_shifted(sys, pmax, dshift), w)
    expected_balancing_hi::Float64 = 0.0
    expected_balancing_lo::Float64 = 0.0
    n_mismatch::Int = 0
    for scen in 1:nscen(sys)
        hi, lo, agree = price_range(dshift -> balancing_cost_shifted(sys, result.p, scen, dshift), w)
        expected_balancing_hi += sys.prob[scen] * hi
        expected_balancing_lo += sys.prob[scen] * lo
        agree || (n_mismatch += 1)
    end
    clearing_agree || (n_mismatch += 1)
    solver_gap = sum(w .* (result.λD .- result.λB * sys.prob))
    return (; solver = solver_gap, lo = clearing_lo - expected_balancing_hi, hi = clearing_hi - expected_balancing_lo,
            dlo = clearing_lo, dhi = clearing_hi, Elo = expected_balancing_lo, Ehi = expected_balancing_hi, nbad = n_mismatch)
end

out_csv = open(results_path("price_bounds.csv"), "w")
println(out_csv, "case,penetration,model,solver_gap,gap_min,gap_max,zero_inside,min_abs_gap,lambdaD_min,lambdaD_max,ElambdaB_min,ElambdaB_max,eps_mismatches")
all_rows = []

for (label, scenario_path, congested, penetrations) in cases
    println("\n== $label")
    @printf("  %5s %-6s %9s   %-21s %6s %8s %4s\n", "pen", "model", "solver", "valid range", "has 0", "min|gap|", "chk")
    for penetration in penetrations
        sys = load_rts24(scenario_path; penetration, congested)
        for (name, result, cap) in (("ConvD", convd(sys), forecast(sys)), ("ImpD", impd(sys), nothing))
            pmax = cap === nothing ? result.pmax : cap
            bounds = gap_bounds(sys, result, pmax)
            zero_inside = bounds.lo <= 1e-6 && bounds.hi >= -1e-6
            min_abs_gap = zero_inside ? 0.0 : min(abs(bounds.lo), abs(bounds.hi))
            push!(all_rows, (; label, pen = penetration, name, bounds..., inside = zero_inside, mingap = min_abs_gap))
            @printf("  %5.3f %-6s %9.3f   [%8.3f, %8.3f]  %6s %8.3f %4s\n", penetration, name, bounds.solver,
                    bounds.lo, bounds.hi, zero_inside ? "yes" : "no", min_abs_gap,
                    bounds.nbad == 0 ? "ok" : string(bounds.nbad))
            (bounds.solver < bounds.lo - 1e-3 || bounds.solver > bounds.hi + 1e-3) &&
                @warn "solver gap outside the computed range at $label, $penetration, $name"
            println(out_csv, join((label, penetration, name, bounds.solver, bounds.lo, bounds.hi, zero_inside,
                                   min_abs_gap, bounds.dlo, bounds.dhi, bounds.Elo, bounds.Ehi, bounds.nbad), ","))
            flush(out_csv)
        end
    end
end
close(out_csv)

println("\n================ SUMMARY")
for name in ("ConvD", "ImpD")
    rows = filter(row -> row.name == name, all_rows)
    @printf("  %-6s 0 inside the valid range at %d of %d points; min |gap| achievable: mean %.3f, max %.3f \$/MWh; range width: median %.3f\n",
            name, count(row -> row.inside, rows), length(rows), sum(row.mingap for row in rows) / length(rows),
            maximum(row.mingap for row in rows), sort([row.hi - row.lo for row in rows])[cld(length(rows), 2)])
end
println("  'chk' counts LPs where e = 1e-3 and 4e-3 disagree (a kink very close by); 'ok' means none.")
println("\nWrote price_bounds.csv")
