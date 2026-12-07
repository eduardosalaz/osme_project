#=
Two-bus example, StochD: are the paper's prices (Table 4: day-ahead 30, balancing 25.67 in
the high-wind scenario and 36.50 in the low one) optimal duals of the stochastic program,
like ours (30, 23.33, 40)? The two give different profits (Table 5: G1 24 against our 80).

Test. For an LP  min c'x  s.t.  Ax = b (the balances), x in X (everything else), a vector
y is an optimal dual of the balances if and only if the Lagrangian relaxation
    min over x in X of  c'x + y'(b - Ax)
has the LP's optimal value. So the balances are removed, priced into the objective at
the candidate prices, and the relaxed LP is solved: it returns the optimal value 3184 for
a valid price vector and less (or is unbounded) for any other.

The paper's prices map to the duals of our formulation as in src/dispatch.jl (stochd):
    dual of the real-time balance of scenario w   m_w = pi_w * lambda_B,w
    dual of the day-ahead balance                 a   = lambda_D - sum_w m_w.

The range of each balancing price over all optimal duals is also computed, by directional
derivatives of the value function as in scripts/table7_stochd_bounds.jl, to show where
the two price vectors sit in the dual set.

Run: julia twobus_stochd_duals.jl       (writes results/twobus_stochd_duals.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "dualrange.jl"))

sys::System = twobus_system()
n_scen, n_nodes = nscen(sys), sys.nnodes
result = stochd(sys)
optimum = result.offer_total

"""
Value of the Lagrangian relaxation of the two-stage LP with the day-ahead balances priced
at `a` (per node) and the real-time balances at `m` (node x scenario). NaN if unbounded.
"""
function lagrangian_value(a::AbstractVector{<:Real}, m::AbstractMatrix{<:Real})
    model = tight_lp_model()
    clearing = add_clearing!(model, sys, wind_caps(sys))
    balancing = [add_balancing!(model, sys, clearing.p, scen) for scen in 1:n_scen]
    objective = clearing.cost + sum(sys.prob[scen] * (balancing[scen].reg + balancing[scen].lost) for scen in 1:n_scen)
    # y'(b - Ax) for every balance, written from the constraint itself: normalized_rhs is b
    # and the constraint function is Ax, so nothing about the signs is assumed.
    for n in 1:n_nodes
        constraint = clearing.bal[n]
        objective += a[n] * (normalized_rhs(constraint) - constraint_object(constraint).func)
        for scen in 1:n_scen
            constraint = balancing[scen].bal[n]
            objective += m[n, scen] * (normalized_rhs(constraint) - constraint_object(constraint).func)
        end
    end
    for n in 1:n_nodes                    # relax the balances
        delete(model, clearing.bal[n])
        for scen in 1:n_scen
            delete(model, balancing[scen].bal[n])
        end
    end
    @objective(model, Min, objective)
    optimize!(model)
    return termination_status(model) == OPTIMAL ? objective_value(model) : NaN
end

"Lagrangian value for prices in the paper's form, the same at both buses."
function test_prices(λD::Real, λB::AbstractVector{<:Real})
    m = [sys.prob[scen] * λB[scen] for _ in 1:n_nodes, scen in 1:n_scen]
    a = fill(λD - sum(sys.prob .* λB), n_nodes)
    return lagrangian_value(a, m)
end

"G1's profit per scenario and in expectation at given uniform prices, with the program's own primal."
function g1_profit(λD::Real, λB::AbstractVector{<:Real})
    priced = merge(result, (; λD = fill(λD, n_nodes), λB = repeat(reshape(λB, 1, n_scen), n_nodes, 1)))
    profit = profits(sys, priced).gen[1, :]
    return sys.prob' * profit, profit
end

candidates = [
    ("paper Table 4", 30.0, [77 / 3, 36.5]),
    ("ours (Gurobi)", result.λD[1], result.λB[1, :]),
    ("high at 30, low at 30", 30.0, [30.0, 30.0]),          # consistent but not a dual: a control
]

out = open(results_path("twobus_stochd_duals.csv"), "w")
println(out, "prices,lambdaD,lambdaB_high,lambdaB_low,expected_lambdaB,lagrangian_value,optimum,valid_dual,g1_expected,g1_high,g1_low")
@printf("StochD two-bus optimum: %.4f\n\n", optimum)
@printf("%-24s %7s %8s %8s %8s | %11s %6s | %s\n", "prices", "λD", "λB high", "λB low", "E[λB]", "Lagrangian", "valid", "G1 profit: expected, high, low")
for (name, λD, λB) in candidates
    value = test_prices(λD, λB)
    valid = isfinite(value) && abs(value - optimum) <= 1e-6 * max(1.0, abs(optimum))
    expected, per_scenario = g1_profit(λD, λB)
    @printf("%-24s %7.2f %8.2f %8.2f %8.2f | %11.4f %6s | %8.2f %8.2f %8.2f\n", name, λD, λB[1], λB[2],
            sum(sys.prob .* λB), value, valid ? "yes" : "no", expected, per_scenario...)
    println(out, join((name, λD, λB[1], λB[2], sum(sys.prob .* λB), value, optimum, valid, expected, per_scenario...), ","))
end
close(out)

# Range of each price over the optimal duals of the two-stage LP (bus 1; the line is not
# binding, so both buses have the same prices).
function stochd_value(dD::AbstractVector{<:Real}, dR::AbstractMatrix{<:Real})
    model = tight_lp_model()
    clearing = add_clearing!(model, sys, wind_caps(sys); dshift = dD)
    balancing = [add_balancing!(model, sys, clearing.p, scen; dshift = dR[:, scen]) for scen in 1:n_scen]
    return solve_value(model, clearing.cost + sum(sys.prob[scen] * (balancing[scen].reg + balancing[scen].lost) for scen in 1:n_scen))
end
V0 = stochd_value(zeros(n_nodes), zeros(n_nodes, n_scen))
function range_along(dD, dR)
    derivative(e) = (stochd_value(e .* dD, e .* dR) - V0) / e
    return derivative(-DUAL_EPS), derivative(DUAL_EPS)
end
println("\nRange over all optimal duals of the two-stage LP, demand shifted at both buses in proportion to load:")
w = sys.demand ./ sum(sys.demand)
@printf("  λD        [%7.3f, %7.3f]\n", range_along(w, repeat(w, 1, n_scen))...)
for (scen, name) in enumerate(("high", "low"))
    dR = zeros(n_nodes, n_scen); dR[:, scen] .= w
    @printf("  λB %-5s  [%7.3f, %7.3f]\n", name, (range_along(zeros(n_nodes), dR) ./ sys.prob[scen])...)
end
println("Each balancing price can take any value in its range, but not independently: a valid pair also has")
println("to keep λD in its own range, and λD = E[λB] by construction.")
println("\nWrote twobus_stochd_duals.csv")
