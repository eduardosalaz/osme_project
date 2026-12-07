#=
Range of the nodal duals of the clearing and balancing LPs over all optimal dual
solutions, per node. Same method as scripts/price_bounds.jl, which does it for the
load-weighted mean: the set of optimal duals of an LP is the subdifferential of its value
function v(D) with respect to the demand, so along the unit direction e_n
    max over valid duals of λ_n = right derivative of v along e_n
    min over valid duals of λ_n = left derivative
v is piecewise linear, so a small shift gives the derivative exactly; a second shift
checks that no kink sits within it. Only the balance right-hand sides are shifted, not
the load-shedding bounds.

Used by scripts/table7_profit_bounds.jl and scripts/table7_inverse_cap.jl.
=#

const DUAL_EPS = 1e-3        # MW
const DUAL_EPS_CHECK = 4e-3  # MW

"A clearing or balancing LP with tight tolerances, since finite differences divide by 1e-3."
function tight_lp_model()
    model = new_model()
    set_attribute(model, "OptimalityTol", 1e-9)
    set_attribute(model, "FeasibilityTol", 1e-9)
    return model
end

"Optimal value of `objective` in `model`, or NaN if the LP is not solved to optimality."
function solve_value(model::Model, objective)
    @objective(model, Min, objective)
    optimize!(model)
    termination_status(model) == OPTIMAL || return NaN
    return objective_value(model)
end

"Day-ahead clearing cost with the demand shifted by `dshift`."
function clearing_value(sys::System, pmax::AbstractVector{<:Real}, dshift::AbstractVector{<:Real})
    model = tight_lp_model()
    clearing = add_clearing!(model, sys, pmax; dshift)
    return solve_value(model, clearing.cost)
end

"Balancing cost of scenario `scen` with the demand shifted by `dshift`."
function balancing_value(sys::System, dispatch::AbstractVector{<:Real}, scen::Int, dshift::AbstractVector{<:Real})
    model = tight_lp_model()
    balancing = add_balancing!(model, sys, dispatch, scen; dshift)
    return solve_value(model, balancing.reg + balancing.lost)
end

"""
(lo, hi, agree) for the dual of node `n`'s balance over all optimal duals of the LP whose
value function is `lp_value(dshift)`, given its value at zero shift. `agree` is false if
the two shifts disagree, i.e. a kink lies within 4e-3 MW (trust the 1e-3 value).
"""
function nodal_dual_range(lp_value, value_at_zero::Real, n::Int, n_nodes::Int)
    shift = zeros(n_nodes)
    function derivative(e::Real)        # right derivative for e > 0, left for e < 0
        shift[n] = e
        return (lp_value(shift) - value_at_zero) / e
    end
    hi, lo = derivative(DUAL_EPS), derivative(-DUAL_EPS)
    agree = abs(hi - derivative(DUAL_EPS_CHECK)) <= 0.01 + 1e-4abs(hi) &&
            abs(lo - derivative(-DUAL_EPS_CHECK)) <= 0.01 + 1e-4abs(lo)
    return lo, hi, agree
end

"""
Dual ranges of the day-ahead and balancing prices at the given nodes for a dispatch
(`pmax` the wind cap of the clearing LP, `dispatch` the per-block day-ahead dispatch).
Returns λD_lo, λD_hi (per node, NaN where not computed), λB_lo, λB_hi (nodes x scenarios)
and the number of (node, LP) pairs where the two shifts disagreed.
"""
function dual_ranges(sys::System, pmax::AbstractVector{<:Real}, dispatch::AbstractVector{<:Real},
                     nodes::AbstractVector{<:Integer})
    n_nodes, n_scen = sys.nnodes, nscen(sys)
    λD_lo, λD_hi = fill(NaN, n_nodes), fill(NaN, n_nodes)
    λB_lo, λB_hi = fill(NaN, n_nodes, n_scen), fill(NaN, n_nodes, n_scen)
    n_mismatch::Int = 0
    clearing_at_zero = clearing_value(sys, pmax, zeros(n_nodes))
    for n in nodes
        λD_lo[n], λD_hi[n], agree = nodal_dual_range(d -> clearing_value(sys, pmax, d), clearing_at_zero, n, n_nodes)
        agree || (n_mismatch += 1)
    end
    for scen in 1:n_scen
        balancing_at_zero = balancing_value(sys, dispatch, scen, zeros(n_nodes))
        for n in nodes
            λB_lo[n, scen], λB_hi[n, scen], agree =
                nodal_dual_range(d -> balancing_value(sys, dispatch, scen, d), balancing_at_zero, n, n_nodes)
            agree || (n_mismatch += 1)
        end
    end
    return (; λD_lo, λD_hi, λB_lo, λB_hi, n_mismatch)
end

"""
Range of every generator's expected profit over all valid prices, with the primal
(dispatch and regulation) fixed at the solver's. The profit is linear in the prices:
    λD_n * output + Σ_ω π_ω λB_{n,ω} * netreg_ω - production cost,
and the clearing LP and each scenario's balancing LP have independent dual sets, so the
range is exact. Returns per generator: solver, lo/hi with only the balancing duals free
(day-ahead price at the solver's), and lo/hi with both free.
"""
function profit_ranges(sys::System, result, ranges)
    n_gen = ngen(sys)
    expected = profits(sys, result).gen * sys.prob
    solver_revenue = [result.λD[node_of(sys, g)] * result.g[g] +
                      sum(sys.prob[s] * result.λB[node_of(sys, g), s] * result.netreg[g, s] for s in 1:nscen(sys))
                      for g in 1:n_gen]
    production_cost = solver_revenue .- expected          # price-independent
    lo_bal, hi_bal, lo_all, hi_all = zeros(n_gen), zeros(n_gen), zeros(n_gen), zeros(n_gen)
    for g in 1:n_gen
        n = node_of(sys, g)
        balancing_lo = sum(sys.prob[s] * min(ranges.λB_lo[n, s] * result.netreg[g, s], ranges.λB_hi[n, s] * result.netreg[g, s])
                           for s in 1:nscen(sys))
        balancing_hi = sum(sys.prob[s] * max(ranges.λB_lo[n, s] * result.netreg[g, s], ranges.λB_hi[n, s] * result.netreg[g, s])
                           for s in 1:nscen(sys))
        dayahead_solver = result.λD[n] * result.g[g]
        lo_bal[g] = dayahead_solver + balancing_lo - production_cost[g]
        hi_bal[g] = dayahead_solver + balancing_hi - production_cost[g]
        lo_all[g] = ranges.λD_lo[n] * result.g[g] + balancing_lo - production_cost[g]
        hi_all[g] = ranges.λD_hi[n] * result.g[g] + balancing_hi - production_cost[g]
    end
    return (; solver = expected, lo_bal, hi_bal, lo_all, hi_all)
end

"Node of generator g (all its blocks sit at one node)."
node_of(sys::System, g::Int) = sys.blocks[findfirst(block -> block.gen == g, sys.blocks)].node
