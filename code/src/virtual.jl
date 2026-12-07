#=
A conventional market with virtual bidding (ConvM-VB of Morales and Pineda, EJOR 2017,
Section 4) on the systems of this replication.

In the 2017 paper the forward balance is  pF + pI + pW + pV = l  (12b) with the virtual
bid pV offered at price zero, and the arbitrager reverses its position in real time,
pV(ω) = -pV (14b), so the balancing constraint (13b) sees the imbalance W(ω) - (pW + pV).
The virtual bid therefore enters both markets only through q = pW + pV: the quantity of
zero-price energy cleared day-ahead. The conventional units are dispatched in merit order
against the net demand l - q, and real time balances the physical system given that
conventional dispatch. Two consequences:
  - a market with virtual bidding is the conventional auction with the wind cap replaced
    by q, and q is not confined to [0, forecast] or even to the installed capacity;
  - the arbitrager's optimality condition is λD = E[λB], so the equilibrium q is the
    one at which the price gap changes sign.
ImpD is the same auction with q chosen to minimise expected cost, so both designs lie on
one curve cost(q), and so does ConvD (q = forecast).

In this code the balancing LP already takes only the conventional day-ahead dispatch
(add_balancing!), so clearing with a cap q and evaluating is all that is needed. Without
day-ahead congestion the split of q between the two wind buses does not change the
conventional dispatch, and q is split in proportion to the forecasts.

The price gap is reported as an interval over all valid duals: the range of the
load-weighted λD minus the range of the load-weighted E[λB], each from directional
derivatives of the LP value functions in the demand (the method of scripts/price_bounds.jl).
A design is price consistent at q, in the load-weighted sense, when 0 is in the interval.
With tie-breaking offsets in the offers, λD carries the offset of the marginal unit (at
most 1.2e-3 \$/MWh on the 24-bus case, 4.6e-3 on RTS-GMLC) and λB does not, so a gap
smaller than that in absolute value cannot be told from zero.

MarketPool keeps the clearing LP and the balancing LPs of all scenarios in memory and
re-solves them from a warm start when the cap, the dispatch or the demand changes, which
makes a sweep over q two orders of magnitude cheaper than rebuilding the models.
=#

const GAP_EPS = 1e-3         # MW: demand shift for the directional derivatives
const GAP_EPS_CHECK = 4e-3   # MW: second shift, to detect a kink within it
const GAP_TOL = 1e-6         # $/MWh: 0 counts as inside [lo, hi] up to this

mutable struct MarketPool
    sys::System
    weights::Vector{Float64}                 # load shares, the direction of the derivative
    clearing_model::Model
    cap::Vector{VariableRef}                 # wind caps, fixed variables
    clearing::NamedTuple
    clearing_rhs::Vector{Float64}
    balancing_models::Vector{Model}
    dispatch::Vector{Vector{VariableRef}}    # day-ahead dispatch per scenario model, fixed variables
    balancing::Vector{NamedTuple}
    balancing_rhs::Vector{Vector{Float64}}
end

function tight_model()
    model = new_model()
    set_attribute(model, "OptimalityTol", 1e-9)
    set_attribute(model, "FeasibilityTol", 1e-9)
    return model
end

function MarketPool(sys::System)
    clearing_model = tight_model()
    cap = @variable(clearing_model, [1:length(sys.wind)])
    fix.(cap, 0.0)
    clearing = add_clearing!(clearing_model, sys, cap)
    @objective(clearing_model, Min, clearing.cost)
    clearing_rhs = normalized_rhs.(clearing.bal)
    balancing_models, dispatch, balancing, balancing_rhs = Model[], Vector{VariableRef}[], NamedTuple[], Vector{Float64}[]
    for scen in 1:nscen(sys)
        model = tight_model()
        d = @variable(model, [1:length(sys.blocks)])
        fix.(d, 0.0)
        bal = add_balancing!(model, sys, d, scen)
        @objective(model, Min, bal.reg + bal.lost)
        push!(balancing_models, model); push!(dispatch, d); push!(balancing, bal)
        push!(balancing_rhs, normalized_rhs.(bal.bal))
    end
    return MarketPool(sys, sys.demand ./ sum(sys.demand), clearing_model, cap, clearing, clearing_rhs,
                      balancing_models, dispatch, balancing, balancing_rhs)
end

"Optimal value of a model after shifting its balance right-hand sides by e * weights; NaN if not optimal."
function shifted_value(model::Model, balance, base_rhs::Vector{Float64}, weights::Vector{Float64}, e::Real)
    for n in eachindex(base_rhs)
        set_normalized_rhs(balance[n], base_rhs[n] + e * weights[n])
    end
    optimize!(model)
    return termination_status(model) == OPTIMAL ? objective_value(model) : NaN
end

"(lo, hi, agree): range of weights'λ over all optimal duals of the model's balance constraints."
function weighted_dual_range(model::Model, balance, base_rhs::Vector{Float64}, weights::Vector{Float64},
                             value_at_zero::Real; check::Bool = true)
    derivative(e) = (shifted_value(model, balance, base_rhs, weights, e) - value_at_zero) / e
    hi, lo = derivative(GAP_EPS), derivative(-GAP_EPS)
    agree = !check || (abs(hi - derivative(GAP_EPS_CHECK)) <= 0.01 + 1e-4abs(hi) &&
                       abs(lo - derivative(-GAP_EPS_CHECK)) <= 0.01 + 1e-4abs(lo))
    shifted_value(model, balance, base_rhs, weights, 0.0)       # restore the right-hand sides
    return lo, hi, agree
end

"""
Clear the day-ahead market with wind caps `pmax`, balance every scenario, and return the
cost with the true block costs, the cleared wind, the solver's prices and, if `gap`, the
interval of the load-weighted price gap λD - E[λB] over all valid duals.
"""
function market_point(pool::MarketPool, pmax::AbstractVector{<:Real}; gap::Bool = true, check::Bool = true)
    sys, w = pool.sys, pool.weights
    n_scen = nscen(sys)
    fix.(pool.cap, pmax; force = true)
    optimize!(pool.clearing_model); assert_optimal(pool.clearing_model)
    clearing_value = objective_value(pool.clearing_model)
    p = clamp.(value.(pool.clearing.p), 0.0, block_sizes(sys))
    pw = value.(pool.clearing.pw)
    λD = dual.(pool.clearing.bal)
    flows = value.(pool.clearing.f)
    da_congested = any(abs(flows[l]) >= line.cap - 1e-6 for (l, line) in enumerate(sys.lines))
    dacost = sum(block.cost * p[k] for (k, block) in enumerate(sys.blocks); init = 0.0)
    λD_lo = λD_hi = sum(w .* λD)
    n_mismatch = 0
    if gap
        λD_lo, λD_hi, agree = weighted_dual_range(pool.clearing_model, pool.clearing.bal, pool.clearing_rhs, w,
                                                  clearing_value; check)
        agree || (n_mismatch += 1)
    end
    reg = lost = EλB = EλB_lo = EλB_hi = 0.0
    rt_congested_prob = 0.0
    shed_prob = 0.0
    for scen in 1:n_scen
        model, bal = pool.balancing_models[scen], pool.balancing[scen]
        fix.(pool.dispatch[scen], p; force = true)
        optimize!(model); assert_optimal(model)
        value_at_zero = objective_value(model)
        reg += sys.prob[scen] * value(bal.reg)
        lost += sys.prob[scen] * value(bal.lost)
        value(bal.lost) > 1e-6 && (shed_prob += sys.prob[scen])
        λB = dual.(bal.bal)
        maximum(λB) - minimum(λB) > 1e-6 && (rt_congested_prob += sys.prob[scen])
        EλB += sys.prob[scen] * sum(w .* λB)
        if gap
            lo, hi, agree = weighted_dual_range(model, bal.bal, pool.balancing_rhs[scen], w, value_at_zero; check)
            EλB_lo += sys.prob[scen] * lo
            EλB_hi += sys.prob[scen] * hi
            agree || (n_mismatch += 1)
        end
    end
    gap || (EλB_lo = EλB_hi = EλB)
    return (; q = sum(pw), pw, p, dacost, reg, lost, total = dacost + reg + lost,
            λD = sum(w .* λD), EλB, gap_solver = sum(w .* λD) - EλB,
            λD_lo, λD_hi, EλB_lo, EλB_hi, gap_lo = λD_lo - EλB_hi, gap_hi = λD_hi - EλB_lo,
            n_mismatch, da_congested, rt_congested_prob, shed_prob)
end

"Expected balancing cost B(p) of a conventional day-ahead dispatch, from the pool's warm LPs."
function expected_balancing(pool::MarketPool, dispatch::AbstractVector{<:Real})
    total = 0.0
    for scen in 1:nscen(pool.sys)
        model = pool.balancing_models[scen]
        fix.(pool.dispatch[scen], dispatch; force = true)
        optimize!(model); assert_optimal(model)
        total += pool.sys.prob[scen] * objective_value(model)
    end
    return total
end

"Sign of the gap interval: +1 above zero, -1 below, 0 if zero is a valid gap."
function gap_sign(point)
    (isnan(point.gap_lo) || isnan(point.gap_hi)) &&
        error("price gap undefined: a demand-shifted LP was not solved to optimality (q = $(point.q))")
    return point.gap_lo > GAP_TOL ? 1 : point.gap_hi < -GAP_TOL ? -1 : 0
end
"Smallest |gap| over all valid duals."
min_abs_gap(point) = gap_sign(point) == 0 ? 0.0 : min(abs(point.gap_lo), abs(point.gap_hi))

"Caps for a total q of zero-price energy, split in proportion to the farms' forecasts."
split_caps(sys::System, q::Real) = collect(q .* forecast(sys) ./ sum(forecast(sys)))

"Edge of a price-consistent set between q_out (gap sign non-zero) and q_in (zero), to tol MW."
function consistent_edge(point_at, q_out::Real, q_in::Real; tol::Real = 1e-3)
    while abs(q_in - q_out) > tol
        mid = (q_in + q_out) / 2
        gap_sign(point_at(mid)) == 0 ? (q_in = mid) : (q_out = mid)
    end
    return q_in
end

"""
The price-consistent sets of q on a swept grid `qs` with gap signs `signs`: every maximal
run of grid points whose gap interval contains zero, with its two edges refined by
bisection, and every pair of neighbours of opposite sign, bisected until either a
consistent q is found or the bracket is below `tol` MW. In the second case the gap jumps
across zero at a kink of the price curves: the two one-sided duals at the kink span zero,
so the kink itself is price consistent. `point_at(q)` returns a market_point.
Returns a vector of (q_lo, q_hi, kink).
"""
function consistent_sets(point_at, qs::AbstractVector{<:Real}, signs::AbstractVector{<:Integer}; tol::Real = 1e-3)
    sets = NamedTuple[]
    i = 1
    while i <= length(qs)
        if signs[i] == 0
            j = i
            while j < length(qs) && signs[j+1] == 0
                j += 1
            end
            q_lo = i == 1 ? qs[1] : consistent_edge(point_at, qs[i-1], qs[i]; tol)
            q_hi = j == length(qs) ? qs[end] : consistent_edge(point_at, qs[j+1], qs[j]; tol)
            push!(sets, (; q_lo, q_hi, kink = false))
            i = j + 1
        elseif i < length(qs) && signs[i+1] == -signs[i]
            a, b, inside = qs[i], qs[i+1], NaN
            while b - a > tol
                mid = (a + b) / 2
                s = gap_sign(point_at(mid))
                s == 0 && (inside = mid; break)
                s == signs[i] ? (a = mid) : (b = mid)
            end
            if isnan(inside)
                push!(sets, (; q_lo = a, q_hi = b, kink = true))
            else
                push!(sets, (; q_lo = consistent_edge(point_at, a, inside; tol),
                             q_hi = consistent_edge(point_at, b, inside; tol), kink = false))
            end
            i += 1
        else
            i += 1
        end
    end
    return sets
end

"""
Total cost (day-ahead at true block costs plus balancing) of a day-ahead dispatch in every
scenario of `sys`, and whether load is shed, from one balancing LP re-solved per scenario.
"""
function scenario_costs(sys::System, dispatch::AbstractVector{<:Real})
    model = new_model()
    balancing = add_balancing!(model, sys, dispatch, 1)
    @objective(model, Min, balancing.reg + balancing.lost)
    base_rhs = normalized_rhs.(balancing.bal)
    dacost = sum(block.cost * dispatch[k] for (k, block) in enumerate(sys.blocks))
    costs, shed = zeros(nscen(sys)), falses(nscen(sys))
    for scen in 1:nscen(sys)
        rhs = copy(base_rhs)                        # the wind of scenario 1 is in the model: shift to this scenario's
        for (j, farm) in enumerate(sys.wind)
            set_upper_bound(balancing.spill[j], sys.W[j, scen])
            rhs[farm.node] -= sys.W[j, scen] - sys.W[j, 1]      # accumulated, so farms may share a bus
        end
        for farm in sys.wind
            set_normalized_rhs(balancing.bal[farm.node], rhs[farm.node])
        end
        optimize!(model); assert_optimal(model)
        costs[scen] = dacost + objective_value(model)
        shed[scen] = value(balancing.lost) > 1e-6
    end
    return costs, shed
end
