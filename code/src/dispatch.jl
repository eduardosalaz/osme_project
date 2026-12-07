#=
Clearing and balancing_eval LPs, and the two reference models ConvD and StochD.
Every model returns the same named tuple (see `make_result`) so the scripts can treat them alike.
=#

"Day-ahead clearing LP for a given wind cap."
function clear_dayahead(sys::System, pmax::AbstractVector{<:Real})
    model = new_model()
    clearing = add_clearing!(model, sys, pmax)
    @objective(model, Min, clearing.cost)
    optimize!(model)
    assert_optimal(model)
    dispatch = clamp.(value.(clearing.p), 0.0, block_sizes(sys))  # remove solver round-off
    # Interval constraint duals (minimization): <= 0 when the upper limit binds, >= 0 when the lower does.
    μline = dual.(clearing.flim)
    return (; p = dispatch, pw = value.(clearing.pw), λ = dual.(clearing.bal), cost = value(clearing.cost),
            flow = value.(clearing.f), μhi = max.(-μline, 0.0), μlo = max.(μline, 0.0), θ = value.(clearing.θ))
end

"Solve problem (2) for every scenario with the day-ahead dispatch fixed."
function evaluate(sys::System, dispatch::AbstractVector{<:Real})
    n_scen, n_gen, n_wind, n_nodes = nscen(sys), ngen(sys), length(sys.wind), sys.nnodes
    regulation_cost::Float64 = 0.0
    lost_load_cost::Float64 = 0.0
    λB = zeros(n_nodes, n_scen)
    net_regulation = zeros(n_gen, n_scen)
    spill, shed = zeros(n_wind, n_scen), zeros(n_nodes, n_scen)
    regulation_per_block = zeros(length(sys.blocks), n_scen)   # net regulation per block (up - down)
    for scen in 1:n_scen
        model = new_model()
        balancing = add_balancing!(model, sys, dispatch, scen)
        @objective(model, Min, balancing.reg + balancing.lost)
        optimize!(model)
        assert_optimal(model)
        regulation_cost += sys.prob[scen] * value(balancing.reg)
        lost_load_cost  += sys.prob[scen] * value(balancing.lost)
        λB[:, scen] = dual.(balancing.bal)
        net_per_block = value.(balancing.rup) .- value.(balancing.rdn)
        regulation_per_block[:, scen] = net_per_block
        for (k, block) in enumerate(sys.blocks)
            net_regulation[block.gen, scen] += net_per_block[k]
        end
        spill[:, scen] = value.(balancing.spill)
        shed[:, scen] = value.(balancing.shed)
    end
    return (; reg = regulation_cost, lost = lost_load_cost, λB, netreg = net_regulation, spill, shed,
            rblk = regulation_per_block)
end

"""
Common result record of every model: costs, dispatch, prices and balancing actions.

`offer_cost` is the day-ahead cost the clearing LP minimized, which includes the
tie-breaking offsets of load_rts24. The reported `dacost` and `total` use the true
production costs instead; `offer_total` keeps the LP's own accounting for consistency
checks against solver objectives.
"""
function make_result(sys::System, offer_cost::Real, dispatch::AbstractVector{<:Real},
              wind_dispatch::AbstractVector{<:Real}, λD::AbstractVector{<:Real}, balancing_eval)
    dacost = sum(block.cost * dispatch[k] for (k, block) in enumerate(sys.blocks); init = 0.0)   # wind costs nothing
    return (; dacost, reg = balancing_eval.reg, lost = balancing_eval.lost,
            total = dacost + balancing_eval.reg + balancing_eval.lost,
            offer_cost, offer_total = offer_cost + balancing_eval.reg + balancing_eval.lost,
            g = gen_output(sys, dispatch), p = dispatch, pw = wind_dispatch, λD,
            balancing_eval.λB, balancing_eval.netreg, balancing_eval.spill, balancing_eval.shed, balancing_eval.rblk)
end

"ConvD: clear wind at its forecast, then balance."
function convd(sys::System)
    clearing = clear_dayahead(sys, forecast(sys))
    return make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
end

"StochD: the two-stage stochastic program (3), the efficiency benchmark."
function stochd(sys::System)
    n_scen = nscen(sys)
    log_note("StochD LP: $(length(sys.blocks)) blocks, $n_scen scenarios, wind capacity " *
             "$(round.(wind_caps(sys); digits = 1)) MW")
    model = new_model(; log = true)
    clearing = add_clearing!(model, sys, wind_caps(sys))
    balancing_by_scen = [add_balancing!(model, sys, clearing.p, scen) for scen in 1:n_scen]
    @objective(model, Min, clearing.cost +
               sum(sys.prob[scen] * (balancing_by_scen[scen].reg + balancing_by_scen[scen].lost)
                   for scen in 1:n_scen))
    optimize!(model)
    assert_optimal(model)
    dispatch = clamp.(value.(clearing.p), 0.0, block_sizes(sys))
    # Prices as in the paper: duals of (3b) and (3e) of the stochastic program itself.
    # add_balancing! writes the total real-time balance; the paper's (3e) is that balance minus
    # the day-ahead one (3b). Same primal, different duals:
    #   lambda_D(paper) = dual(DA balance) + sum_w dual(RT balance_w)
    #   lambda_B,w      = dual(RT balance_w) / prob_w
    μ_balancing = hcat([dual.(balancing_by_scen[scen].bal) for scen in 1:n_scen]...)      # nodes x scenarios
    λD = dual.(clearing.bal) .+ vec(sum(μ_balancing; dims = 2))
    λB = μ_balancing ./ sys.prob'
    balancing_eval = evaluate(sys, dispatch)
    # Settlement uses the stochastic program's own balancing actions, consistent with its duals.
    regulation_per_block = hcat([value.(balancing_by_scen[scen].rup) .- value.(balancing_by_scen[scen].rdn)
                                 for scen in 1:n_scen]...)
    spill = hcat([value.(balancing_by_scen[scen].spill) for scen in 1:n_scen]...)
    shed = hcat([value.(balancing_by_scen[scen].shed) for scen in 1:n_scen]...)
    # Net regulation per unit from the same balancing actions, so every stored field
    # (netreg, rblk, spill, shed, λB) describes one solution of the degenerate LPs.
    netreg = zeros(ngen(sys), n_scen)
    for (k, block) in enumerate(sys.blocks)
        netreg[block.gen, :] .+= regulation_per_block[k, :]
    end
    result = merge(make_result(sys, value(clearing.cost), dispatch, value.(clearing.pw), λD, balancing_eval),
                   (; λB, λB_posthoc = balancing_eval.λB, rblk = regulation_per_block, spill, shed, netreg))
    abs(result.offer_total - objective_value(model)) <= 1e-6 * max(1.0, abs(result.offer_total)) ||
        @warn "StochD: re-evaluated cost $(result.offer_total) differs from LP objective $(objective_value(model))"
    return result
end
