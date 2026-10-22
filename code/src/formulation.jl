#=
Building blocks shared by every model: the DC network, the day-ahead clearing
constraints (problem (1) of the paper) and the balancing constraints of one scenario
(problem (2)). Each returns the variables and expressions the callers need.
=#

"DC network: angles, flow expressions with limits, and net outflow per node."
function network!(model::Model, sys::System)
    θ = @variable(model, [1:sys.nnodes])
    fix(θ[sys.ref], 0.0; force = true)
    flow = [line.b * (θ[line.from] - θ[line.to]) for line in sys.lines]
    flow_limit = @constraint(model, [l in eachindex(sys.lines)],
                             -sys.lines[l].cap <= flow[l] <= sys.lines[l].cap)
    outflow = [zero(AffExpr) for _ in 1:sys.nnodes]
    for (l, line) in enumerate(sys.lines)
        outflow[line.from] += flow[l]
        outflow[line.to] -= flow[l]
    end
    return θ, flow, outflow, flow_limit
end

"""
Day-ahead clearing constraints (problem (1) with p_W <= pmax). pmax may be numbers or
variables. dshift shifts the demand of every node (used for price sensitivities).
Returns (p, pw, θ, f, flim, bal, cost): block dispatch, wind dispatch, angles, flows,
flow-limit constraints, nodal balance constraints and the offer cost expression.
"""
function add_clearing!(model::Model, sys::System, pmax::AbstractVector;
                 dshift::AbstractVector{<:Real} = zeros(sys.nnodes))
    n_blocks, n_wind = length(sys.blocks), length(sys.wind)
    p  = @variable(model, [k in 1:n_blocks], lower_bound = 0, upper_bound = sys.blocks[k].size)
    pw = @variable(model, [j in 1:n_wind], lower_bound = 0)
    @constraint(model, [j in 1:n_wind], pw[j] <= pmax[j])
    θ, flow, outflow, flow_limit = network!(model, sys)
    injection = [zero(AffExpr) for _ in 1:sys.nnodes]
    for (k, block) in enumerate(sys.blocks)
        injection[block.node] += p[k]
    end
    for (j, farm) in enumerate(sys.wind)
        injection[farm.node] += pw[j]
    end
    balance = @constraint(model, [n in 1:sys.nnodes],
                          injection[n] - outflow[n] == sys.demand[n] + dshift[n])
    cost = zero(AffExpr)
    for k in 1:n_blocks
        add_to_expression!(cost, sys.blocks[k].price, p[k])
    end
    for j in 1:n_wind
        add_to_expression!(cost, sys.wind[j].price, pw[j])
    end
    return (; p, pw, θ, f = flow, flim = flow_limit, bal = balance, cost)
end

"""
Balancing constraints for scenario `scen` given the day-ahead block dispatch (numbers or
variables). Returns (rup, rdn, spill, shed, bal, reg, lost, f, flim): up and down
regulation per block, wind spillage, load shedding, nodal balance constraints, the
regulation cost and lost-load cost expressions, flows and flow-limit constraints.
"""
function add_balancing!(model::Model, sys::System, dispatch::AbstractVector, scen::Int;
                 dshift::AbstractVector{<:Real} = zeros(sys.nnodes))
    n_blocks, n_wind, n_nodes = length(sys.blocks), length(sys.wind), sys.nnodes
    rup   = @variable(model, [1:n_blocks], lower_bound = 0)
    rdn   = @variable(model, [1:n_blocks], lower_bound = 0)
    spill = @variable(model, [j in 1:n_wind], lower_bound = 0, upper_bound = sys.W[j, scen])
    shed  = @variable(model, [n in 1:n_nodes], lower_bound = 0, upper_bound = sys.demand[n])
    @constraint(model, [k in 1:n_blocks], dispatch[k] + rup[k] <= sys.blocks[k].size)
    @constraint(model, [k in 1:n_blocks], rdn[k] <= dispatch[k])
    for (g, block_ids) in enumerate(gen_blocks(sys))
        @constraint(model, sum(rup[k] for k in block_ids) <= sys.Rup[g])
        @constraint(model, sum(rdn[k] for k in block_ids) <= sys.Rdn[g])
    end
    θ, flow, outflow, flow_limit = network!(model, sys)
    # Physical real-time balance. Equivalent to the paper's (2b): subtracting the
    # day-ahead balance leaves r+ - r- + (W - pW - spill) + shed = change in flows.
    injection = [zero(AffExpr) for _ in 1:n_nodes]
    for (k, block) in enumerate(sys.blocks)
        injection[block.node] += dispatch[k] + rup[k] - rdn[k]
    end
    for (j, farm) in enumerate(sys.wind)
        injection[farm.node] += sys.W[j, scen] - spill[j]
    end
    balance = @constraint(model, [n in 1:n_nodes],
                          injection[n] + shed[n] - outflow[n] == sys.demand[n] + dshift[n])
    regulation_cost = @expression(model, sum(sys.blocks[k].up * rup[k] - sys.blocks[k].dn * rdn[k]
                                             for k in 1:n_blocks))
    lost_load_cost = @expression(model, sys.voll * sum(shed))
    return (; rup, rdn, spill, shed, bal = balance, reg = regulation_cost, lost = lost_load_cost,
            f = flow, flim = flow_limit)
end
