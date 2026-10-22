#=
Energy-only settlement of Section 2.4: what every participant earns in every scenario.
=#

"""
Profit of every market participant in every scenario under the energy-only settlement
of Section 2.4: payment = λD * day-ahead energy + λB_ω * balancing energy, minus the true
production cost of the energy actually produced. `result` is the record returned by
convd, stochd or impd. Returns (gen = G x S, wind = J x S).
Balancing prices are often non-unique (a unit at a limit), so profits inherit that.
"""
function profits(sys::System, result)
    n_scen, n_gen, n_wind = nscen(sys), ngen(sys), length(sys.wind)
    profit_gen, profit_wind = zeros(n_gen, n_scen), zeros(n_wind, n_scen)
    for scen in 1:n_scen, (k, block) in enumerate(sys.blocks)
        regulation = result.rblk[k, scen]
        profit_gen[block.gen, scen] += result.λD[block.node] * result.p[k] +
                                      result.λB[block.node, scen] * regulation -
                                      block.cost * (result.p[k] + regulation)
    end
    for scen in 1:n_scen, (j, farm) in enumerate(sys.wind)       # wind: zero production cost
        balancing_energy = sys.W[j, scen] - result.pw[j] - result.spill[j, scen]
        profit_wind[j, scen] = result.λD[farm.node] * result.pw[j] +
                               result.λB[farm.node, scen] * balancing_energy
    end
    return (; gen = profit_gen, wind = profit_wind)
end

"""
Expected profit, mean profit given a loss, and probability of a loss, per row of a
participants x scenarios profit matrix.
"""
function profit_stats(profit::AbstractMatrix{<:Real}, prob::AbstractVector{<:Real}; tol::Real = 1e-6)
    expected = profit * prob
    loss_prob = [sum(prob[scen] for scen in axes(profit, 2) if profit[g, scen] < -tol; init = 0.0)
                 for g in axes(profit, 1)]
    avg_loss = [loss_prob[g] > 0 ?
                sum(prob[scen] * profit[g, scen] for scen in axes(profit, 2) if profit[g, scen] < -tol) / loss_prob[g] :
                0.0
                for g in axes(profit, 1)]
    return (; expected, avgloss = avg_loss, ploss = loss_prob)
end
