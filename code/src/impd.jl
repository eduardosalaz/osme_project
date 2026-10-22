#=
ImpD: the bilevel model (4) of the paper as a single-level MILP, plus a brute-force check.

The lower level (the conventional clearing with wind capped at pmax) is replaced by its
KKT conditions. The complementarity conditions can be written in several ways; SOS1 is
the default because it is the only one that was exact on the 24-bus case (see
impd_milp). After the MILP, `impd` re-clears the market with the chosen cap and
evaluates it, so the reported cost never depends on the MILP's tolerances.
=#

"""
Complementarity 0 <= x  ⟂  y >= 0, with x <= xub and y <= yub known bounds.
  :indicator (default)  binary + two Gurobi indicator constraints, no big-M; this is
                        what AMPL's `complements` becomes for Gurobi via MP
  :sos1                 SOS1 set on (x, y): Gurobi branches on "one of them is zero",
                        no binaries and no big-M
  :bigM                 Fortuny-Amat and McCarl (1981), the form used in the paper
"""
function complementarity!(model::Model, x, y, xub::Real, yub::Real, mode::Symbol)
    if mode == :sos1
        slack_x = @variable(model, lower_bound = 0)
        slack_y = @variable(model, lower_bound = 0)
        @constraint(model, slack_x == x)
        @constraint(model, slack_y == y)
        @constraint(model, [slack_x, slack_y] in SOS1())
        return nothing
    end
    z = @variable(model, binary = true)          # z = 1: x may be positive, y = 0
    if mode == :indicator
        @constraint(model, z => {y <= 0})
        @constraint(model, !z => {x <= 0})
    elseif mode == :bigM
        @constraint(model, x <= xub * z)
        @constraint(model, y <= yub * (1 - z))
    else
        error("unknown complementarity mode $mode")
    end
    return z
end

"""
Single-level MILP for ImpD: lower-level clearing replaced by its KKT conditions.

Formulation (compl), as tested on the 24-bus case against a re-clear of the market
(scripts/compare_formulations.jl):
  :sos1 (default)   exact: the MILP's day-ahead dispatch equals the clearing LP's optimum
  :indicator        leaks: Gurobi turns indicators into big-M using the dual bounds, and a
                    binary at 1 - IntFeasTol then lets complementarity be violated by about
                    Md * IntFeasTol (0.05 \$/MWh). Gaps of up to 59 \$ and wrong caps.
  :bigM             the paper's form; same leak
  :strongduality    correct (matches :sos1) but the bound closes very slowly
Gurobi's default tolerances are used on purpose: IntFeasTol = FeasibilityTol = 1e-9 made
it stop at a wrong "optimal" solution on the 24-bus case (Fig. 3, 32.5%: 3552 vs true
3235). With SOS1 no big-M multiplies the tolerances, and the tie-break offsets (1e-4)
are well above 1e-6.

Md bounds the lower-level duals. With :sos1 it is not needed and defaults to Inf, so
the default formulation has no hand-picked constant: nothing can be cut off (verified
on the 24-bus sweep: identical objectives and caps with Md = 5e3 and Md = Inf, a few
seconds slower). :bigM and :indicator need a finite Md and there is no cheap a priori
bound on nodal prices in a congested DC network, so the paper's kind of choice is
unavoidable there; the re-clear in `impd` and the `maxdual` warning are the guards.
"""
function impd_milp(sys::System; compl::Symbol = :sos1, Md::Real = (compl == :sos1 ? Inf : 5e3),
                   gap::Real = 1e-7, silent::Bool = true, time_limit::Real = Inf,
                   log_file::AbstractString = "")
    n_blocks, n_wind, n_nodes, n_lines = length(sys.blocks), length(sys.wind), sys.nnodes, length(sys.lines)
    n_scen = nscen(sys)
    log_note("ImpD MILP ($compl): $n_blocks blocks, $n_scen scenarios, wind capacity " *
             "$(round.(wind_caps(sys); digits = 1)) MW, forecast $(round.(forecast(sys); digits = 1)) MW")
    model = new_model(; silent, log = isempty(log_file))     # an explicit log_file replaces the script log
    set_attribute(model, "MIPGap", gap)
    isfinite(time_limit) && set_attribute(model, "TimeLimit", time_limit)
    # Keep SOS1 sets as SOS1: converting them to big-M (Gurobi's default when bounds
    # allow) brings back the tolerance leak that broke the indicator formulation.
    compl == :sos1 && set_attribute(model, "PreSOS1BigM", 0)
    if !isempty(log_file)
        set_attribute(model, "LogFile", log_file)
        set_attribute(model, "LogToConsole", silent ? 0 : 1)
        set_attribute(model, "OutputFlag", 1)
    end
    installed = wind_caps(sys)

    pmax = @variable(model, [j in 1:n_wind], lower_bound = 0, upper_bound = installed[j])
    clearing = add_clearing!(model, sys, pmax)                       # lower-level primal feasibility

    # lower-level duals (bounded by Md only when a big-M formulation needs it)
    λ   = @variable(model, [1:n_nodes], lower_bound = -Md, upper_bound = Md)  # day-ahead prices
    μup = @variable(model, [1:n_blocks], lower_bound = 0, upper_bound = Md)   # block capacity
    ρ   = @variable(model, [1:n_wind], lower_bound = 0, upper_bound = Md)     # p_W <= pmax
    μhi = @variable(model, [1:n_lines], lower_bound = 0, upper_bound = Md)    # f <= F
    μlo = @variable(model, [1:n_lines], lower_bound = 0, upper_bound = Md)    # -f <= F

    # stationarity / dual feasibility (reduced costs must be >= 0 for x >= 0 variables)
    reduced_cost_p = [sys.blocks[k].price - λ[sys.blocks[k].node] + μup[k] for k in 1:n_blocks]
    reduced_cost_w = [sys.wind[j].price - λ[sys.wind[j].node] + ρ[j] for j in 1:n_wind]
    @constraint(model, [k in 1:n_blocks], reduced_cost_p[k] >= 0)
    @constraint(model, [j in 1:n_wind], reduced_cost_w[j] >= 0)
    for n in 1:n_nodes                                          # angles are free, so = 0
        n == sys.ref && continue
        stationarity = zero(AffExpr)
        for (l, line) in enumerate(sys.lines)
            orientation = (line.from == n) - (line.to == n)
            orientation == 0 && continue
            stationarity += orientation * line.b * (λ[line.from] - λ[line.to] + μhi[l] - μlo[l])
        end
        @constraint(model, stationarity == 0)
    end

    if compl == :strongduality
        # Lower-level optimality via strong duality: primal cost <= dual objective
        # (weak duality gives >=, so this forces equality). The dual objective of the
        # clearing LP is  sum λ_n D_n - sum μup_k S_k - sum ρ_j pmax_j - sum (μhi_l + μlo_l) F_l,
        # where ρ_j * pmax_j is bilinear: the paper's equation (10). No binaries; Gurobi
        # handles the nonconvex products by spatial branch-and-bound.
        set_attribute(model, "NonConvex", 2)
        dual_objective = sum(λ[n] * sys.demand[n] for n in 1:n_nodes) -
                         sum(μup[k] * sys.blocks[k].size for k in 1:n_blocks) -
                         sum((μhi[l] + μlo[l]) * sys.lines[l].cap for l in 1:n_lines) -
                         sum(ρ[j] * pmax[j] for j in 1:n_wind)
        @constraint(model, clearing.cost <= dual_objective)
    else
        # complementarity: (variable or slack, its multiplier or reduced cost)
        Mrc = 3Md   # reduced costs combine up to three bounded terms
        for k in 1:n_blocks
            block_size = sys.blocks[k].size
            complementarity!(model, clearing.p[k], reduced_cost_p[k], block_size, Mrc, compl)   # p = 0 or rc = 0
            complementarity!(model, μup[k], block_size - clearing.p[k], Md, block_size, compl)  # μup = 0 or block full
        end
        for j in 1:n_wind
            complementarity!(model, clearing.pw[j], reduced_cost_w[j], installed[j], Mrc, compl)
            complementarity!(model, ρ[j], pmax[j] - clearing.pw[j], Md, installed[j], compl)
        end
        for (l, line) in enumerate(sys.lines)
            limit = line.cap
            complementarity!(model, μhi[l], limit - clearing.f[l], Md, 2limit, compl)
            complementarity!(model, μlo[l], limit + clearing.f[l], Md, 2limit, compl)
        end
    end

    # upper level: day-ahead cost + expected balancing cost
    balancing_by_scen = [add_balancing!(model, sys, clearing.p, scen) for scen in 1:n_scen]
    @objective(model, Min, clearing.cost +
               sum(sys.prob[scen] * (balancing_by_scen[scen].reg + balancing_by_scen[scen].lost)
                   for scen in 1:n_scen))
    optimize!(model)
    status = termination_status(model)
    if status == TIME_LIMIT && primal_status(model) == FEASIBLE_POINT
        @warn "ImpD ($compl): time limit reached; returning best solution, bound " *
              "$(objective_bound(model)), incumbent $(objective_value(model))"
    else
        assert_optimal(model)
    end

    dual_values = vcat(abs.(value.(λ)), value.(μup), value.(ρ), value.(μhi), value.(μlo))
    maxdual = maximum(dual_values; init = 0.0)
    maxdual > 0.9Md && @warn "ImpD: a dual is at $(round(maxdual)) of big-M $Md; increase Md and re-solve"
    return (; pmax = value.(pmax), pw = value.(clearing.pw), p = value.(clearing.p),
            obj = objective_value(model), maxdual, status = termination_status(model))
end

"""
ImpD: solve the MILP, then re-clear the market and evaluate it. The re-clear uses the
wind actually cleared in the MILP as the cap: when the MILP's cap is not binding (two
zero-price farms can tie), its value is arbitrary, while the cleared amount is not.
"""
function impd(sys::System; kw...)
    milp = impd_milp(sys; kw...)
    caps = clamp.(milp.pw, 0.0, wind_caps(sys))
    clearing = clear_dayahead(sys, caps)
    result = make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
    if abs(result.offer_total - milp.obj) > 1e-5 * max(1.0, abs(milp.obj))
        @warn "ImpD: MILP objective $(milp.obj) but re-cleared market gives $(result.offer_total). " *
              "Likely ties in the lower level (equal offer prices); the MILP picks the " *
              "tie-break that suits the upper level."
    end
    return merge(result, (; pmax = caps, pmax_milp = milp.pmax, milp_obj = milp.obj, maxdual = milp.maxdual))
end

"Brute-force ImpD check: evaluate ConvD with every cap combination on the given grids."
function impd_grid(sys::System, grids::AbstractVector)
    best_total::Float64 = Inf
    best_pmax = Float64[]
    for cap_tuple in Iterators.product(grids...)
        pmax = collect(Float64, cap_tuple)
        clearing = clear_dayahead(sys, pmax)
        balancing_eval = evaluate(sys, clearing.p)
        total = clearing.cost + balancing_eval.reg + balancing_eval.lost
        if total < best_total
            best_total, best_pmax = total, pmax
        end
    end
    return (; total = best_total, pmax = best_pmax)
end
