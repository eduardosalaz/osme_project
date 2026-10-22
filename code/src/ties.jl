#=
Optimistic versus pessimistic ImpD when the day-ahead clearing has ties.

Without the tie-breaking offsets, the clearing LP of Morales et al. (2014) has multiple
optima: zero-price wind, nuclear and hydro, and identical thermal units (1 and 2; 6, 7 and
11). For a given wind cap pmax the set of optimal day-ahead dispatches is a face of the
LP, F(pmax) = {x feasible : clearing cost(x) <= v*(pmax)}. The expected balancing cost
B(p) = sum_w prob_w Q_w(p) is convex in the dispatch p, so over that face

  optimistic value   min_{p in F} B(p)   one LP: the stochastic program restricted to F.
                                         This is what the KKT-based ImpD MILP computes.
  pessimistic value  max_{p in F} B(p)   maximum of a convex function over a polytope,
                                         attained at a vertex of F's projection onto the
                                         dispatch space.

The pessimistic value is what the regulator gets if the market operator breaks ties in the
worst way for the expected balancing cost. The two coincide when the face is a point.

The face is low-dimensional here (a handful of tied blocks), so its vertices are
enumerated: the LP max of c'p over the face is a vertex for every direction c, and the
coordinate directions plus a few hundred random ones find them all with overwhelming
probability (a check with twice the directions is reported). Used by scripts/run_pessimistic.jl. A bilinear formulation via
the balancing duals (max over p and duals jointly, Gurobi NonConvex) was tried first:
its incumbent agreed with the enumeration but the bound never closed.

Functions
  face_bounds(sys, pmax)        range of every block's dispatch over the face; tied blocks
  balancing_value(sys, p)       B(p) from one LP holding all scenario duals
  optimistic_inner(sys, pmax)   min of B over the face (LP)
  pessimistic_inner(sys, pmax)  max of B over the face by vertex enumeration
  check_dual(sys)               verifies the hand-written balancing dual against evaluate()
=#

using Random

const FACE_TOL = 1e-4     # $: slack on the clearing cost that defines the optimal face

"Lower-level primal plus the face constraint; returns (model, clearing, v*)."
function face_model(sys::System, pmax::AbstractVector{<:Real}; silent::Bool = true)
    clearing_optimum = clear_dayahead(sys, pmax).cost
    model = new_model(; silent)
    clearing = add_clearing!(model, sys, pmax)
    @constraint(model, clearing.cost <= clearing_optimum + FACE_TOL)
    return model, clearing, clearing_optimum
end

"""
Range [lo_k, hi_k] of every block's dispatch over the face (2B LPs). Blocks with
hi - lo < tol MW are fixed on the face; the others are the tied ones (`free`).
"""
function face_bounds(sys::System, pmax::AbstractVector{<:Real}; tol::Real = 1e-3)
    model, clearing, clearing_optimum = face_model(sys, pmax)
    n_blocks = length(sys.blocks)
    lo, hi = zeros(n_blocks), zeros(n_blocks)
    for k in 1:n_blocks
        @objective(model, Min, clearing.p[k]); optimize!(model); assert_optimal(model); lo[k] = objective_value(model)
        @objective(model, Max, clearing.p[k]); optimize!(model); assert_optimal(model); hi[k] = objective_value(model)
    end
    free = [k for k in 1:n_blocks if hi[k] - lo[k] >= tol]
    return (; lo, hi, free, vstar = clearing_optimum)
end

"""
Dual of the balancing LP of add_balancing! for scenario `scen`, with the day-ahead dispatch given
as numbers. Returns the dual objective and the dual variables.

Primal (min)                                        dual
  rup_k, rdn_k, spill_j, shed_n >= 0
  -rup_k            >= p_k - S_k                    α_k >= 0
  -rdn_k            >= -p_k                         β_k >= 0
  -sum_{k in g} rup_k >= -Rup_g                     γ_g >= 0
  -sum_{k in g} rdn_k >= -Rdn_g                     δ_g >= 0
   f_l >= -F_l,  -f_l >= -F_l                       φlo_l, φhi_l >= 0
  -spill_j >= -W_jω,  -shed_n >= -D_n               σ_j, τ_n >= 0
  balance_n: sum_{k in n}(p_k + rup_k - rdn_k) + sum_{j in n}(W_jω - spill_j) + shed_n - out_n(θ) = D_n   λ_n free
The coefficient of p_k in the dual objective, g_k = α_k - β_k - λ_n(k), is dQ_ω/dp_k.
"""
function add_balancing_dual!(model::Model, sys::System, dispatch::AbstractVector{<:Real}, scen::Int)
    n_blocks, n_wind, n_nodes = length(sys.blocks), length(sys.wind), sys.nnodes
    n_lines, n_gen = length(sys.lines), ngen(sys)
    α = @variable(model, [1:n_blocks], lower_bound = 0)
    β = @variable(model, [1:n_blocks], lower_bound = 0)
    γ = @variable(model, [1:n_gen], lower_bound = 0)
    δ = @variable(model, [1:n_gen], lower_bound = 0)
    φlo = @variable(model, [1:n_lines], lower_bound = 0)
    φhi = @variable(model, [1:n_lines], lower_bound = 0)
    σ = @variable(model, [1:n_wind], lower_bound = 0)
    τ = @variable(model, [1:n_nodes], lower_bound = 0)
    λ = @variable(model, [1:n_nodes])
    for (k, block) in enumerate(sys.blocks)
        @constraint(model, -α[k] - γ[block.gen] + λ[block.node] <= block.up)       # rup_k
        @constraint(model, -β[k] - δ[block.gen] - λ[block.node] <= -block.dn)      # rdn_k
    end
    for (j, farm) in enumerate(sys.wind)
        @constraint(model, -λ[farm.node] - σ[j] <= 0)                              # spill_j
    end
    for n in 1:n_nodes
        @constraint(model, λ[n] - τ[n] <= sys.voll)                                # shed_n
    end
    for n in 1:n_nodes                                                             # θ_n free, n != ref
        n == sys.ref && continue
        stationarity = zero(AffExpr)
        for (l, line) in enumerate(sys.lines)
            orientation = (line.from == n) - (line.to == n)
            orientation == 0 && continue
            stationarity += orientation * line.b * (φlo[l] - φhi[l] - λ[line.from] + λ[line.to])
        end
        @constraint(model, stationarity == 0)
    end
    dispatch_coefficient = [α[k] - β[k] - λ[sys.blocks[k].node] for k in 1:n_blocks]
    objective = zero(AffExpr)
    for (k, block) in enumerate(sys.blocks)
        add_to_expression!(objective, dispatch[k], dispatch_coefficient[k])
        add_to_expression!(objective, -block.size, α[k])
    end
    for g in 1:n_gen
        add_to_expression!(objective, -sys.Rup[g], γ[g]); add_to_expression!(objective, -sys.Rdn[g], δ[g])
    end
    for (l, line) in enumerate(sys.lines)
        add_to_expression!(objective, -line.cap, φlo[l]); add_to_expression!(objective, -line.cap, φhi[l])
    end
    for n in 1:n_nodes
        add_to_expression!(objective, sys.demand[n], λ[n]); add_to_expression!(objective, -sys.demand[n], τ[n])
    end
    for (j, farm) in enumerate(sys.wind)
        add_to_expression!(objective, -sys.W[j, scen], λ[farm.node]); add_to_expression!(objective, -sys.W[j, scen], σ[j])
    end
    return (; obj = objective, g = dispatch_coefficient, λ, α, β, γ, δ, φlo, φhi, σ, τ)
end

"Expected balancing cost B(p) for a fixed dispatch, from one LP holding every scenario's dual."
function balancing_value(sys::System, dispatch::AbstractVector{<:Real})
    model = new_model()
    dual_by_scen = [add_balancing_dual!(model, sys, dispatch, scen) for scen in 1:nscen(sys)]
    @objective(model, Max, sum(sys.prob[scen] * dual_by_scen[scen].obj for scen in 1:nscen(sys)))
    optimize!(model); assert_optimal(model)
    return objective_value(model)
end

"Fix the dispatch at ConvD's and check the dual balancing value against evaluate()."
function check_dual(sys::System)
    clearing = clear_dayahead(sys, forecast(sys))
    balancing_eval = evaluate(sys, clearing.p)
    dual_value = balancing_value(sys, clearing.p)
    difference = dual_value - (balancing_eval.reg + balancing_eval.lost)
    @printf("check_dual: dual %.6f, primal %.6f, difference %.2e\n", dual_value, balancing_eval.reg + balancing_eval.lost, difference)
    return abs(difference) < 1e-4
end

"Min of day-ahead cost plus expected balancing cost over the face: one LP."
function optimistic_inner(sys::System, pmax::AbstractVector{<:Real})
    model, clearing, clearing_optimum = face_model(sys, pmax)
    n_scen = nscen(sys)
    balancing_by_scen = [add_balancing!(model, sys, clearing.p, scen) for scen in 1:n_scen]
    @objective(model, Min, clearing.cost +
               sum(sys.prob[scen] * (balancing_by_scen[scen].reg + balancing_by_scen[scen].lost)
                   for scen in 1:n_scen))
    optimize!(model); assert_optimal(model)
    return (; value = objective_value(model), p = value.(clearing.p), pw = value.(clearing.pw),
            vstar = clearing_optimum)
end

"""
Vertices of the face's projection onto the tied blocks: LP maxima of c'p over the face
for the coordinate directions and `ndir` random ones. `face` is the result of
face_bounds. Returns the distinct dispatches.
"""
function face_vertices(sys::System, pmax::AbstractVector{<:Real}, face;
                       ndir::Int = 200, rng::AbstractRNG = Xoshiro(1))
    model, clearing, _ = face_model(sys, pmax)
    sizes = block_sizes(sys)
    for k in eachindex(sys.blocks)      # exact ranges as bounds: constant blocks become fixed
        set_lower_bound(clearing.p[k], max(face.lo[k] - 1e-6, 0.0))
        set_upper_bound(clearing.p[k], min(face.hi[k] + 1e-6, sizes[k]))
    end
    free = face.free
    directions = Vector{Vector{Float64}}()
    for i in eachindex(free)
        unit_vector = zeros(length(free)); unit_vector[i] = 1.0
        push!(directions, unit_vector); push!(directions, -unit_vector)
    end
    for _ in 1:ndir
        push!(directions, randn(rng, length(free)))
    end
    seen = Dict{Vector{Float64},Vector{Float64}}()
    for direction in directions
        @objective(model, Max, sum(direction[i] * clearing.p[free[i]] for i in eachindex(free)))
        optimize!(model); assert_optimal(model)
        dispatch = clamp.(value.(clearing.p), 0.0, sizes)
        key = round.(dispatch[free]; digits = 3)
        haskey(seen, key) || (seen[key] = dispatch)
    end
    return collect(values(seen))
end

"""
Max of day-ahead cost plus expected balancing cost over the face, by vertex enumeration.
Returns the value, the worst dispatch, the number of vertices, and whether a run with
twice the directions found the same maximum (a convergence check).
"""
function pessimistic_inner(sys::System, pmax::AbstractVector{<:Real}; face = face_bounds(sys, pmax),
                           ndir::Int = 200)
    if isempty(face.free)                       # unique clearing: nothing to choose
        dispatch = clear_dayahead(sys, pmax).p
        balancing = balancing_value(sys, dispatch)
        return (; value = face.vstar + balancing, p = dispatch, nvert = 1, converged = true)
    end
    vertices = face_vertices(sys, pmax, face; ndir)
    vertices_check = face_vertices(sys, pmax, face; ndir = 2ndir, rng = Xoshiro(2))
    value_of = Dict(dispatch => balancing_value(sys, dispatch) for dispatch in union(vertices, vertices_check))
    best_first = maximum(value_of[dispatch] for dispatch in vertices)
    best_check = maximum(value_of[dispatch] for dispatch in vertices_check)
    best, worst_dispatch = findmax(value_of)
    return (; value = face.vstar + best, p = worst_dispatch, nvert = length(vertices),
            converged = abs(best_first - best_check) < 1e-3)
end
