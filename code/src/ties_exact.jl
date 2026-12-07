#=
Two additions to src/ties.jl for the day-ahead clearing with ties (no tie-breaking
offsets): an exact enumeration of the vertices of the tied face, which certifies the
worst case that face_vertices only searches for, and the dispatch a pro-rata rule picks
on the face, a realistic tie-break to set next to the best and the worst case.

Include after replication.jl. Used by scripts/pessimistic_rules.jl.
=#

using LinearAlgebra

"All subsets of size r of 1:n, in lexicographic order."
function subsets(n::Int, r::Int)
    out = Vector{Vector{Int}}()
    r > n && return out
    current = collect(1:r)
    while true
        push!(out, copy(current))
        i = r
        while i >= 1 && current[i] == n - r + i
            i -= 1
        end
        i == 0 && break
        current[i] += 1
        for j in i+1:r
            current[j] = current[j-1] + 1
        end
    end
    return out
end

"""
Facets of the convex hull of full-dimensional points in R^r, as (a, b) with a'y <= b on
the hull and |a| = 1. Brute force: every r points that span a hyperplane with all other
points on one side. Meant for a handful of points in at most six dimensions.
"""
function hull_facets(points::Vector{Vector{Float64}}, r::Int; tol::Real = 1e-7)
    if r == 1
        coordinates = first.(points)
        return [([1.0], maximum(coordinates)), ([-1.0], -minimum(coordinates))]
    end
    facets = Dict{Vector{Float64}, Tuple{Vector{Float64}, Float64}}()
    for subset in subsets(length(points), r)
        base = points[subset[1]]
        spanning = permutedims(reduce(hcat, [points[i] .- base for i in subset[2:end]]))     # (r-1) x r
        kernel = nullspace(spanning; atol = 1e-9)
        size(kernel, 2) == 1 || continue                 # the r points are not in general position
        a = kernel[:, 1] ./ norm(kernel[:, 1])
        offsets = [dot(a, point .- base) for point in points]
        if all(<=(tol), offsets)
            b = dot(a, base)
        elseif all(>=(-tol), offsets)
            a = -a
            b = dot(a, base)
        else
            continue
        end
        facets[round.(vcat(a, b); digits = 6)] = (a, b)
    end
    return collect(values(facets))
end

"""
Exact vertex enumeration of the face's projection onto the tied blocks, by the convex
hull method: keep the points found so far, compute the facets of their hull, and maximise
along every facet normal over the face with one LP. If an LP reaches beyond its facet, the
maximiser is a new point and the hull is recomputed; when no LP does, the hull of the
points is the projection, because a convex set that does not go beyond any facet of a
polytope it contains is that polytope. Directions orthogonal to the affine hull of the
points are checked the same way, which finds the dimension of the projection. The loop
ends because every new point is the projection of a vertex of the face, and there are
finitely many.

face_vertices samples random directions and can miss a vertex; here the last round of
LPs certifies the result, up to `tol` MW. Returns the dispatches (every vertex, plus
possibly points on a face of the projection, which cannot change a maximum), the number
of vertices among them, the dimension of the projection and the number of LPs solved.
"""
function face_vertices_exact(sys::System, pmax::AbstractVector{<:Real}, face; tol::Real = 1e-5)
    free = face.free
    d = length(free)
    model, clearing, _ = face_model(sys, pmax)
    sizes = block_sizes(sys)
    for k in eachindex(sys.blocks)      # exact ranges as bounds: constant blocks become fixed
        set_lower_bound(clearing.p[k], max(face.lo[k] - 1e-6, 0.0))
        set_upper_bound(clearing.p[k], min(face.hi[k] + 1e-6, sizes[k]))
    end
    n_lp = 0
    function oracle(direction)
        @objective(model, Max, sum(direction[i] * clearing.p[free[i]] for i in 1:d))
        optimize!(model); assert_optimal(model)
        n_lp += 1
        return clamp.(value.(clearing.p), 0.0, sizes)
    end
    dispatches = [oracle([i == 1 ? 1.0 : 0.0 for i in 1:d])]
    n_vertices, dimension = 1, 0
    while true
        origin = dispatches[1][free]
        offsets = length(dispatches) == 1 ? zeros(d, 0) :
                  reduce(hcat, [dispatch[free] .- origin for dispatch in dispatches[2:end]])
        decomposition = svd(offsets; full = true)
        dimension = count(>(1e-4), decomposition.S)
        basis, complement = decomposition.U[:, 1:dimension], decomposition.U[:, dimension+1:end]
        "Add the maximiser along `direction` if it lies more than tol beyond `bound`."
        function try_direction(direction, bound)
            dispatch = oracle(direction)
            dot(direction, dispatch[free] .- origin) > bound + tol || return false
            any(known -> maximum(abs, known[free] .- dispatch[free]) <= 1e-7, dispatches) && return false
            push!(dispatches, dispatch)
            return true
        end
        added = false
        for normal in eachcol(complement), sign in (1.0, -1.0)      # does the projection leave the affine hull?
            if try_direction(sign .* normal, 0.0)
                added = true
                break
            end
        end
        added && continue
        dimension == 0 && break
        coordinates = [basis' * (dispatch[free] .- origin) for dispatch in dispatches]
        facets = hull_facets(coordinates, dimension)
        for (a, b) in facets                                        # every violated facet of this round adds a point
            try_direction(basis * a, b) && (added = true)
        end
        if !added
            # a point is a vertex if the normals of the facets through it span the space
            n_vertices = count(coordinates) do y
                tight = [a for (a, b) in facets if abs(dot(a, y) - b) <= 1e-5]
                !isempty(tight) && rank(reduce(hcat, tight); atol = 1e-6) == dimension
            end
            break
        end
    end
    return (; dispatches, n_vertices, dimension, n_lp)
end

"""
Max of day-ahead cost plus expected balancing cost over the face, with the vertices
enumerated exactly (face_vertices_exact). `balancing_cost(p)` gives B(p); the default
builds one LP per call, expected_balancing of a MarketPool (src/virtual.jl) is faster in
a loop.
"""
function pessimistic_exact(sys::System, pmax::AbstractVector{<:Real}; face = face_bounds(sys, pmax),
                           balancing_cost = dispatch -> balancing_value(sys, dispatch))
    if isempty(face.free)
        dispatch = clear_dayahead(sys, pmax).p
        return (; value = face.vstar + balancing_cost(dispatch), p = dispatch, n_vertices = 1, n_points = 1,
                dimension = 0, n_lp = 0)
    end
    enumeration = face_vertices_exact(sys, pmax, face)
    costs = balancing_cost.(enumeration.dispatches)
    worst = argmax(costs)
    return (; value = face.vstar + costs[worst], p = enumeration.dispatches[worst], enumeration.n_vertices,
            n_points = length(enumeration.dispatches), enumeration.dimension, enumeration.n_lp)
end

"""
The dispatch a pro-rata rule picks on the face: offers tied at the same price are accepted
in the same proportion of their size, the rule power exchanges apply to tied orders at the
clearing price. Among the tied blocks (face.free), those with equal offer prices form a
group and the QP
    min  sum over groups g and blocks k in g of (p_k / size_k - f_g)^2  +  1e-6 * clearing cost
over the face returns the dispatch with a common acceptance ratio f_g per group. Without
congestion that dispatch is on the face and the first term is zero. With congestion the
network can forbid it, and the QP returns the dispatch closest to pro rata; `deviation`
is the largest |p_k / size_k - f_g| left. The small cost term settles the quantities the
ratios leave open: the face admits the clearing optimum up to FACE_TOL dollars, so blocks
with nearly equal prices can trade a few hundredths of a MW within that slack.
"""
function prorata_dispatch(sys::System, pmax::AbstractVector{<:Real}, face)
    isempty(face.free) && return (; p = clear_dayahead(sys, pmax).p, deviation = 0.0, n_groups = 0)
    model, clearing, _ = face_model(sys, pmax)
    by_price = Dict{Float64, Vector{Int}}()
    for k in face.free
        push!(get!(by_price, round(sys.blocks[k].price; digits = 8), Int[]), k)
    end
    groups = [blocks for blocks in values(by_price) if length(blocks) > 1]
    ratio = @variable(model, [1:length(groups)], lower_bound = 0, upper_bound = 1)
    spread = zero(QuadExpr)
    for (g, blocks) in enumerate(groups), k in blocks
        add_to_expression!(spread, (clearing.p[k] / sys.blocks[k].size - ratio[g])^2)
    end
    @objective(model, Min, spread + 1e-6 * clearing.cost)
    optimize!(model); assert_optimal(model)
    dispatch = clamp.(value.(clearing.p), 0.0, block_sizes(sys))
    deviation = maximum(abs(dispatch[k] / sys.blocks[k].size - value(ratio[g]))
                        for (g, blocks) in enumerate(groups) for k in blocks; init = 0.0)
    return (; p = dispatch, deviation, n_groups = length(groups))
end

"""
The three tie-breaking rules at a cap, for a system without tie-breaking offsets: the
number of tied blocks, the best tied dispatch (LP), the pro-rata one, the worst by
directional search (a lower bound, with the check of doubling the directions) and, if
the face has at most `exact_max_free` tied blocks, the exact worst case. The brute-force
hull of face_vertices_exact is not meant for more dimensions than that.
`balancing_cost(p)` gives the expected balancing cost of a dispatch.
"""
function tie_rules(sys::System, caps::AbstractVector{<:Real}, balancing_cost; exact_max_free::Int = 8)
    face_seconds = @elapsed face = face_bounds(sys, caps)
    prorata = prorata_dispatch(sys, caps, face)
    # The face is defined by the offer cost, and the values below are built from it. Where
    # offers differ from true costs (the must-take units keep negative offers on RTS-GMLC)
    # the difference is the same for every tied dispatch, since those blocks are not tied:
    # add it once so that the values are true costs, comparable with ConvD and ImpD.
    to_true_cost = sum((block.cost - block.price) * prorata.p[k] for (k, block) in enumerate(sys.blocks))
    best = optimistic_inner(sys, caps).value + to_true_cost
    prorata_value = face.vstar + balancing_cost(prorata.p) + to_true_cost
    search_seconds = @elapsed begin
        vertices = isempty(face.free) ? [clear_dayahead(sys, caps).p] : face_vertices(sys, caps, face; ndir = 200)
        vertices_check = isempty(face.free) ? vertices : face_vertices(sys, caps, face; ndir = 400, rng = Xoshiro(2))
        worst_first = face.vstar + maximum(balancing_cost, vertices) + to_true_cost
        worst_check = face.vstar + maximum(balancing_cost, vertices_check) + to_true_cost
    end
    exact = (value = NaN, n_vertices = -1, dimension = -1, n_lp = -1)
    exact_seconds = NaN
    if length(face.free) <= exact_max_free
        exact_seconds = @elapsed exact = pessimistic_exact(sys, caps; face, balancing_cost)
    end
    return (; free_blocks = length(face.free), best, prorata = prorata_value, prorata_deviation = prorata.deviation,
            prorata_groups = prorata.n_groups, worst_search = max(worst_first, worst_check), search_vertices = length(vertices_check),
            search_stable = abs(worst_first - worst_check) < 1e-3, worst_exact = exact.value + to_true_cost, exact_vertices = exact.n_vertices,
            exact_dimension = exact.dimension, exact_lps = exact.n_lp, exact_seconds, face_seconds, search_seconds)
end
