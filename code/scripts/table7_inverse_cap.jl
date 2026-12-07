#=
Table 7 of Morales et al. (2014), the different-cap test: is there a wind cap
(p_W^max at buses 5 and 7) for which the conventional auction, settled at the solver's
duals, reproduces the paper's four ImpD profits (170.2, 263.7, 531.6, 178.7 $ for units
1, 6, 11, 12) at 38%, rho = 0.35?

A grid over the two caps, then a pattern search from the best grid points down to 1 MW.
Distance = root-mean-square relative error over the four units. For the best caps, the
profit ranges over all valid duals (src/dualrange.jl) say whether the paper's vector
could be matched with some other dual choice at that cap.

Run: julia table7_inverse_cap.jl [quick]     (writes results/table7_inverse_cap.csv)

Result (2026-10-29, results/table7_inverse_cap.log): cap (257.7, >= 438) MW, where the auction
clears (257.7, 438), gives 170.9, 267.4, 534.4, 179.1 $ against the paper's 170.2, 263.7, 531.6,
178.7 (rms relative error 0.8%), at a cost of 1929.76 $ against 1847.21 at our optimal cap
(473.8, 169.2). Prices at that cap are unique too. Without tie-break offsets the optimum itself is
not unique: (205, 438) MW has the same cost and profits as (473.8, 169.2), the same 643 MW total.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "dualrange.jl"))

const QUICK = "quick" in ARGS
sys::System = load_case(CASES[1], 0.38)      # rho = 0.35, base seed
units = [1, 6, 11, 12]
paper = [170.2, 263.7, 531.6, 178.7]
caps_installed = wind_caps(sys)
n_eval = Ref(0)

"Conventional auction at the cap, balanced and settled; profits of all units and the cost."
function evaluate_cap(cap::AbstractVector{<:Real})
    n_eval[] += 1
    clearing = clear_dayahead(sys, cap)
    result = make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
    expected = profits(sys, result).gen * sys.prob
    return (; cap = collect(Float64, cap), total = result.total, expected, result)
end
distance(expected::AbstractVector{<:Real}) = sqrt(sum(((expected[units] .- paper) ./ paper) .^ 2) / length(units))

rows = []
record!(point) = (push!(rows, (; point.cap, point.total, point.expected, dist = distance(point.expected))); rows[end])

# 1. grid
n_grid = QUICK ? 6 : 21
grid5 = range(0, caps_installed[1]; length = n_grid)
grid7 = range(0, caps_installed[2]; length = n_grid)
@printf("Grid %d x %d over caps [0, %.1f] x [0, %.1f] MW\n", n_grid, n_grid, caps_installed[1], caps_installed[2])
seconds = @elapsed for c5 in grid5, c7 in grid7
    record!(evaluate_cap([c5, c7]))
end
@printf("  %d evaluations in %.0f s\n", length(rows), seconds)

# 2. pattern search from the five best grid points
sort!(rows; by = row -> row.dist)
starts = [row.cap for row in rows[1:min(5, length(rows))]]
step0 = (grid5[2] - grid5[1]) / 2
best_overall = rows[1]
for start in starts
    global best_overall
    center, best = start, record!(evaluate_cap(start))
    step = step0
    while step >= (QUICK ? 5.0 : 1.0)
        improved = false
        for (d5, d7) in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (1, -1), (-1, 1), (-1, -1))
            cap = clamp.(center .+ step .* [d5, d7], 0.0, caps_installed)
            candidate = record!(evaluate_cap(cap))
            if candidate.dist < best.dist - 1e-9
                best, center, improved = candidate, cap, true
            end
        end
        improved || (step /= 2)
    end
    best.dist < best_overall.dist && (best_overall = best)
end

# 3. report
sort!(rows; by = row -> row.dist)
own = impd(sys)
own_point = record!(evaluate_cap(own.pmax))
@printf("\n%d evaluations. Paper's ImpD profits: %s\n", n_eval[], join(paper, ", "))
@printf("Our ImpD cap (%.1f, %.1f): cost %.2f, profits %s, distance %.3f\n", own.pmax[1], own.pmax[2], own_point.total,
        join([@sprintf("%.1f", v) for v in own_point.expected[units]], ", "), own_point.dist)
println("\nBest caps by distance to the paper's four ImpD profits (rms relative error):")
@printf("  %8s %8s %9s %8s   %s\n", "cap5", "cap7", "cost", "dist", "profits of units 1, 6, 11, 12")
shown = []
for row in rows
    any(r -> maximum(abs.(r.cap .- row.cap)) < 0.5, shown) && continue     # skip near-duplicates
    push!(shown, row)
    @printf("  %8.1f %8.1f %9.2f %8.3f   %s\n", row.cap[1], row.cap[2], row.total, row.dist,
            join([@sprintf("%.1f", v) for v in row.expected[units]], ", "))
    length(shown) >= 10 && break
end

# 4. at the best caps, could another choice of duals match the paper exactly?
nodes = unique(node_of(sys, g) for g in units)
println("\nProfit ranges over all valid duals at the best caps (paper's value inside the box?):")
for row in shown[1:min(3, length(shown))]
    point = evaluate_cap(row.cap)
    ranges = dual_ranges(sys, row.cap, point.result.p, nodes)
    profit = profit_ranges(sys, point.result, ranges)
    @printf("  cap (%.1f, %.1f):\n", row.cap[1], row.cap[2])
    for (i, g) in enumerate(units)
        inside = profit.lo_all[g] - 1e-3 <= paper[i] <= profit.hi_all[g] + 1e-3
        @printf("    unit %2d  solver %7.1f  valid [%7.1f, %7.1f]  paper %6.1f  %s\n", g, profit.solver[g],
                profit.lo_all[g], profit.hi_all[g], paper[i], inside ? "inside" : "outside")
    end
end

open(results_path("table7_inverse_cap.csv"), "w") do io
    println(io, "cap5,cap7,cost,dist,profit_u1,profit_u6,profit_u11,profit_u12")
    for row in rows
        println(io, join((row.cap[1], row.cap[2], row.total, row.dist, row.expected[units]...), ","))
    end
end
println("\nWrote table7_inverse_cap.csv")
