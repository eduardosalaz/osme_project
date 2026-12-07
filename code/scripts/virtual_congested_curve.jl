#=
The congested 24-bus case: the set of price-consistent caps of the restricted version of
virtual bidding, located by bisection.

scripts/virtual_bidding.jl evaluates a 21 x 21 grid of the two caps and reports the grid
point of smallest load-weighted gap, which on a coarse grid is one arbitrary point near
the set of consistent caps. With two caps and one condition (load-weighted λD = E[λB])
that set is a curve, and the cost varies along it. Here the curve is traced:
  - for each of N_LINES values of the cap at bus 5, the cap at bus 7 is scanned on
    N_SCAN points and every sign change of the gap interval is bisected to TOL MW;
  - the same with the roles of the buses exchanged, so that parts of the curve parallel
    to either axis are found.
A point found is either a cap pair whose gap interval contains zero, or the midpoint of a
bracket of TOL MW across which the gap changes sign. In the second case the gap jumps
across zero at a kink of the price curves inside the bracket; at the kink itself zero is
a valid gap, and the stored point is within TOL MW of it, on one side, so its own
interval need not contain zero. The cost is continuous, so the cost of the stored point
is that of the kink to within TOL MW times the slope. Reported per penetration: the number of consistent points found, the cheapest and
the dearest of them against ImpD and ConvD, and, at the cheapest, the nodal gap intervals
at the two wind buses, which show how far a load-weighted zero is from a nodal one.

Run: julia virtual_congested_curve.jl             all penetrations
     julia virtual_congested_curve.jl part=2/3    every third penetration, starting at the second
Writes results/virtual_congested_curve[_partK].csv (summary) and
results/virtual_congested_points[_partK].csv (every consistent point).
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))

const N_LINES = 41
const N_SCAN = 21
const TOL = 0.05          # MW
const PART = let chosen = filter(arg -> startswith(arg, "part="), ARGS)
    isempty(chosen) ? (1, 1) : Tuple(parse.(Int, split(split(chosen[1], "=")[2], "/")))
end
const SUFFIX = PART == (1, 1) ? "" : "_part$(PART[1])"
gurobi_log!(results_path("gurobi_virtual_congested_curve$(SUFFIX).txt"))

case = CASES[3]
reference = Dict(num(row["penetration"]) => row for row in read_csv(results_path("results_rts24.csv")) if row["case"] == case.label)

"Consistent points along a line of caps `caps_at(t)`, t in [0, 1]: scan, then bisect every sign change."
function consistent_on_line(point_at, caps_at)
    ts = range(0, 1; length = N_SCAN)
    signs = [gap_sign(point_at(caps_at(t))) for t in ts]
    found = Vector{Vector{Float64}}()
    length_MW = maximum(abs.(caps_at(1.0) .- caps_at(0.0)))
    for i in eachindex(ts)
        signs[i] == 0 && push!(found, caps_at(ts[i]))
        (i < length(ts) && signs[i] * signs[i+1] < 0) || continue
        a, b = ts[i], ts[i+1]
        while (b - a) * length_MW > TOL
            mid = (a + b) / 2
            s = gap_sign(point_at(caps_at(mid)))
            if s == 0
                a = b = mid
            elseif s == signs[i]
                a = mid
            else
                b = mid
            end
        end
        push!(found, caps_at((a + b) / 2))      # within TOL of the jump of the gap across zero
    end
    return found
end

summary = open(results_path("virtual_congested_curve$(SUFFIX).csv"), "w")
println(summary, "penetration,stochd,convd,impd,impd_cap5,impd_cap7,n_points,cheapest_cost,cheapest_cap5,cheapest_cap7,",
        "cheapest_gap_lo,cheapest_gap_hi,dearest_cost,cheapest_minus_impd,cheapest_minus_convd,",
        "gap5_lo,gap5_hi,gap7_lo,gap7_hi,evaluations,seconds")
points_out = open(results_path("virtual_congested_points$(SUFFIX).csv"), "w")
println(points_out, "penetration,cap5,cap7,q_cleared,total,gap_lo,gap_hi")
@printf("%5s | %8s %8s | %6s | %-26s %9s %9s | %8s | %-17s %-17s | %s\n", "pen", "ConvD", "ImpD", "points", "cheapest consistent caps",
        "cost", "- ImpD", "dearest", "gap at bus 5", "gap at bus 7", "s")
for (index, penetration) in enumerate(case.pens)
    (index - PART[1]) % PART[2] == 0 || continue
    t_start = time()
    sys = load_case(case, penetration)
    pool = MarketPool(sys)
    cache = Dict{Tuple{Float64, Float64}, NamedTuple}()
    point_at(caps) = get!(() -> market_point(pool, caps; check = false), cache, (round(caps[1]; digits = 3), round(caps[2]; digits = 3)))
    installed = wind_caps(sys)
    found = Vector{Vector{Float64}}()
    for fixed in range(0, 1; length = N_LINES)
        append!(found, consistent_on_line(point_at, t -> [fixed * installed[1], t * installed[2]]))
        append!(found, consistent_on_line(point_at, t -> [t * installed[1], fixed * installed[2]]))
    end
    ref = reference[penetration]
    impd_cost, convd_cost = num(ref["impd"]), num(ref["convd"])
    if isempty(found)
        @printf("%5.3f | %8.1f %8.1f | no consistent point found\n", penetration, convd_cost, impd_cost)
        println(summary, join((penetration, ref["stochd"], convd_cost, impd_cost, ref["impd_wind_bus5"], ref["impd_wind_bus7"], 0,
                               fill(NaN, 12)..., length(cache), time() - t_start), ","))
        continue
    end
    found_points = point_at.(found)
    for (caps, point) in zip(found, found_points)
        println(points_out, join((penetration, caps..., point.q, point.total, point.gap_lo, point.gap_hi), ","))
    end
    cheapest, dearest = argmin([point.total for point in found_points]), argmax([point.total for point in found_points])
    best_caps, best = found[cheapest], found_points[cheapest]
    # nodal gap intervals at the two wind buses, at the cheapest consistent caps
    nodal = map(sys.wind) do farm
        weights = zeros(sys.nnodes); weights[farm.node] = 1.0
        pool.weights = weights
        point = market_point(pool, best_caps; check = false)
        (point.gap_lo, point.gap_hi)
    end
    pool.weights = sys.demand ./ sum(sys.demand)
    seconds = time() - t_start
    @printf("%5.3f | %8.1f %8.1f | %6d | %7.1f / %7.1f %8s %9.1f %9.1f | %8.1f | [%7.2f,%7.2f] [%7.2f,%7.2f] | %.0f\n", penetration,
            convd_cost, impd_cost, length(found), best_caps..., "", best.total, best.total - impd_cost, found_points[dearest].total,
            nodal[1]..., nodal[2]..., seconds)
    println(summary, join((penetration, ref["stochd"], convd_cost, impd_cost, ref["impd_wind_bus5"], ref["impd_wind_bus7"], length(found),
                           best.total, best_caps..., best.gap_lo, best.gap_hi, found_points[dearest].total, best.total - impd_cost,
                           best.total - convd_cost, nodal[1]..., nodal[2]..., length(cache), seconds), ","))
    flush(summary); flush(points_out); flush(stdout)
end
close(summary); close(points_out)
println("Wrote virtual_congested_curve$(SUFFIX).csv and virtual_congested_points$(SUFFIX).csv")
