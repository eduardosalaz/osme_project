#=
Refines the pessimistic ImpD cap where it matters: the points of
results/results_pessimistic.csv where the worst tie-break of the optimistic cap costs
more than BAND_MIN dollars above the best one. There the grid search of
run_pessimistic.jl is too coarse (at Fig. 3, 30% the baseline cap beat every grid cap).

For each such point a pattern search minimizes the pessimistic value over the cap,
starting from the best grid cap, the optimistic cap and the baseline cap: step along
each search direction, keep the first improvement, halve the step when none improves,
stop below STEP_MIN MW. Without congestion only the total wind cap matters, so the
search runs along the line of caps proportional to the forecast; with congestion it
moves each farm's cap separately. A pattern search finds a local minimum; the three
starts and the convex-looking profiles make a miss unlikely, but it is not a proof.

Run: julia refine_pessimistic.jl      (writes results/pessimistic_refined.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const BAND_MIN = 5.0        # $: refine where pess - opt at the optimistic cap exceeds this
const STEP_START = 20.0     # MW
const STEP_MIN = 0.25       # MW

rows = read_csv(results_path("results_pessimistic.csv"))
targets = filter(row -> num(row["impd_opt_pess"]) - num(row["impd_opt"]) > BAND_MIN, rows)
isempty(targets) && (println("no point with a band wider than $BAND_MIN \$"); exit())

"""
Returns (evaluate, cache): evaluate(cap) gives the pessimistic and optimistic value at a
cap, cached on the cap rounded to 0.01 MW.
"""
function make_evaluator(sys::System)
    cache = Dict{Tuple{Float64,Float64},NamedTuple}()
    function evaluate_cap(cap::AbstractVector{<:Real})
        key = (round(cap[1]; digits = 2), round(cap[2]; digits = 2))
        get!(cache, key) do
            face = face_bounds(sys, cap)
            (; pess = pessimistic_inner(sys, cap; face).value, opt = optimistic_inner(sys, cap).value)
        end
    end
    return evaluate_cap, cache
end

"""
Pattern search of the pessimistic value from `start` along `directions`, with the cap
kept in [0, installed]. Returns the best cap and its value.
"""
function pattern_search(evaluate_cap, start::AbstractVector{<:Real}, directions::AbstractVector,
                        installed::AbstractVector{<:Real})
    cap = clamp.(start, 0.0, installed)
    cap_value = evaluate_cap(cap).pess
    step::Float64 = STEP_START
    while step >= STEP_MIN
        improved = false
        for direction in directions
            candidate = clamp.(cap .+ step .* direction, 0.0, installed)
            candidate == cap && continue
            candidate_value = evaluate_cap(candidate).pess
            if candidate_value < cap_value - 1e-6
                cap, cap_value, improved = candidate, candidate_value, true
                break
            end
        end
        improved || (step /= 2)
    end
    return cap, cap_value
end

out_csv = open(results_path("pessimistic_refined.csv"), "w")
println(out_csv, "case,penetration,impd_opt,impd_opt_pess,grid_cap5,grid_cap7,grid_pess,refined_cap5,refined_cap7,refined_pess,refined_opt,evaluations,seconds")
println("Pessimistic cap refinement (worst-case cost of the cap that minimizes the worst case)")
@printf("  %-24s %5s | %9s %9s | %15s %9s | %15s %9s %9s | %5s %6s\n",
        "case", "pen", "ImpD-o", "ImpD-p", "grid cap", "grid-p", "refined cap", "ref-p", "ref-o", "evals", "s")
for row in targets
    case = CASES[findfirst(c -> c.label == row["case"], CASES)]
    penetration = num(row["penetration"])
    t_start = time()
    sys = load_case(case, penetration; tiebreak = false)
    evaluate_cap, cache = make_evaluator(sys)
    installed = wind_caps(sys)
    directions = if case.congested
        [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
    else
        along_forecast = forecast(sys) ./ sum(forecast(sys))
        [along_forecast, -along_forecast]
    end
    starts = [[num(row["cap_pess5"]), num(row["cap_pess7"])],
              [num(row["cap_opt5"]), num(row["cap_opt7"])],
              [num(row["cap_base5"]), num(row["cap_base7"])]]
    best = (cap = starts[1], pess = Inf)
    for start in starts
        all(isfinite, start) || continue
        cap, cap_value = pattern_search(evaluate_cap, start, directions, installed)
        cap_value < best.pess && (best = (cap = cap, pess = cap_value))
    end
    refined = evaluate_cap(best.cap)
    seconds = time() - t_start
    @printf("  %-24s %5.3f | %9.2f %9.2f | %6.1f / %6.1f %9.2f | %6.1f / %6.1f %9.2f %9.2f | %5d %6.0f\n",
            case.label, penetration, num(row["impd_opt"]), num(row["impd_opt_pess"]),
            num(row["cap_pess5"]), num(row["cap_pess7"]), num(row["impd_pess_grid"]),
            best.cap..., refined.pess, refined.opt, length(cache), seconds)
    println(out_csv, join((case.label, penetration, row["impd_opt"], row["impd_opt_pess"], row["cap_pess5"], row["cap_pess7"],
                           row["impd_pess_grid"], best.cap..., refined.pess, refined.opt, length(cache), seconds), ","))
    flush(out_csv)
end
close(out_csv)
println("Wrote ", results_path("pessimistic_refined.csv"))
