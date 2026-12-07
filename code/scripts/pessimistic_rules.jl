#=
Tie-breaking of the day-ahead auction as a parameter of ImpD, on the 24-bus sweep without
tie-breaking offsets. Completes scripts/run_pessimistic.jl and refine_pessimistic.jl.

For a wind cap, the tied dispatches form a face of the clearing LP, and three rules pick
a dispatch on it:
  best      the tied dispatch of lowest expected cost: one LP (what the KKT-based MILP of
            the paper assumes)
  pro rata  tied offers accepted in proportion to their size (src/ties_exact.jl), the
            rule an exchange would apply
  worst     the tied dispatch of highest expected cost. It is a vertex of the face, and
            here the vertices are enumerated exactly (face_vertices_exact), so the value
            is the true worst case; the directional search of run_pessimistic.jl gave a
            lower bound, repeated here from results/results_pessimistic.csv for comparison.

At every sweep point the three values are computed at
  the forecast (ConvD)
  the optimistic ImpD cap, i.e. the cap the paper's MILP returns
and, where the rule matters at that cap (its value exceeds the best by more than BAND_MIN
dollars),
  the cap that a pattern search finds for the worst case, and the one it finds for pro rata.
The pattern search is a local method on a non-convex function of the cap: its result is an
upper bound on the best value achievable under the rule, not a certified optimum. A lower
bound is free: no cap can do better under any rule than the optimistic ImpD value. Where
the search is skipped, the optimistic cap is therefore within BAND_MIN dollars of the best
cap for the rule.

Run: julia pessimistic_rules.jl             all three cases
     julia pessimistic_rules.jl fig3        one case by its file stem
Writes results/pessimistic_rules_<case>.csv.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))        # MarketPool, for fast balancing costs
include(joinpath(@__DIR__, "..", "src", "ties_exact.jl"))

const WANTED = ARGS
const BAND_MIN = 1.0        # $: search for a rule's own cap where the rule costs more than this at the optimistic cap
const STEP_START = 20.0     # MW
const STEP_MIN = 0.25       # MW

previous = Dict((row["case"], num(row["penetration"])) => row for row in read_csv(results_path("results_pessimistic.csv")))

"evaluate(cap) -> worst (exact), pro rata, face statistics; cached on the cap rounded to 0.01 MW."
function make_evaluator(sys::System, pool::MarketPool)
    cache = Dict{Tuple{Float64,Float64},NamedTuple}()
    balancing_cost(dispatch) = expected_balancing(pool, dispatch)
    function evaluate_cap(cap::AbstractVector{<:Real})
        key = (round(cap[1]; digits = 2), round(cap[2]; digits = 2))
        get!(cache, key) do
            face = face_bounds(sys, cap)
            worst = pessimistic_exact(sys, cap; face, balancing_cost)
            prorata = prorata_dispatch(sys, cap, face)
            (; pess = worst.value, prorata = face.vstar + balancing_cost(prorata.p), deviation = prorata.deviation,
             nfree = length(face.free), worst.n_vertices, worst.n_points, worst.dimension, worst.n_lp)
        end
    end
    return evaluate_cap, cache
end

"Pattern search of `objective(cap)` from `start` along `directions`, caps kept in [0, installed]."
function pattern_search(objective, start::AbstractVector{<:Real}, directions::AbstractVector,
                        installed::AbstractVector{<:Real})
    cap = clamp.(start, 0.0, installed)
    cap_value = objective(cap)
    step::Float64 = STEP_START
    while step >= STEP_MIN
        improved = false
        for direction in directions
            candidate = clamp.(cap .+ step .* direction, 0.0, installed)
            candidate == cap && continue
            candidate_value = objective(candidate)
            if candidate_value < cap_value - 1e-6
                cap, cap_value, improved = candidate, candidate_value, true
                break
            end
        end
        improved || (step /= 2)
    end
    return cap, cap_value
end

for case in CASES
    (isempty(WANTED) || case.file in WANTED) || continue
    out = open(results_path("pessimistic_rules_$(case.file).csv"), "w")
    println(out, "case,penetration,stochd,",
            "convd_best,convd_prorata,convd_worst,convd_worst_search,convd_vertices,",
            "cap_opt5,cap_opt7,impd_best,impd_prorata,impd_worst,impd_worst_search,",
            "free_blocks,dimension,vertices,points,lps,prorata_deviation,",
            "pess_cap5,pess_cap7,pess_worst,pess_best,pess_prorata,pess_searched,",
            "pr_cap5,pr_cap7,pr_prorata,pr_best,pr_worst,pr_searched,evaluations,seconds")
    println("\n== $(case.label), no tie-breaking offsets: best | pro rata | worst (exact) [worst by search]")
    @printf("  %5s | %-36s | %-36s %-9s | %-26s | %-26s\n", "pen", "ConvD", "ImpD at the optimistic cap", "dim/vert",
            "worst-case cap: worst, best", "pro-rata cap: pro rata, best")
    for penetration in case.pens
        t_start = time()
        row = previous[(case.label, penetration)]
        sys = load_case(case, penetration; tiebreak = false)
        pool = MarketPool(sys)
        evaluate_cap, cache = make_evaluator(sys, pool)
        best_at(cap) = optimistic_inner(sys, cap).value
        installed = wind_caps(sys)

        convd_values = evaluate_cap(forecast(sys))
        cap_opt = [num(row["cap_opt5"]), num(row["cap_opt7"])]
        impd_values = evaluate_cap(cap_opt)
        impd_best = num(row["impd_opt"])

        directions = if case.congested
            [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]]
        else
            along_forecast = forecast(sys) ./ sum(forecast(sys))
            [along_forecast, -along_forecast]
        end
        starts = filter(start -> all(isfinite, start),
                        [cap_opt, [num(row["cap_pess5"]), num(row["cap_pess7"])], [num(row["cap_base5"]), num(row["cap_base7"])]])
        "Best cap for a rule by pattern search from the three starts, or the optimistic cap if the rule costs little there."
        function rule_cap(field::Symbol)
            getfield(impd_values, field) - impd_best > BAND_MIN || return cap_opt, false
            best_cap, best_value = cap_opt, getfield(impd_values, field)
            for start in starts
                cap, cap_value = pattern_search(cap -> getfield(evaluate_cap(cap), field), start, directions, installed)
                cap_value < best_value - 1e-6 && ((best_cap, best_value) = (cap, cap_value))
            end
            return best_cap, true
        end
        pess_cap, pess_searched = rule_cap(:pess)
        pr_cap, pr_searched = rule_cap(:prorata)
        pess_values, pr_values = evaluate_cap(pess_cap), evaluate_cap(pr_cap)
        pess_best = pess_searched ? best_at(pess_cap) : impd_best
        pr_best = pr_searched ? best_at(pr_cap) : impd_best
        seconds = time() - t_start

        @printf("  %5.3f | %8.1f %8.1f %8.1f [%8.1f] | %8.1f %8.1f %8.1f [%8.1f] %d/%-2d %4s | %8.1f %8.1f %-8s | %8.1f %8.1f %-8s (%.0f s)\n",
                penetration, num(row["convd_opt"]), convd_values.prorata, convd_values.pess, num(row["convd_pess"]),
                impd_best, impd_values.prorata, impd_values.pess, num(row["impd_opt_pess"]),
                impd_values.dimension, impd_values.n_vertices, impd_values.deviation > 1e-6 ? "dev" : "",
                pess_values.pess, pess_best, pess_searched ? "searched" : "",
                pr_values.prorata, pr_best, pr_searched ? "searched" : "", seconds)
        impd_values.pess < num(row["impd_opt_pess"]) - 1e-3 &&
            @warn "exact worst case below the directional search at $(case.label), $penetration"
        println(out, join((case.label, penetration, row["stochd"],
                           row["convd_opt"], convd_values.prorata, convd_values.pess, row["convd_pess"], convd_values.n_vertices,
                           cap_opt..., impd_best, impd_values.prorata, impd_values.pess, row["impd_opt_pess"],
                           impd_values.nfree, impd_values.dimension, impd_values.n_vertices, impd_values.n_points,
                           impd_values.n_lp, impd_values.deviation,
                           pess_cap..., pess_values.pess, pess_best, pess_values.prorata, pess_searched,
                           pr_cap..., pr_values.prorata, pr_best, pr_values.pess, pr_searched,
                           length(cache), seconds), ","))
        flush(out)
    end
    close(out)
end
println("\nWrote pessimistic_rules_<case>.csv")
