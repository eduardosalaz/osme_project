#=
Tie-breaking on the RTS-GMLC case: does the tie analysis of the 24-bus study scale to 73
buses, and how much do the rules matter there? Run after scripts/run_gmlc.jl and, for the
final ImpD caps, scripts/gmlc_final.jl: the caps are those of
results/solutions_gmlc<suffix>/costs.csv where that file exists, otherwise the best caps of
the cap search in results/gmlc_summary<suffix>.csv.

Without the offsets that make thermal offers and wind farms distinct (the must-take
priority is kept, see load_gmlc), at the forecast (ConvD) and at the best caps found for
ImpD: the number of tied blocks, the cost under the best tied dispatch, the pro-rata one
and the worst one, the last by directional search (a lower bound) and by the exact
enumeration of src/ties_exact.jl where the face has at most EXACT_MAX_FREE tied blocks.

Run: julia gmlc_ties.jl              (writes results/gmlc_ties.csv)
     julia gmlc_ties.jl load=0.9     (the tight variant, results/gmlc_ties_load90.csv)
     julia gmlc_ties.jl nopriority   (also without the must-take priority, so zero-price
                                      hydro ties with wind; results/gmlc_ties_nopriority.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))
include(joinpath(@__DIR__, "..", "src", "ties_exact.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc.jl"))

const EXACT_MAX_FREE = 8
const LOAD_FACTOR = let chosen = filter(arg -> startswith(arg, "load="), ARGS)
    isempty(chosen) ? 0.6 : parse(Float64, split(chosen[1], "=")[2])
end
const PRIORITY = !("nopriority" in ARGS)     # keep the must-take priority over wind (ASSUMPTIONS 25)
const SUFFIX = (LOAD_FACTOR == 0.6 ? "" : @sprintf("_load%02d", round(Int, 100LOAD_FACTOR))) *
               (PRIORITY ? "" : "_nopriority")
const INPUT_SUFFIX = LOAD_FACTOR == 0.6 ? "" : @sprintf("_load%02d", round(Int, 100LOAD_FACTOR))
gurobi_log!(results_path("gurobi_gmlc_ties$(SUFFIX).txt"))

out = open(results_path("gmlc_ties$(SUFFIX).csv"), "w")
println(out, "penetration,caps,free_blocks,best,prorata,prorata_deviation,prorata_groups,worst_search,search_vertices,search_stable,",
        "worst_exact,exact_vertices,exact_dimension,exact_lps,exact_seconds,face_seconds,search_seconds")
final_path = joinpath(RESULTS_DIR, "solutions_gmlc$(INPUT_SUFFIX)", "costs.csv")
final_caps = isfile(final_path) ? Dict(num(row["penetration"]) => parse.(Float64, split(row["caps"], "/"))
                                       for row in read_csv(final_path) if row["design"] == "ImpD") : Dict{Float64, Vector{Float64}}()
for row in read_csv(results_path("gmlc_summary$(INPUT_SUFFIX).csv"))
    penetration = num(row["penetration"])
    sys = load_gmlc(; penetration, load_factor = LOAD_FACTOR, tiebreak = false, must_take_priority = PRIORITY)
    pool = MarketPool(sys)
    balancing_cost(dispatch) = expected_balancing(pool, dispatch)
    best_caps = get(final_caps, penetration, parse.(Float64, split(row["search_caps"], "/")))
    for (label, caps) in (("forecast", forecast(sys)), ("best caps", best_caps))
        rules = tie_rules(sys, caps, balancing_cost; exact_max_free = EXACT_MAX_FREE)
        println(out, join((penetration, label, rules.free_blocks, rules.best, rules.prorata, rules.prorata_deviation, rules.prorata_groups,
                           rules.worst_search, rules.search_vertices, rules.search_stable, rules.worst_exact, rules.exact_vertices,
                           rules.exact_dimension, rules.exact_lps, rules.exact_seconds, rules.face_seconds, rules.search_seconds), ","))
        @printf("%.3f %-9s: %2d tied blocks, %d price groups | best %.1f, pro rata %.1f, worst by search %.1f (%d vertices, %s) | exact: %s\n",
                penetration, label, rules.free_blocks, rules.prorata_groups, rules.best, rules.prorata, rules.worst_search, rules.search_vertices,
                rules.search_stable ? "stable" : "NOT stable when the directions are doubled",
                isnan(rules.worst_exact) ? "not attempted, more than $EXACT_MAX_FREE tied blocks" :
                @sprintf("%.1f, %d vertices, dimension %d, %d LPs, %.1f s", rules.worst_exact, rules.exact_vertices, rules.exact_dimension,
                         rules.exact_lps, rules.exact_seconds))
        flush(out)
    end
end
close(out)
println("Wrote gmlc_ties$(SUFFIX).csv")
