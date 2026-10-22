#=
Same 24-bus sweep as run_rts24.jl, but with the tie-breaking offsets switched off
(tiebreak = false in load_rts24): must-take units, wind farms and identical thermal
blocks all keep their original, equal offers.

Expected consequences (see load_rts24):
  - the day-ahead clearing LP is degenerate, so ConvD's dispatch among tied offers is
    whatever the solver returns;
  - ImpD's KKT reformulation lets the upper level pick the tie-break that suits it
    (optimistic bilevel), so the MILP objective can be lower than the cost of
    re-clearing the market with the same wind cap. The column milp_minus_reclear
    measures that gap; with offsets it is ~0.

Writes results/results_rts24_notiebreak.csv and, if results/results_rts24.csv exists,
prints the difference against it. The baseline file is never modified.
Run: julia run_rts24_notiebreak.jl          (full sweep)
     julia run_rts24_notiebreak.jl quick    (one point per case)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
using Logging

const QUICK = "quick" in ARGS

"Baseline results (with tie-breaking) keyed by (case label, penetration), or nothing."
function read_baseline(path::AbstractString)
    isfile(path) || return nothing
    baseline = Dict{Tuple{String,Float64},NamedTuple}()
    for row in read_csv(path)
        baseline[(row["case"], num(row["penetration"]))] =
            (convd = num(row["convd"]), stochd = num(row["stochd"]), impd = num(row["impd"]),
             w5 = num(row["impd_wind_bus5"]), w7 = num(row["impd_wind_bus7"]))
    end
    return baseline
end
baseline = read_baseline(results_path("results_rts24.csv"))

outfile = results_path(QUICK ? "results_rts24_notiebreak_quick.csv" : "results_rts24_notiebreak.csv")
out_csv = open(outfile, "w")
println(out_csv, "case,penetration,capacity_per_farm_MW,convd,stochd,impd,impd_wind_bus5,impd_wind_bus7,impd_milp_obj,milp_minus_reclear,impd_seconds,convd_minus_base,stochd_minus_base,impd_minus_base,impd_milp_minus_base")

n_gap_points = 0     # points where the MILP objective and the re-clear differ
for case in CASES
    println("\n== $(case.label)  (no tie-breaking)")
    @printf("  %5s %10s %10s %10s %10s %9s %16s | %9s %9s %9s\n",
            "pen", "ConvD", "StochD", "ImpD", "MILP obj", "MILP-recl", "ImpD wind", "dConvD", "dStochD", "dImpD")
    for penetration in (QUICK ? [case.quick_pen] : case.pens)
        log_note("== $(case.label), penetration $penetration, no tie-breaking")
        sys = load_case(case, penetration; tiebreak = false)
        conv_result = convd(sys)
        stoch_result = stochd(sys)
        # impd warns when the MILP and the re-clear disagree; count instead of printing each.
        local impd_result
        seconds = @elapsed impd_result = with_logger(SimpleLogger(devnull)) do
            impd(sys)
        end
        milp_gap = impd_result.milp_obj - impd_result.offer_total      # equal to impd_result.total here: no offsets
        abs(milp_gap) > 1e-3 && (global n_gap_points += 1)
        base = baseline === nothing ? nothing : get(baseline, (case.label, penetration), nothing)
        delta = base === nothing ? (NaN, NaN, NaN, NaN) :
                (conv_result.total - base.convd, stoch_result.total - base.stochd,
                 impd_result.total - base.impd, impd_result.milp_obj - base.impd)
        @printf("  %5.3f %10.2f %10.2f %10.2f %10.2f %9.2f %7.1f %8.1f | %9.2f %9.2f %9.2f\n",
                penetration, conv_result.total, stoch_result.total, impd_result.total, impd_result.milp_obj,
                milp_gap, impd_result.pmax[1], impd_result.pmax[2], delta[1], delta[2], delta[3])
        stoch_result.total <= impd_result.milp_obj + 1e-6 || @warn "StochD above ImpD MILP at pen=$penetration"
        println(out_csv, join((case.label, penetration, sys.wind[1].cap, conv_result.total, stoch_result.total,
                               impd_result.total, impd_result.pmax[1], impd_result.pmax[2], impd_result.milp_obj,
                               milp_gap, seconds, delta...), ","))
        flush(out_csv)
    end
end
close(out_csv)

println("\nPoints where the ImpD MILP objective differs from the re-cleared market by more than 1e-3 \$: $n_gap_points")
println("Wrote $outfile")
