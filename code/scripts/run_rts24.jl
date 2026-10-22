#=
24-bus case study of Morales et al. (2014), Section 3.2: expected cost of ConvD, StochD
and ImpD against wind penetration (Figs. 2a, 2b and 3).

Needs data/ (scripts/build_data.jl) and the base scenario files (scripts/make_scenarios.jl).
Run: julia run_rts24.jl            (writes results/results_rts24.csv)
     julia run_rts24.jl quick      (one point per case, to check the setup first)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const QUICK = "quick" in ARGS

out_csv = open(results_path(QUICK ? "results_rts24_quick.csv" : "results_rts24.csv"), "w")
println(out_csv, "case,penetration,capacity_per_farm_MW,convd,stochd,impd,impd_wind_bus5,impd_wind_bus7,impd_milp_obj,milp_minus_reclear,impd_seconds")

for case in CASES
    println("\n== $(case.label)")
    @printf("  %5s %8s %10s %10s %10s %16s %7s\n", "pen", "C (MW)", "ConvD", "StochD", "ImpD", "ImpD wind", "t (s)")
    for penetration in (QUICK ? [case.quick_pen] : case.pens)
        log_note("== $(case.label), penetration $penetration")
        sys = load_case(case, penetration)
        conv_result = convd(sys)
        stoch_result = stochd(sys)
        seconds = @elapsed impd_result = impd(sys)
        @printf("  %5.3f %8.1f %10.2f %10.2f %10.2f %7.1f %8.1f %7.1f\n",
                penetration, sys.wind[1].cap, conv_result.total, stoch_result.total, impd_result.total,
                impd_result.pmax[1], impd_result.pmax[2], seconds)
        # Sanity: StochD is the efficiency bound, ImpD can never be worse than ConvD.
        stoch_result.total <= impd_result.total + 1e-6 || @warn "StochD above ImpD at pen=$penetration"
        impd_result.total <= conv_result.total + 1e-6 || @warn "ImpD above ConvD at pen=$penetration"
        # The MILP minimizes the offer cost (with tie-break offsets); compare like with like.
        milp_gap = impd_result.milp_obj - impd_result.offer_total
        abs(milp_gap) <= 1e-3 || @warn "ImpD MILP and re-clear differ by $milp_gap at pen=$penetration"
        println(out_csv, join((case.label, penetration, sys.wind[1].cap, conv_result.total, stoch_result.total,
                               impd_result.total, impd_result.pmax[1], impd_result.pmax[2],
                               impd_result.milp_obj, milp_gap, seconds), ","))
        flush(out_csv)
    end
end
close(out_csv)
println("\nDone.")
