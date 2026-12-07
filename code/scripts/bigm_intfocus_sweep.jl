#=
The big-M formulation of ImpD with Gurobi's IntegralityFocus = 1 over the whole sweep
(the 35 points of Figs. 2a, 2b and 3, base seed), against the SOS1 results of
results/results_rts24.csv. compare_formulations.jl showed at the three worst points that
IntegralityFocus closes the leak of the default big-M; this script checks whether that
holds at every point: same MILP objective, same cleared wind, zero re-clear gap.

Run: julia bigm_intfocus_sweep.jl        (writes results/bigm_intfocus_sweep.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

sos1 = Dict((row["case"], num(row["penetration"])) =>
            (obj = num(row["impd_milp_obj"]), total = num(row["impd"]),
             cap5 = num(row["impd_wind_bus5"]), cap7 = num(row["impd_wind_bus7"]))
            for row in read_csv(results_path("results_rts24.csv")))

out = open(results_path("bigm_intfocus_sweep.csv"), "w")
println(out, "case,penetration,milp_obj,reclear_offer_total,reclear_gap,cap5,cap7,sos1_obj,sos1_cap5,sos1_cap7,obj_minus_sos1,seconds")
n_points, n_leak, n_differ = 0, 0, 0
for case in CASES
    println("\n== ", case.label)
    @printf("  %5s %10s %10s %8s %7s %7s | %10s %7s %7s | %6s\n",
            "pen", "MILP", "re-clear", "gap", "cap5", "cap7", "SOS1 obj", "cap5", "cap7", "t (s)")
    for penetration in case.pens
        global n_points, n_leak, n_differ
        sys = load_case(case, penetration)
        log_note("== $(case.label), penetration $penetration, bigM + IntegralityFocus")
        seconds = @elapsed milp = impd_milp(sys; compl = :bigM, params = Dict{String, Any}("IntegralityFocus" => 1))
        caps = clamp.(milp.pw, 0.0, wind_caps(sys))
        clearing = clear_dayahead(sys, caps)
        balancing_eval = evaluate(sys, clearing.p)
        reclear = clearing.cost + balancing_eval.reg + balancing_eval.lost      # offer accounting, like the MILP
        gap = milp.obj - reclear
        ref = sos1[(case.label, penetration)]
        leak = abs(gap) > 1e-3
        differ = abs(milp.obj - ref.obj) > 1e-3
        n_points += 1; n_leak += leak; n_differ += differ
        @printf("  %5.3f %10.2f %10.2f %8.3f %7.1f %7.1f | %10.2f %7.1f %7.1f | %6.1f%s%s\n",
                penetration, milp.obj, reclear, gap, caps[1], caps[2], ref.obj, ref.cap5, ref.cap7, seconds,
                leak ? "  LEAK" : "", differ ? "  DIFFERS FROM SOS1" : "")
        println(out, join((case.label, penetration, milp.obj, reclear, gap, caps[1], caps[2],
                           ref.obj, ref.cap5, ref.cap7, milp.obj - ref.obj, seconds), ","))
        flush(out)
    end
end
close(out)
@printf("\n%d points: re-clear gap above 1e-3 at %d, MILP objective differs from SOS1 by more than 1e-3 at %d\n",
        n_points, n_leak, n_differ)
