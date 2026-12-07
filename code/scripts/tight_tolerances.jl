#=
Tightening Gurobi's tolerances instead of changing the formulation: the bilevel MILP of
ImpD with IntFeasTol = FeasibilityTol = 1e-9 against the default tolerances, for the
big-M, indicator and SOS1 formulations, at the congested case at 32.5% (where an earlier
version of the code stopped at a wrong solution with the tight tolerances) and at the
three points where big-M leaks at default tolerances (Table tab:leak of the report).
For each run: the MILP status and objective (priced with the tie-break offsets), the
re-clear of the market at the wind the MILP cleared at the same prices, and the
re-clear's cost at the true prices, as every other reported cost.

Run: julia tight_tolerances.jl      (writes results/tight_tolerances.csv and .log)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
using JuMP

points = [(CASES[3], 0.325), (CASES[1], 0.45), (CASES[1], 0.25), (CASES[3], 0.225)]
tolerances = [("default", Dict{String, Any}()),
              ("1e-9", Dict{String, Any}("IntFeasTol" => 1e-9, "FeasibilityTol" => 1e-9))]
gurobi_log!(results_path("gurobi_tight_tolerances.txt"))

out = open(results_path("tight_tolerances.csv"), "w")
println(out, "case,penetration,formulation,tolerances,status,milp_obj,reclear_offer_total,reclear_total,",
        "milp_minus_reclear,wind5,wind7,seconds")
for (case, penetration) in points, compl in (:bigM, :indicator, :sos1), (tag, params) in tolerances
    sys = load_case(case, penetration)
    local milp, seconds
    try
        seconds = @elapsed milp = impd_milp(sys; compl, params, time_limit = 600.0)
    catch err
        println(out, join((case.label, penetration, compl, tag, "no solution", NaN, NaN, NaN, NaN, NaN, NaN, NaN), ","))
        @printf("%s %.3f %-10s tolerances %-7s: no solution (%s)\n",
                case.label, penetration, compl, tag, sprint(showerror, err))
        continue
    end
    caps = clamp.(milp.pw, 0.0, wind_caps(sys))
    clearing = clear_dayahead(sys, caps)
    reclear = make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
    status = string(milp.status)
    println(out, join((case.label, penetration, compl, tag, status, milp.obj, reclear.offer_total, reclear.total,
                       milp.obj - reclear.offer_total, caps[1], caps[2], seconds), ","))
    flush(out)
    @printf("%s %.3f %-10s tolerances %-7s: %-12s MILP %9.2f | re-clear %9.2f (true prices %9.2f) | wind (%.1f, %.1f) | %6.1f s\n",
            case.label, penetration, compl, tag, status, milp.obj, reclear.offer_total, reclear.total,
            caps[1], caps[2], seconds)
end
close(out)
println("Wrote tight_tolerances.csv")
