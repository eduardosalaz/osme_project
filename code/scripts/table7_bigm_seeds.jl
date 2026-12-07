#=
Does the default big-M formulation ever return the cap behind the paper's Table 7?

table7_inverse_cap.jl found that the conventional auction with 258 MW cleared at bus 5 and
bus 7 saturated (438 MW on the base seed) reproduces the paper's four ImpD profits, at a
cost 4.5% above our optimum. On the base seed the default big-M formulation, the form the
paper uses, returns our optimum with the tie-breaking offsets, and without them a cap on
the same branch as the fitted one, (205, 438) MW, with the optimal total. Here the
Table 7 point (38%, rho = 0.35) is solved on all five scenario seeds with
    SOS1                the exact reference
    big-M, default      the paper's form at Gurobi's default tolerances
    indicator           Gurobi's indicator constraints, which leak the same way
each with and without the tie-breaking offsets. For every run: the wind the MILP cleared,
its objective, the cost of re-clearing the market at that wind, the four profits of the
re-cleared market, and their largest relative distance to the paper's.

A run "lands on the paper's branch" if it saturates bus 7, i.e. clears there what the
auction clears with bus 7 uncapped, and it "reproduces the paper" if in addition the four
profits are within 10% of the paper's.

Run: julia table7_bigm_seeds.jl           (writes results/table7_bigm_seeds.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const SEEDS = [2014, 1, 2, 3, 4]
const PENETRATION = 0.38
const UNITS = [1, 6, 11, 12]
const PAPER = [170.2, 263.7, 531.6, 178.7]
const FORMULATIONS = [(:sos1, "SOS1"), (:bigM, "big-M default"), (:indicator, "indicator")]

out = open(results_path("table7_bigm_seeds.csv"), "w")
println(out, "seed,tiebreak,formulation,wind5,wind7,total_wind,bus7_saturation,milp_obj,reclear_offer_total,milp_minus_reclear,",
        "cost,cost_above_sos1,profit_u1,profit_u6,profit_u11,profit_u12,max_rel_to_paper,on_paper_branch,seconds")
@printf("%4s %-5s %-14s %7s %7s %7s | %9s %9s %7s | %8s %7s | %7s %7s %7s %7s | %6s %s\n", "seed", "ties", "formulation",
        "wind5", "wind7", "sat7", "MILP", "re-clear", "leak", "cost", "+SOS1", "u1", "u6", "u11", "u12", "maxrel", "branch")
for seed in SEEDS, tiebreak in (true, false)
    sys = load_rts24(joinpath(SCEN_DIR, "wind_rho35_seed$seed.csv"); penetration = PENETRATION, tiebreak)
    # what the auction clears at bus 7 when bus 7 is not capped and bus 5 clears nothing more than needed:
    # the network's limit there, which defines the branch of the fitted cap
    saturation7 = clear_dayahead(sys, [0.0, wind_caps(sys)[2]]).pw[2]
    sos1_cost = NaN
    for (compl, name) in FORMULATIONS
        log_note("== seed $seed, tiebreak $tiebreak, $name, Table 7 point")
        seconds = @elapsed milp = impd_milp(sys; compl)
        caps = clamp.(milp.pw, 0.0, wind_caps(sys))
        clearing = clear_dayahead(sys, caps)
        result = make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
        expected = (profits(sys, result).gen * sys.prob)[UNITS]
        max_rel = maximum(abs.(expected .- PAPER) ./ PAPER)
        compl == :sos1 && (sos1_cost = result.total)
        on_branch = result.pw[2] >= saturation7 - 1.0
        leak = milp.obj - result.offer_total
        @printf("%4d %-5s %-14s %7.1f %7.1f %7.1f | %9.2f %9.2f %7.2f | %8.1f %7.1f | %7.1f %7.1f %7.1f %7.1f | %6.2f %s\n",
                seed, tiebreak ? "off" : "tied", name, result.pw..., saturation7, milp.obj, result.offer_total, leak,
                result.total, result.total - sos1_cost, expected..., max_rel, on_branch ? "paper's" : "")
        println(out, join((seed, tiebreak, name, result.pw..., sum(result.pw), saturation7, milp.obj, result.offer_total, leak,
                           result.total, result.total - sos1_cost, expected..., max_rel, on_branch, seconds), ","))
        flush(out)
    end
end
close(out)
println("\n'ties' column: off = tie-breaking offsets on (unique auction), tied = no offsets.")
println("Wrote table7_bigm_seeds.csv")
