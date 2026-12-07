#=
Robustness of the inverse-cap result of table7_inverse_cap.jl across scenario seeds.

On the base seed, the conventional auction with the wind cap (257.7 MW at bus 5, bus 7
unconstrained) reproduces the paper's four ImpD profits of Table 7 to within 1.4%. A
fitted cap absorbs some of the base seed's sampling noise, so here the same cap is
evaluated, unchanged, on the other four scenario seeds at the same point (38%,
rho = 0.35). If the profits stay near the paper's there too, the match is a property
of the cap and not of the fit. Our ImpD optimum of every seed is given for comparison.

Run: julia table7_cap_seeds.jl            (writes results/table7_cap_seeds.csv)
     julia table7_cap_seeds.jl 2014 7 8   (chosen seeds)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "scenarios.jl"))

const SEEDS = isempty(ARGS) ? [2014, 1, 2, 3, 4] : parse.(Int, ARGS)
const PENETRATION = 0.38
const RHO = 0.35
const CAP5 = 257.652                      # fitted on the base seed (results/table7_inverse_cap.log)
const UNITS = [1, 6, 11, 12]
const PAPER = [170.2, 263.7, 531.6, 178.7]

"Conventional auction at the cap, balanced and settled: expected profit of every unit and the cost."
function evaluate_cap(sys::System, cap::AbstractVector{<:Real})
    clearing = clear_dayahead(sys, cap)
    result = make_result(sys, clearing.cost, clearing.p, clearing.pw, clearing.λ, evaluate(sys, clearing.p))
    return (; expected = profits(sys, result).gen * sys.prob, total = result.total, pw = result.pw)
end
distance(expected) = sqrt(sum(((expected[UNITS] .- PAPER) ./ PAPER) .^ 2) / length(UNITS))

println("Paper's ImpD profits of units 1, 6, 11, 12: ", join(PAPER, ", "))
@printf("\n%5s %8s %8s %9s %9s %6s | %-30s | %9s %7s %7s\n",
        "seed", "cap5", "wind7", "cost", "ImpD opt", "+%", "profits of units 1, 6, 11, 12", "max rel", "rms", "order")
out = open(results_path("table7_cap_seeds.csv"), "w")
println(out, "seed,cap5,cleared7,cost,impd_cost,profit_u1,profit_u6,profit_u11,profit_u12,maxrel,rms,paper_order")
for seed in SEEDS
    sys = seed == 2014 ? load_case(CASES[1], PENETRATION) :
          load_rts24(scenario_file(RHO, seed); penetration = PENETRATION)
    cap = [CAP5, wind_caps(sys)[2]]
    at_cap = evaluate_cap(sys, cap)
    log_note("== seed $seed, ImpD at the Table 7 point")
    opt = impd(sys)
    expected = at_cap.expected[UNITS]
    maxrel = maximum(abs.(expected .- PAPER) ./ PAPER)
    same_order = sortperm(expected) == sortperm(PAPER)
    @printf("%5d %8.1f %8.1f %9.2f %9.2f %6.1f | %6.1f, %6.1f, %6.1f, %6.1f  | %8.1f%% %6.3f %7s\n",
            seed, cap[1], at_cap.pw[2], at_cap.total, opt.total, 100(at_cap.total / opt.total - 1),
            expected..., 100maxrel, distance(at_cap.expected), same_order ? "yes" : "no")
    println(out, join((seed, cap[1], at_cap.pw[2], at_cap.total, opt.total, expected..., maxrel,
                       distance(at_cap.expected), same_order), ","))
end
close(out)
println("\nWrote table7_cap_seeds.csv")
