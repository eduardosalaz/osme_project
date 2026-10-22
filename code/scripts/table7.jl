#=
Table 7 of Morales et al. (2014): profits of flexible units 1, 6, 11 and 12 at 38% wind
penetration with rho = 0.35, under ConvD, StochD and ImpD.

"Average losses" is read as the mean profit over the scenarios where it is negative,
and "probability profit < 0" as the probability of those scenarios.

Caveat: balancing prices are not unique when a unit sits at a limit, so profits depend on
which dual the solver returns. Compare signs, orders of magnitude and loss probabilities
with the paper, not exact values.

Run: julia table7.jl     (writes results/table7.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

sys::System = load_case(CASES[1], 0.38)      # rho = 0.35
units = [1, 6, 11, 12]

paper = (
    convd   = [379.8, 359.7, 724.9, 389.1],
    stochd  = [45.6, 48.4, 99.7, 64.9],
    avgloss = [-17.4, -10.9, -17.6, -11.5],
    ploss   = [0.81, 0.71, 0.71, 0.75],
    impd    = [170.2, 263.7, 531.6, 178.7],
)

stats_by_model = Dict{String,NamedTuple}()
for (name, solve_model) in (("ConvD", convd), ("StochD", stochd), ("ImpD", impd))
    log_note("== $name, Table 7 point (38%, rho = 0.35)")
    result = solve_model(sys)
    stats_by_model[name] = profit_stats(profits(sys, result).gen, sys.prob)
    @printf("%-6s expected system cost %.2f\n", name, result.total)
end

println("\nTable 7: wind penetration 38%, rho = 0.35            ours  (paper)")
function print_row(label::AbstractString, ours::AbstractVector{<:Real}, reference::AbstractVector{<:Real})
    print(rpad(label, 34))
    for (our_value, paper_value) in zip(ours, reference)
        @printf("%9.1f (%6.1f)", our_value, paper_value)
    end
    println()
end
@printf("%-34s", "Unit")
foreach(unit -> @printf("%18d", unit), units)
println()
print_row("ConvD  expected profit (\$)", stats_by_model["ConvD"].expected[units], paper.convd)
print_row("StochD expected profit (\$)", stats_by_model["StochD"].expected[units], paper.stochd)
print_row("StochD average losses (\$)", stats_by_model["StochD"].avgloss[units], paper.avgloss)
print(rpad("StochD probability profit < 0", 34))
for (our_value, paper_value) in zip(stats_by_model["StochD"].ploss[units], paper.ploss)
    @printf("%9.2f (%6.2f)", our_value, paper_value)
end
println()
print_row("ImpD   expected profit (\$)", stats_by_model["ImpD"].expected[units], paper.impd)

# All flexible units, for context: which ones actually provide balancing here
println("\nAll units, expected profit (\$) | StochD P(loss)")
for g in 1:ngen(sys)
    @printf("  unit %2d  ConvD %9.1f  StochD %9.1f  ImpD %9.1f  | %.2f\n", g,
            stats_by_model["ConvD"].expected[g], stats_by_model["StochD"].expected[g],
            stats_by_model["ImpD"].expected[g], stats_by_model["StochD"].ploss[g])
end

open(results_path("table7.csv"), "w") do io
    println(io, "unit,convd_expected,stochd_expected,stochd_avgloss,stochd_ploss,impd_expected")
    for g in 1:ngen(sys)
        println(io, join((g, stats_by_model["ConvD"].expected[g], stats_by_model["StochD"].expected[g],
                          stats_by_model["StochD"].avgloss[g], stats_by_model["StochD"].ploss[g],
                          stats_by_model["ImpD"].expected[g]), ","))
    end
end
