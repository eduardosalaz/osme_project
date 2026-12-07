#=
Table 7 of Morales et al. (2014) over several scenario seeds: expected profit of every
unit under ConvD, StochD and ImpD at 38% penetration with rho = 0.35, plus the StochD
loss statistics and the ImpD wind caps, for the base draw (seed 2014) and seeds 1 to 4.

The paper's scenarios are one draw, so the spread across seeds is the sampling noise
any comparison with its Table 7 has to allow for. Profits are split into the day-ahead
margin, sum_k (lambda_D - c_k) p_k, and the balancing margin, the rest.

Run: julia table7_seeds.jl            (writes results/table7_seeds.csv)
     julia table7_seeds.jl 2014 7 8   (chosen seeds)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "scenarios.jl"))

const SEEDS = isempty(ARGS) ? [2014, 1, 2, 3, 4] : parse.(Int, ARGS)
const PENETRATION = 0.38
const RHO = 0.35
const UNITS = [1, 6, 11, 12]

"Day-ahead and balancing margin of every unit, expected, in dollars."
function margins(sys::System, result)
    dayahead, balancing = zeros(ngen(sys)), zeros(ngen(sys))
    for (k, block) in enumerate(sys.blocks)
        dayahead[block.gen] += (result.λD[block.node] - block.cost) * result.p[k]
        for scen in 1:nscen(sys)
            balancing[block.gen] += sys.prob[scen] * (result.λB[block.node, scen] - block.cost) * result.rblk[k, scen]
        end
    end
    return dayahead, balancing
end

rows = NamedTuple[]
for seed in SEEDS
    sys = seed == 2014 ? load_case(CASES[1], PENETRATION) :
          load_rts24(scenario_file(RHO, seed); penetration = PENETRATION)
    for (name, solve_model) in (("ConvD", convd), ("StochD", stochd), ("ImpD", impd))
        log_note("== seed $seed, $name, Table 7 point ($(100PENETRATION)%, rho = $RHO)")
        result = solve_model(sys)
        stats = profit_stats(profits(sys, result).gen, sys.prob)
        dayahead, balancing = margins(sys, result)
        caps = name == "ImpD" ? result.pmax : fill(NaN, 2)
        for g in 1:ngen(sys)
            push!(rows, (; seed, model = name, unit = g, cost = result.total, expected = stats.expected[g],
                         dayahead = dayahead[g], balancing = balancing[g], avgloss = stats.avgloss[g],
                         ploss = stats.ploss[g], cap5 = caps[1], cap7 = caps[2]))
        end
        @printf("seed %4d %-6s cost %8.1f", seed, name, result.total)
        name == "ImpD" && @printf("  cap %6.1f %6.1f", caps...)
        println()
    end
end

open(results_path("table7_seeds.csv"), "w") do io
    println(io, "seed,model,unit,cost,expected,dayahead,balancing,avgloss,ploss,cap5,cap7")
    for r in rows
        println(io, join((r.seed, r.model, r.unit, r.cost, r.expected, r.dayahead, r.balancing, r.avgloss, r.ploss,
                          r.cap5, r.cap7), ","))
    end
end

println("\nExpected profit over seeds $(SEEDS): base [min, max]")
for name in ("ConvD", "StochD", "ImpD"), g in UNITS
    values = [r.expected for r in rows if r.model == name && r.unit == g]
    base = first(r.expected for r in rows if r.model == name && r.unit == g && r.seed == SEEDS[1])
    @printf("  %-6s unit %2d  %7.1f  [%7.1f, %7.1f]\n", name, g, base, minimum(values), maximum(values))
end
println("\nStochD loss probability over seeds, units $(UNITS): [min, max]")
for g in UNITS
    values = [r.ploss for r in rows if r.model == "StochD" && r.unit == g]
    @printf("  unit %2d  [%.2f, %.2f]\n", g, minimum(values), maximum(values))
end
println("wrote results/table7_seeds.csv")
