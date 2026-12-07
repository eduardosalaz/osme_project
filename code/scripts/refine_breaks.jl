#=
Breaking points of Morales et al. (2014), Figs. 2a, 2b and 3, on a fine grid.

Hypothesis from robustness.jl: the paper's dashed lines (38%, 33%, 22%) mark where ConvD's
expected cost stops decreasing, not where it separates from StochD. This script evaluates
ConvD and StochD (ImpD is not needed) every 0.5 percentage points around each paper value,
for every seed, and reports three definitions:
  - first local minimum of ConvD (first point lower than its left neighbour and not higher
    than its right one)
  - global minimum of ConvD within the window
  - first penetration where ConvD exceeds StochD by 5% (linear interpolation)

Uses the scenario files in data/scenarios/ written by robustness.jl (generates them if missing).

Run:  julia -t auto refine_breaks.jl              seeds 2014 1 2 3 4
      julia -t auto refine_breaks.jl 2014 7       chosen seeds
Output: results/refine_points.csv, results/refine_breaks.csv and a summary (with chosen
        seeds the files end in _seeds_<list>).
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "scenarios.jl"))
using Statistics

const SEEDS = isempty(ARGS) ? [2014, 1, 2, 3, 4] : parse.(Int, ARGS)
const BREAK_REL = 0.05
# runs on chosen seeds write to their own files, never over the full ones
const SUFFIX = SEEDS == [2014, 1, 2, 3, 4] ? "" : "_seeds_" * join(SEEDS, "_")

windows = Dict("Fig2a rho=0.35" => 0.330:0.005:0.420,
               "Fig2b rho=0.75" => 0.280:0.005:0.370,
               "Fig3 rho=0.75 congested" => 0.150:0.005:0.270)
# (label, rho, congested, penetrations, paper breaking point)
cases = [(case.label, case.rho, case.congested, collect(windows[case.label]), case.paper_break) for case in CASES]

"Penetration (%) of the first interior point lower than its left neighbour and not above its right one."
function first_local_min(pens::AbstractVector{<:Real}, cost::AbstractVector{<:Real})
    for i in 2:length(cost)-1
        cost[i] < cost[i-1] && cost[i] <= cost[i+1] && return 100pens[i]
    end
    return NaN
end

points_csv = open(results_path("refine_points$(SUFFIX).csv"), "w")
println(points_csv, "seed,case,penetration,convd,stochd")
breaks_csv = open(results_path("refine_breaks$(SUFFIX).csv"), "w")
println(breaks_csv, "seed,case,first_local_min,global_min_in_window,convd_5pct_above_stochd")
breaks_by_case = Dict{String,Vector{NTuple{3,Float64}}}()

for seed in SEEDS
    println("\n=== seed $seed")
    for (label, rho, congested, penetrations, paper_break) in cases
        scenario_path = scenario_file(rho, seed; verbose = false)
        conv_cost, stoch_cost = Float64[], Float64[]
        for penetration in penetrations
            sys = load_rts24(scenario_path; penetration, congested)
            push!(conv_cost, convd(sys).total)
            push!(stoch_cost, stochd(sys).total)
            println(points_csv, join((seed, label, penetration, conv_cost[end], stoch_cost[end]), ","))
        end
        flush(points_csv)
        breaks = (first_local_min(penetrations, conv_cost), 100penetrations[argmin(conv_cost)],
                  rel_break(penetrations, conv_cost, stoch_cost; rel = BREAK_REL))
        push!(get!(breaks_by_case, label, NTuple{3,Float64}[]), breaks)
        println(breaks_csv, join((seed, label, breaks...), ","))
        @printf("  %-26s first local min %5.1f   min in window %5.1f   5%% above StochD %5.1f   (paper %d)\n",
                label, breaks[1], breaks[2], breaks[3], paper_break)
    end
end
close(points_csv); close(breaks_csv)

println("\n================ SUMMARY (seeds: ", join(SEEDS, ", "), "), mean [min, max] in %")
for (label, _, _, penetrations, paper_break) in cases
    per_seed = breaks_by_case[label]
    @printf("\n  %s   (paper %d, window %.1f to %.1f)\n", label, paper_break, 100penetrations[1], 100penetrations[end])
    for (k, name) in enumerate(("first local min of ConvD", "global min of ConvD in window",
                                "ConvD 5% above StochD"))
        values_k = filter(!isnan, [breaks[k] for breaks in per_seed])
        isempty(values_k) ? @printf("    %-30s none in window\n", name) :
            @printf("    %-30s %5.1f [%5.1f, %5.1f]  (%d of %d seeds)\n",
                    name, mean(values_k), minimum(values_k), maximum(values_k), length(values_k), length(per_seed))
    end
end
println("\nWrote refine_points$(SUFFIX).csv and refine_breaks$(SUFFIX).csv")
