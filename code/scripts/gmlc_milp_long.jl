#=
The bilevel MILP of ImpD on RTS-GMLC with a longer time limit, at the penetrations where
scripts/run_gmlc.jl stopped it at 900 s with a gap left (results/gmlc_summary<suffix>.csv).
Each run starts from the best caps known for the point: the incumbent of the earlier MILP
run or the cap search, whichever is cheaper. Reported: whether the incumbent improves,
and how far the bound moves.

Run: julia gmlc_milp_long.jl                  (demand 0.6 of peak, 3600 s per point)
     julia gmlc_milp_long.jl load=0.9         (the tight variant)
     julia gmlc_milp_long.jl limit=7200 threads=8
Writes results/gmlc_milp_long<suffix>.csv; the Gurobi log of every run is in
results/gurobi_gmlc_milp_long<suffix>.txt.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc.jl"))
using Logging

option(name, default) = let chosen = filter(arg -> startswith(arg, name * "="), ARGS)
    isempty(chosen) ? default : parse(typeof(default), split(chosen[1], "=")[2])
end
const LOAD_FACTOR = option("load", 0.6)
const TIME_LIMIT = option("limit", 3600.0)
const THREADS = option("threads", 8)
const SUFFIX = LOAD_FACTOR == 0.6 ? "" : @sprintf("_load%02d", round(Int, 100LOAD_FACTOR))
gurobi_log!(results_path("gurobi_gmlc_milp_long$(SUFFIX).txt"))

"Conventional auction at the given caps, balanced: true expected cost."
function auction_cost(sys::System, caps::AbstractVector{<:Real})
    clearing = clear_dayahead(sys, caps)
    balancing = evaluate(sys, clearing.p)
    return sum(block.cost * clearing.p[k] for (k, block) in enumerate(sys.blocks)) + balancing.reg + balancing.lost
end

out = open(results_path("gmlc_milp_long$(SUFFIX).csv"), "w")
println(out, "penetration,time_limit,threads,stochd,start_cost,start_caps,status,incumbent_cost,caps,objective,bound,gap,seconds,",
        "earlier_gap,improvement")
@printf("%5s | %10s %10s %10s | %-10s %8s %8s | %7s | %s\n", "pen", "StochD", "start", "incumbent", "status", "gap", "earlier", "seconds", "caps")
for row in read_csv(results_path("gmlc_summary$(SUFFIX).csv"))
    row["milp_status"] == "OPTIMAL" && continue
    penetration = num(row["penetration"])
    sys = load_gmlc(; penetration, load_factor = LOAD_FACTOR)
    candidates = [parse.(Float64, split(row["search_caps"], "/"))]
    all(isfinite, parse.(Float64, split(row["milp_caps"], "/"))) && push!(candidates, parse.(Float64, split(row["milp_caps"], "/")))
    costs = auction_cost.(Ref(sys), candidates)       # the caps in the summary are rounded to 0.1 MW: re-evaluate
    start_caps, start_cost = candidates[argmin(costs)], minimum(costs)
    log_note("== RTS-GMLC, load $LOAD_FACTOR, penetration $penetration, SOS1 from the best caps known, limit $TIME_LIMIT s")
    seconds = @elapsed milp = with_logger(SimpleLogger(devnull)) do
        impd_milp(sys; start_caps, time_limit = TIME_LIMIT, params = Dict{String, Any}("Threads" => THREADS))
    end
    caps = clamp.(milp.pw, 0.0, wind_caps(sys))
    incumbent = auction_cost(sys, caps)
    gap = (milp.obj - milp.bound) / abs(milp.obj)
    @printf("%5.3f | %10.1f %10.1f %10.1f | %-10s %7.3f%% %7.3f%% | %7.0f | %s\n", penetration, num(row["stochd"]), start_cost, incumbent,
            string(milp.status), 100gap, 100num(row["milp_gap"]), seconds, join(round.(caps; digits = 1), "/"))
    println(out, join((penetration, TIME_LIMIT, THREADS, row["stochd"], start_cost, join(start_caps, "/"), milp.status, incumbent,
                       join(round.(caps; digits = 2), "/"), milp.obj, milp.bound, gap, seconds, row["milp_gap"], start_cost - incumbent), ","))
    flush(out); flush(stdout)
end
close(out)
println("Wrote gmlc_milp_long$(SUFFIX).csv")
