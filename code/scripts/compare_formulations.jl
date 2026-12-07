#=
Compares the lower-level formulations of ImpD at the three worst points.
For each: solve the single-level problem, re-clear the market with the wind it cleared,
and compare the two day-ahead dispatches.
  - gap ~ 0 and equal clearing cost  -> the lower level is enforced correctly
  - MILP clearing cost higher          -> the lower-level optimality conditions leak
Run: julia compare_formulations.jl   (Gurobi logs of the strong-duality runs go to results/gurobi_sd_*.txt)
Result (2026-10-29, results/compare_formulations_intfocus.log): indicator and default bigM leak at
two or three of the points; bigM with IntegralityFocus = 1, sos1 and strong duality agree everywhere.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

# (label, scenario file, congested, penetration)
points = [
    ("rho=0.35", "wind_scenarios_rho35.csv", false, 0.45),
    ("rho=0.35", "wind_scenarios_rho35.csv", false, 0.25),
    ("rho=0.75 congested", "wind_scenarios_rho75.csv", true, 0.225),
]

"Day-ahead offer cost of a dispatch (blocks and wind), with the tie-break offsets."
clearing_cost(sys::System, dispatch::AbstractVector{<:Real}, wind_dispatch::AbstractVector{<:Real}) =
    sum(sys.blocks[k].price * dispatch[k] for k in eachindex(dispatch)) +
    sum(sys.wind[j].price * wind_dispatch[j] for j in eachindex(wind_dispatch))

for (label, scenario_name, congested, penetration) in points
    sys = load_rts24(joinpath(DATA_DIR, scenario_name); penetration, congested)
    @printf("\n%s pen %.3f\n", label, penetration)
    # (formulation, tag, extra Gurobi parameters). The two bigM rows test whether
    # IntegralityFocus = 1, Gurobi's remedy for trickle flow through big-M constraints,
    # closes the leak without changing the formulation.
    variants = [(:indicator, "indicator", Dict{String, Any}()),
                (:bigM, "bigM", Dict{String, Any}()),
                (:bigM, "bigM+IntFocus", Dict{String, Any}("IntegralityFocus" => 1)),
                (:sos1, "sos1", Dict{String, Any}()),
                (:strongduality, "strongduality", Dict{String, Any}())]
    for (compl, tag, params) in variants
        # Strong duality: show the Gurobi log, keep a copy on disk, stop after 5 minutes,
        # and use a tighter bound on the duals (they are ~10-30 here) so the relaxation of
        # the products rho * pmax is not needlessly weak.
        options = compl == :strongduality ?
                  (; silent = false, time_limit = 300.0, Md = 200.0,
                     log_file = results_path(@sprintf("gurobi_sd_%s_%.3f.txt", congested ? "cong" : "base", penetration))) :
                  (;)
        seconds = @elapsed milp = impd_milp(sys; compl, params, options...)
        caps = clamp.(milp.pw, 0.0, wind_caps(sys))
        clearing = clear_dayahead(sys, caps)
        balancing_eval = evaluate(sys, clearing.p)
        reclear_total = clearing.cost + balancing_eval.reg + balancing_eval.lost
        @printf("  %-14s MILP %9.2f  re-clear %9.2f  gap %8.3f | clearing cost MILP %.6f vs LP %.6f | wind (%.1f, %.1f) | %5.1f s\n",
                tag, milp.obj, reclear_total, milp.obj - reclear_total,
                clearing_cost(sys, milp.p, milp.pw), clearing_cost(sys, clearing.p, clearing.pw),
                caps[1], caps[2], seconds)
    end
end
