#=
Optimistic vs pessimistic ImpD on the 24-bus case without tie-breaking offsets.

At every penetration point of Figs. 2a, 2b and 3 (tiebreak = false):
  1. ConvD cap (the forecast): optimistic and pessimistic cost over the tied dispatches.
  2. Optimistic ImpD cap, from the KKT MILP (what the paper computes): its MILP objective
     is the optimistic value; the pessimistic value is what the same cap costs if the
     operator breaks the ties in the worst way.
  3. Baseline cap, i.e. the cap found with the offsets (results/results_rts24.csv),
     evaluated on the no-offset system in the same two ways.
  4. Pessimistic ImpD: the cap minimizing the pessimistic value, by grid search. Fig. 2
     (no congestion): a line of total wind caps split in proportion to the farms' forecasts,
     since only the total matters without congestion. Fig. 3: a coarse 2-D grid. Grid
     values only, so this is an upper bound on the true pessimistic optimum.

Columns: nfree_blocks_optcap counts the blocks whose dispatch varies over the tie set at
the optimistic cap; the marginal block is always one of them, so 1 means no tie.
"unconverged" flags points where doubling the number of vertex-search directions changed
some pessimistic value (see src/ties.jl).

Run: julia run_pessimistic.jl          (writes results/results_pessimistic.csv)
     julia run_pessimistic.jl quick    (one point per case, coarse grids)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
using Logging

const QUICK = "quick" in ARGS
const NGRID_LINE = QUICK ? 6 : 21     # points on the 1-D line of caps (Fig. 2)
const NGRID_AXIS = QUICK ? 4 : 6      # points per axis on the 2-D grid (Fig. 3)

# ImpD caps found with the tie-breaking offsets, keyed by (case label, penetration).
baseline_caps = Dict{Tuple{String,Float64},Vector{Float64}}()
for row in read_csv(results_path("results_rts24.csv"))
    baseline_caps[(row["case"], num(row["penetration"]))] = [num(row["impd_wind_bus5"]), num(row["impd_wind_bus7"])]
end

"Optimistic and pessimistic value at one cap, the number of tied blocks and the convergence flag."
function both_values(sys::System, cap::AbstractVector{<:Real})
    face = face_bounds(sys, cap)
    optimistic = optimistic_inner(sys, cap)
    pessimistic = pessimistic_inner(sys, cap; face)
    return (; opt = optimistic.value, pess = pessimistic.value, nfree = length(face.free), conv = pessimistic.converged)
end

"Candidate caps: a 2-D grid with congestion, a line proportional to the forecast without."
function cap_grid(sys::System, congested::Bool)
    installed = wind_caps(sys)
    if congested
        grid5 = range(0, installed[1]; length = NGRID_AXIS)
        grid7 = range(0, installed[2]; length = NGRID_AXIS)
        return [[cap5, cap7] for cap5 in grid5 for cap7 in grid7]
    else
        wind_forecast = forecast(sys)
        return [collect(t .* wind_forecast) for t in range(0, 1; length = NGRID_LINE)]
    end
end

outfile = results_path(QUICK ? "results_pessimistic_quick.csv" : "results_pessimistic.csv")
out_csv = open(outfile, "w")
println(out_csv, join(("case", "penetration", "stochd", "convd_opt", "convd_pess",
                       "cap_opt5", "cap_opt7", "impd_opt", "impd_opt_pess",
                       "cap_base5", "cap_base7", "base_opt", "base_pess",
                       "cap_pess5", "cap_pess7", "impd_pess_grid", "impd_pess_grid_opt", "grid_opt_min",
                       "nfree_blocks_optcap", "unconverged", "seconds"), ","))

for case in CASES
    println("\n== $(case.label)  (no tie-breaking; opt = best tie-break, pess = worst)")
    @printf("  %5s %8s | %8s %8s | %13s %8s %8s | %8s %8s | %13s %8s %8s | %s\n",
            "pen", "StochD", "ConvD-o", "ConvD-p", "opt cap", "ImpD-o", "ImpD-p",
            "base-o", "base-p", "pess cap", "pImpD-p", "pImpD-o", "free")
    for penetration in (QUICK ? [case.quick_pen] : case.pens)
        t_start = time()
        log_note("== $(case.label), penetration $penetration, no tie-breaking")
        sys = load_case(case, penetration; tiebreak = false)
        stoch_total = stochd(sys).total
        conv_values = both_values(sys, forecast(sys))
        milp = with_logger(SimpleLogger(devnull)) do
            impd_milp(sys)
        end
        cap_opt = clamp.(milp.pw, 0.0, wind_caps(sys))
        impd_values = both_values(sys, cap_opt)
        # baseline cap: only defined on the penetration grid of run_rts24.jl
        cap_base = get(baseline_caps, (case.label, penetration), [NaN, NaN])
        base_values = all(isfinite, cap_base) ? both_values(sys, cap_base) :
                      (opt = NaN, pess = NaN, nfree = 0, conv = true)
        # pessimistic ImpD by grid search (include the optimistic cap as a candidate)
        best = (pess = Inf, opt = NaN, cap = cap_opt)
        grid_opt_min::Float64 = Inf
        unconverged::Bool = !(conv_values.conv && impd_values.conv && base_values.conv)
        for cap in vcat(cap_grid(sys, case.congested), [cap_opt])
            cap_values = both_values(sys, cap)
            grid_opt_min = min(grid_opt_min, cap_values.opt)
            unconverged |= !cap_values.conv
            cap_values.pess < best.pess && (best = (pess = cap_values.pess, opt = cap_values.opt, cap = cap))
        end
        seconds = time() - t_start
        @printf("  %5.3f %8.1f | %8.1f %8.1f | %5.1f / %5.1f %8.1f %8.1f | %8.1f %8.1f | %5.1f / %5.1f %8.1f %8.1f | %d%s\n",
                penetration, stoch_total, conv_values.opt, conv_values.pess, cap_opt..., impd_values.opt, impd_values.pess,
                base_values.opt, base_values.pess, best.cap..., best.pess, best.opt, impd_values.nfree,
                unconverged ? " (unconverged)" : "")
        abs(impd_values.opt - milp.obj) > 1e-2 &&
            @warn "optimistic inner $(impd_values.opt) differs from MILP $(milp.obj) at pen=$penetration"
        grid_opt_min < milp.obj - 1e-2 && @warn "grid optimistic min $grid_opt_min below MILP $(milp.obj) at pen=$penetration"
        println(out_csv, join((case.label, penetration, stoch_total, conv_values.opt, conv_values.pess, cap_opt...,
                               impd_values.opt, impd_values.pess, cap_base..., base_values.opt, base_values.pess,
                               best.cap..., best.pess, best.opt, grid_opt_min,
                               impd_values.nfree, unconverged, seconds), ","))
        flush(out_csv)
    end
end
close(out_csv)
println("\nWrote $outfile")
