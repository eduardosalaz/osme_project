#=
A conventional market with virtual bidding as a fourth design on the 24-bus case, next to
ConvD, StochD and ImpD (base scenario set). See src/virtual.jl for why a virtual bid is a
shift in q, the zero-price quantity cleared day-ahead, and scripts/virtual_stylised.jl
for the check against Morales and Pineda (2017).

Without congestion (Figs. 2a and 2b) only q matters, so the whole comparison is one curve
per penetration. q is swept from 0 to the demand left after the must-take units, beyond
the forecast and the installed wind capacity, split between the two wind buses in
proportion to the forecasts. For every q: the expected cost with the true block costs and
the interval of the load-weighted price gap λD - E[λB] over all valid duals. Then
  ConvD   q = forecast
  ImpD    the q of lowest cost: the sweep minimum, refined on a 0.25 MW grid, against the
          MILP optimum of results/results_rts24.csv (which restricts each cap to the
          installed capacity)
  VB      every q at which 0 is a valid gap (the arbitrager's condition λD = E[λB]),
          located by bisection to 1e-3 MW
  frontier  the points between the two that no other q beats in both cost and smallest
          valid |gap|.
Checks written to the summary: whether any day-ahead line is at its limit anywhere on the
sweep (then the split would matter), the cost of the VB point under a different split,
and the share of scenarios with a congested real-time network at the VB point (there the
balancing prices differ by bus and a load-weighted gap of zero is not a nodal one).

With congestion (Fig. 3) the day-ahead prices differ by bus and one q cannot represent
24 virtual positions. The restricted version computed here keeps virtual bids at the two
wind buses only, i.e. the two caps of ImpD: a grid over the two caps from 0 to the
installed capacity, with the cost and the gap interval at every grid point. Reported:
the smallest load-weighted |gap| on the grid and what it costs, the grid's cost minimum
against the ImpD MILP, and the non-dominated grid points between them.

Run: julia virtual_bidding.jl            all three cases (about an hour)
     julia virtual_bidding.jl fig2a      one case by its file stem (fig2a, fig2b, fig3)
     julia virtual_bidding.jl quick      one penetration per case (files end in _quick)
     julia virtual_bidding.jl seed=3     another scenario seed (data/scenarios/); ConvD, StochD and
                                         ImpD are then solved here, and the files get the suffix _seed3
Writes results/virtual_sweep_<case>.csv (every point) and results/virtual_summary_<case>.csv.
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))

const QUICK = "quick" in ARGS
const SEED = let chosen = filter(arg -> startswith(arg, "seed="), ARGS)
    isempty(chosen) ? 2014 : parse(Int, split(chosen[1], "=")[2])
end
const WANTED = filter(arg -> arg != "quick" && !startswith(arg, "seed="), ARGS)
const SUFFIX = (SEED == 2014 ? "" : "_seed$SEED") *    # the base seed keeps the plain file names
               (QUICK ? "_quick" : "")                 # quick runs never overwrite the full files
# one Gurobi log per run, so that runs of several cases or seeds side by side do not share a file
gurobi_log!(results_path("gurobi_virtual_bidding" * SUFFIX * (isempty(WANTED) ? "" : "_" * join(WANTED, "_")) * ".txt"))
const Q_STEP = 5.0            # MW, sweep grid without congestion
const Q_REFINE = 0.25         # MW, refinement around the sweep minimum
const N_AXIS = 21             # grid points per cap with congestion

base_reference = Dict((row["case"], num(row["penetration"])) =>
                      (convd = num(row["convd"]), stochd = num(row["stochd"]), impd = num(row["impd"]),
                       cap5 = num(row["impd_wind_bus5"]), cap7 = num(row["impd_wind_bus7"]))
                      for row in read_csv(results_path("results_rts24.csv")))

"The system of a sweep point for the chosen scenario seed."
load_point(case, penetration) = SEED == 2014 ? load_case(case, penetration) :
    load_rts24(joinpath(SCEN_DIR, @sprintf("wind_rho%02d_seed%d.csv", round(Int, 100case.rho), SEED));
               penetration, congested = case.congested)

"ConvD, StochD and ImpD at a sweep point: from results_rts24.csv for the base seed, solved here for any other."
function reference_point(case, penetration, sys::System)
    SEED == 2014 && return base_reference[(case.label, penetration)]
    log_note("== seed $SEED, $(case.label), penetration $penetration")
    bilevel = impd(sys)
    return (convd = convd(sys).total, stochd = stochd(sys).total, impd = bilevel.total,
            cap5 = bilevel.pmax[1], cap7 = bilevel.pmax[2])
end

const POINT_HEADER = "q_cleared,total,dacost,reg,lost,lambdaD_lo,lambdaD_hi,ElambdaB_lo,ElambdaB_hi,gap_lo,gap_hi,gap_solver,min_abs_gap,da_congested,rt_congested_prob,shed_prob,eps_mismatches"
point_fields(pt) = (pt.q, pt.total, pt.dacost, pt.reg, pt.lost, pt.λD_lo, pt.λD_hi, pt.EλB_lo, pt.EλB_hi,
                    pt.gap_lo, pt.gap_hi, pt.gap_solver, min_abs_gap(pt), pt.da_congested, pt.rt_congested_prob,
                    pt.shed_prob, pt.n_mismatch)

"Indices of the points not beaten in both cost and smallest valid |gap| by another point."
function non_dominated(points)
    keep = Int[]
    for (i, a) in enumerate(points)
        dominated = any(b.total <= a.total + 1e-9 && min_abs_gap(b) <= min_abs_gap(a) + 1e-9 &&
                        (b.total < a.total - 1e-6 || min_abs_gap(b) < min_abs_gap(a) - 1e-6) for b in points)
        dominated || push!(keep, i)
    end
    return keep
end

# ------------------------------------------------------------------ without congestion

function run_uncongested(case, penetrations)
    sweep = open(results_path("virtual_sweep_$(case.file)$(SUFFIX).csv"), "w")
    println(sweep, "case,penetration,q,", POINT_HEADER, ",on_frontier")
    summary = open(results_path("virtual_summary_$(case.file)$(SUFFIX).csv"), "w")
    println(summary, "case,penetration,forecast,installed,stochd,convd,convd_gap_lo,convd_gap_hi,",
            "impd_milp,impd_milp_q,impd_sweep,impd_sweep_q,impd_gap_lo,impd_gap_hi,",
            "n_consistent_sets,vb_q_lo,vb_q_hi,vb_cost_lo,vb_cost_hi,vb_kink,vb_lambdaD_lo,vb_lambdaD_hi,vb_ElambdaB_lo,vb_ElambdaB_hi,",
            "vb_rt_congested_prob,vb_shed_prob,split_check,da_congested_points,q_top,seconds")
    println("\n== $(case.label): q sweep, one curve per penetration")
    @printf("  %5s %8s | %8s %8s | %8s %7s %8s %7s | %-17s %-19s %4s | %s\n", "pen", "forecast", "StochD", "ConvD",
            "ImpD", "q", "sweep", "q", "VB q", "VB cost", "sets", "checks")
    for penetration in penetrations
        t_start = time()
        sys = load_point(case, penetration)
        pool = MarketPool(sys)
        cache = Dict{Float64, NamedTuple}()
        point_at(q) = get!(() -> market_point(pool, split_caps(sys, q)), cache, Float64(q))
        ref = reference_point(case, penetration, sys)
        q_forecast = sum(forecast(sys))
        must_take = sum(block.size for block in sys.blocks if block.price < 0; init = 0.0)
        q_top = sum(sys.demand) - must_take
        qs = collect(0.0:Q_STEP:q_top)
        qs[end] < q_top && push!(qs, q_top)
        points = point_at.(qs)

        # ImpD on the curve: the sweep minimum, refined (cost only, then the gap at the best q)
        best = argmin(point.total for point in points)
        cost_only(q) = market_point(pool, split_caps(sys, q); gap = false).total
        fine = collect(max(qs[best] - Q_STEP, 0.0):Q_REFINE:min(qs[best] + Q_STEP, q_top))
        q_best = fine[argmin(cost_only.(fine))]
        impd_point = point_at(q_best)
        convd_point = point_at(q_forecast)

        # virtual bidding: every q where 0 is a valid gap
        sets = consistent_sets(point_at, qs, gap_sign.(points))
        isempty(sets) && @warn "no price-consistent q at $(case.label), $penetration"
        vb = isempty(sets) ? (q_lo = NaN, q_hi = NaN, kink = false) : sets[argmin(point_at(set.q_lo).total for set in sets)]
        vb_lo = isnan(vb.q_lo) ? nothing : point_at(vb.q_lo)
        vb_hi = isnan(vb.q_hi) ? nothing : point_at(vb.q_hi)
        # the same total under another split between the buses: the cost should not move
        split_check = vb_lo === nothing ? NaN :
                      abs(market_point(pool, [0.7vb.q_lo, 0.3vb.q_lo]; gap = false).total - vb_lo.total)
        n_da_congested = count(point -> point.da_congested, points)

        # frontier between the cost minimum and the price-consistent set
        all_q = sort(collect(keys(cache)))
        all_points = [cache[q] for q in all_q]
        frontier = Set(all_q[non_dominated(all_points)])
        for (q, point) in zip(all_q, all_points)
            println(sweep, join((case.label, penetration, q, point_fields(point)..., q in frontier), ","))
        end
        flush(sweep)

        seconds = time() - t_start
        vb_cost = vb_lo === nothing ? (NaN, NaN) : (vb_lo.total, vb_hi.total)
        @printf("  %5.3f %8.1f | %8.1f %8.1f | %8.1f %7.1f %8.1f %7.1f | [%7.2f,%7.2f] [%8.1f,%8.1f] %4d | DA cong %d, split %.1e, RT cong %.2f  (%.0f s)\n",
                penetration, q_forecast, ref.stochd, convd_point.total, ref.impd, ref.cap5 + ref.cap7,
                impd_point.total, impd_point.q, vb.q_lo, vb.q_hi, vb_cost..., length(sets), n_da_congested, split_check,
                vb_lo === nothing ? NaN : vb_lo.rt_congested_prob, seconds)
        abs(convd_point.total - ref.convd) > 1e-3 && @warn "ConvD on the curve differs from results_rts24.csv" penetration
        println(summary, join((case.label, penetration, q_forecast, sum(wind_caps(sys)), ref.stochd, convd_point.total,
                               convd_point.gap_lo, convd_point.gap_hi, ref.impd, ref.cap5 + ref.cap7,
                               impd_point.total, impd_point.q, impd_point.gap_lo, impd_point.gap_hi, length(sets),
                               vb.q_lo, vb.q_hi, vb_cost..., vb.kink,
                               (vb_lo === nothing ? (NaN, NaN, NaN, NaN, NaN, NaN) :
                                (vb_lo.λD_lo, vb_hi.λD_hi, vb_lo.EλB_lo, vb_hi.EλB_hi, vb_lo.rt_congested_prob, vb_lo.shed_prob))...,
                               split_check, n_da_congested, q_top, seconds), ","))
        flush(summary)
    end
    close(sweep); close(summary)
end

# ------------------------------------------------------------------ with congestion

function run_congested(case, penetrations)
    sweep = open(results_path("virtual_sweep_$(case.file)$(SUFFIX).csv"), "w")
    println(sweep, "case,penetration,cap5,cap7,", POINT_HEADER, ",on_frontier")
    summary = open(results_path("virtual_summary_$(case.file)$(SUFFIX).csv"), "w")
    println(summary, "case,penetration,forecast5,forecast7,installed,stochd,convd,convd_gap_lo,convd_gap_hi,",
            "impd_milp,impd_cap5,impd_cap7,impd_gap_lo,impd_gap_hi,grid_min_cost,grid_min_cap5,grid_min_cap7,",
            "mingap,mingap_cap5,mingap_cap7,mingap_cost,mingap_q,n_grid_zero_gap,n_frontier,seconds")
    println("\n== $(case.label): two-cap grid, $(N_AXIS) x $(N_AXIS) (restricted version: virtual bids at the wind buses only)")
    @printf("  %5s | %8s %8s %-17s | %8s %-17s | %8s %8s | %8s %-15s %8s | %s\n", "pen", "StochD", "ConvD", "gap range",
            "ImpD", "gap range", "grid min", "", "min|gap|", "at caps", "cost", "frontier")
    for penetration in penetrations
        t_start = time()
        sys = load_point(case, penetration)
        pool = MarketPool(sys)
        ref = reference_point(case, penetration, sys)
        installed = wind_caps(sys)
        caps = [[cap5, cap7] for cap5 in range(0, installed[1]; length = N_AXIS)
                             for cap7 in range(0, installed[2]; length = N_AXIS)]
        points = [market_point(pool, cap) for cap in caps]
        convd_point = market_point(pool, forecast(sys))
        impd_point = market_point(pool, [ref.cap5, ref.cap7])
        candidates = vcat(points, [convd_point, impd_point])
        candidate_caps = vcat(caps, [forecast(sys), [ref.cap5, ref.cap7]])
        frontier = non_dominated(candidates)
        for (i, (cap, point)) in enumerate(zip(candidate_caps, candidates))
            println(sweep, join((case.label, penetration, cap..., point_fields(point)..., i in frontier), ","))
        end
        flush(sweep)
        best_cost = argmin(point.total for point in points)
        smallest = minimum(min_abs_gap, points)
        # among the grid points with the smallest gap, the cheapest
        ties = [i for i in eachindex(points) if min_abs_gap(points[i]) <= smallest + 1e-6]
        best_gap = ties[argmin(points[i].total for i in ties)]
        n_zero = count(point -> gap_sign(point) == 0, points)
        seconds = time() - t_start
        @printf("  %5.3f | %8.1f %8.1f [%7.2f,%7.2f] | %8.1f [%7.2f,%7.2f] | %8.1f %8s | %8.3f %6.1f / %6.1f %8.1f | %d points, %d with zero  (%.0f s)\n",
                penetration, ref.stochd, convd_point.total, convd_point.gap_lo, convd_point.gap_hi,
                impd_point.total, impd_point.gap_lo, impd_point.gap_hi, points[best_cost].total, "",
                smallest, caps[best_gap]..., points[best_gap].total, length(frontier), n_zero, seconds)
        abs(impd_point.total - ref.impd) > 1e-3 && @warn "ImpD caps re-evaluated differ from results_rts24.csv" penetration
        println(summary, join((case.label, penetration, forecast(sys)..., installed[1], ref.stochd, convd_point.total,
                               convd_point.gap_lo, convd_point.gap_hi, impd_point.total, ref.cap5, ref.cap7,
                               impd_point.gap_lo, impd_point.gap_hi, points[best_cost].total, caps[best_cost]...,
                               smallest, caps[best_gap]..., points[best_gap].total, points[best_gap].q, n_zero,
                               length(frontier), seconds), ","))
        flush(summary)
    end
    close(sweep); close(summary)
end

for case in CASES
    (isempty(WANTED) || case.file in WANTED) || continue
    # quick: the sweep-grid point nearest the case's quick point (the reference CSV is on that grid)
    penetrations = QUICK ? [case.pens[argmin(abs.(case.pens .- case.quick_pen))]] : collect(case.pens)
    case.congested ? run_congested(case, penetrations) : run_uncongested(case, penetrations)
end
println("\nWrote virtual_sweep_<case>.csv and virtual_summary_<case>.csv")
