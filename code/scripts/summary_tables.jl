#=
The tables of the second half of the project, rebuilt from the CSV files in results/.
No solver: run the scripts named in each section first.

  1. Settlement claims on the sweeps: cost recovery per scenario over the 175 points of
     the five seeds (robustness.jl), the price gap with the solver's duals (robustness.jl)
     and over all valid duals (price_bounds.jl), revenue adequacy (revenue_adequacy.jl).
  2. Four designs without congestion: StochD, ConvD, ImpD and the conventional market with
     virtual bidding (virtual_bidding.jl), with the settlement of the last
     (virtual_settlement.jl).
  3. The congested case: the restricted two-cap version of virtual bidding
     (virtual_bidding.jl).
  4. Tie-breaking rules: best, pro rata and exact worst case (pessimistic_rules.jl).
  5. The default big-M formulation at the Table 7 point over five seeds
     (table7_bigm_seeds.jl).
  6. Virtual bidding over the five scenario seeds (virtual_bidding.jl seed=N).
  7. The day-ahead decisions out of sample (out_of_sample.jl).
  8. The RTS-GMLC 73-bus case, where its results exist (run_gmlc.jl).

Run: julia summary_tables.jl        (prints, and writes results/summary_tables.txt)
=#

include(joinpath(@__DIR__, "..", "src", "cases.jl"))
using Statistics

const OUT = open(results_path("summary_tables.txt"), "w")
say(args...) = (println(args...); println(OUT, args...))
sayf(format, args...) = say(Printf.format(Printf.Format(format), args...))
table(name) = read_csv(results_path(name))
mean_of(values) = isempty(values) ? NaN : mean(values)

# ------------------------------------------------------------------ 1. settlement claims
say("1. SETTLEMENT CLAIMS ON THE SWEEPS")
points = table("robustness_points.csv")
say("\n1a. Cost recovery per scenario, flexible units, $(length(points) ÷ 3) points (three cases, five seeds)")
sayf("  %-7s %18s %14s %12s", "design", "points with a loss", "worst profit \$", "max P(loss)")
for model in ("ConvD", "ImpD", "StochD")
    rows = filter(row -> row["model"] == model, points)
    sayf("  %-7s %10d of %-4d %14.2f %12.2f", model, count(row -> num(row["flex_min_profit"]) < -0.01, rows), length(rows),
         minimum(num(row["flex_min_profit"]) for row in rows), maximum(num(row["flex_max_ploss"]) for row in rows))
end
say("\n1b. Price gap λD - E[λB], load-weighted, \$/MWh, with the duals the solver returned (same points)")
sayf("  %-7s %8s %8s %8s %24s", "design", "mean", "min", "max", "points with |gap| > 0.01")
for model in ("ConvD", "ImpD", "StochD")
    rows = filter(row -> row["model"] == model, points)
    gaps = [num(row["gap_mean"]) for row in rows]
    sayf("  %-7s %8.2f %8.2f %8.2f %17d of %d", model, mean(gaps), minimum(gaps), maximum(gaps),
         count(row -> num(row["gap_maxabs"]) > 0.01, rows), length(rows))
end
bounds = table("price_bounds.csv")
say("\n1c. The same gap over all valid duals, base seed, $(length(bounds) ÷ 2) points: is zero attainable, and the smallest |gap| if not")
sayf("  %-26s %-6s %16s %14s %14s", "case", "design", "zero attainable", "mean min|gap|", "max min|gap|")
for case in CASES, model in ("ConvD", "ImpD")
    rows = filter(row -> row["case"] == case.label && row["model"] == model, bounds)
    sayf("  %-26s %-6s %9d of %-3d %14.2f %14.2f", case.label, model, count(row -> row["zero_inside"] == "true", rows),
         length(rows), mean(num(row["min_abs_gap"]) for row in rows), maximum(num(row["min_abs_gap"]) for row in rows))
end
adequacy = table("revenue_adequacy.csv")
say("\n1d. Revenue adequacy: operator's surplus, base seed, $(length(adequacy) ÷ 3) points, \$")
sayf("  %-7s %16s %24s %16s", "design", "min day-ahead", "min balancing (scenario)", "max day-ahead")
for model in ("ConvD", "ImpD", "StochD")
    rows = filter(row -> row["model"] == model, adequacy)
    sayf("  %-7s %16.1e %24.1e %16.0f", model, minimum(num(row["dayahead_surplus"]) for row in rows),
         minimum(num(row["balancing_min"]) for row in rows), maximum(num(row["dayahead_surplus"]) for row in rows))
end

# ------------------------------------------------------------------ 2. four designs, no congestion
say("\n\n2. FOUR DESIGNS WITHOUT CONGESTION (VB = conventional market with virtual bidding)")
settlement = Dict((row["case"], num(row["penetration"])) => row for row in table("virtual_settlement.csv"))
for case in CASES
    case.congested && continue
    rows = table("virtual_summary_$(case.file).csv")
    say("\n$(case.label): expected cost \$, and q = zero-price energy cleared day-ahead, MW")
    sayf("  %5s | %8s %8s %8s %8s | %8s %8s %8s | %9s %7s %9s | %-15s %-15s", "pen", "StochD", "ImpD", "VB", "ConvD",
         "q ImpD", "q VB", "forecast", "VB - ImpD", "%", "gain kept", "gap ImpD", "gap ConvD")
    kept, extra = Float64[], Float64[]
    for row in rows
        f(name) = num(row[name])
        conv, imp, vb = f("convd"), min(f("impd_sweep"), f("impd_milp")), f("vb_cost_lo")      # the sweep is on a 0.25 MW grid
        share = conv - imp > 1.0 ? (conv - vb) / (conv - imp) : NaN       # undefined where ImpD gains under 1 $
        isnan(share) || push!(kept, share)
        push!(extra, 100 * (vb - imp) / imp)
        sayf("  %5.3f | %8.1f %8.1f %8.1f %8.1f | %8.1f %8.1f %8.1f | %9.1f %7.2f %9s | [%6.2f,%6.2f] [%6.2f,%6.2f]",
             f("penetration"), f("stochd"), imp, vb, conv, f("impd_sweep_q"), f("vb_q_lo"), f("forecast"), vb - imp,
             100 * (vb - imp) / imp, isnan(share) ? "" : Printf.format(Printf.Format("%.0f%%"), 100share),
             f("impd_gap_lo"), f("impd_gap_hi"), f("convd_gap_lo"), f("convd_gap_hi"))
    end
    f(row, name) = num(row[name])
    sayf("  VB above ImpD: mean %.2f%%, max %.2f%%. Share of ImpD's gain over ConvD that VB keeps: min %.0f%%, mean %.0f%%.",
         mean(extra), maximum(extra), 100minimum(kept), 100mean(kept))
    sayf("  q of VB inside [q of ImpD, forecast] at %d of %d points; width of the consistent set at most %.4f MW (a kink).",
         count(row -> f(row, "impd_sweep_q") - 0.26 <= f(row, "vb_q_lo") <= f(row, "forecast") + 1e-6, rows), length(rows),
         maximum(f(row, "vb_q_hi") - f(row, "vb_q_lo") for row in rows))
    sayf("  ImpD on the curve against the MILP: largest cost difference %.3f \$. Day-ahead lines at a limit on the sweep: %d points.",
         maximum(abs(f(row, "impd_sweep") - f(row, "impd_milp")) for row in rows), sum(Int(f(row, "da_congested_points")) for row in rows))
    sayf("  q was free up to %.0f MW (demand minus must-take), beyond the forecast and the installed capacity. It never goes there:",
         maximum(f(row, "q_top") for row in rows))
    sayf("  the q of VB is %.0f to %.0f MW below the forecast, and ImpD's is never above VB's by more than %.1f MW.",
         minimum(f(row, "forecast") - f(row, "vb_q_hi") for row in rows), maximum(f(row, "forecast") - f(row, "vb_q_hi") for row in rows),
         maximum(f(row, "impd_sweep_q") - f(row, "vb_q_lo") for row in rows))
    settled = [settlement[(case.label, f(row, "penetration"))] for row in rows]
    sayf("  Settlement at the VB point: worst profit of a flexible unit in any scenario %.2f \$, operator's surplus at least %.1e \$,",
         minimum(num(s["flex_min_profit"]) for s in settled),
         min(minimum(num(s["dayahead_surplus"]) for s in settled), minimum(num(s["balancing_surplus_min"]) for s in settled)))
    sayf("  virtual position between %.0f and %.0f MW (negative: the arbitrager buys day-ahead and sells back in real time).",
         minimum(num(s["virtual_position"]) for s in settled), maximum(num(s["virtual_position"]) for s in settled))
end

# ------------------------------------------------------------------ 3. congested case
say("\n\n3. CONGESTED CASE: VIRTUAL BIDS AT THE TWO WIND BUSES ONLY (restricted version, 21 x 21 grid of caps)")
case = CASES[3]
summary = table("virtual_summary_$(case.file).csv")
sweep = table("virtual_sweep_$(case.file).csv")
sayf("  %5s | %8s %8s %-15s | %-27s | %-27s | %-27s", "pen", "ConvD", "ImpD", "ImpD gap range", "smallest |gap| on the grid",
     "cheapest with |gap| <= 0.5", "cheapest with |gap| <= 1")
sayf("  %5s | %8s %8s %-15s | %8s %8s %9s | %8s %8s %9s | %8s %8s %9s", "", "", "", "", "|gap|", "cost", "over ImpD",
     "|gap|", "cost", "over ImpD", "|gap|", "cost", "over ImpD")
for row in summary
    f(name) = num(row[name])
    grid = filter(r -> r["penetration"] == row["penetration"], sweep)[1:end-2]      # without the ConvD and ImpD rows appended to the grid
    function cheapest(limit)
        ok = filter(r -> num(r["min_abs_gap"]) <= limit, grid)
        isempty(ok) && return (NaN, NaN)
        best = ok[argmin([num(r["total"]) for r in ok])]
        return num(best["min_abs_gap"]), num(best["total"])
    end
    half, one = cheapest(0.5), cheapest(1.0)
    smallest = cheapest(minimum(num(r["min_abs_gap"]) for r in grid) + 1e-6)
    sayf("  %5.3f | %8.1f %8.1f [%6.2f,%6.2f] | %8.3f %8.1f %9.1f | %8.3f %8.1f %9.1f | %8.3f %8.1f %9.1f", f("penetration"),
         f("convd"), f("impd_milp"), f("impd_gap_lo"), f("impd_gap_hi"), smallest..., smallest[2] - f("impd_milp"),
         half..., half[2] - f("impd_milp"), one..., one[2] - f("impd_milp"))
end
say("  Grid points only (the ConvD and ImpD caps are not among them). Zero is attained only where a |gap| of 0.000 is shown;")
say("  the load-weighted gap is one number and says nothing about the 24 nodal gaps.")

if isfile(results_path("virtual_congested_curve.csv"))
    say("\n  The caps where the load-weighted gap changes sign, traced by bisection to 0.05 MW (virtual_congested_curve.jl):")
    sayf("  %5s | %6s | %-17s %9s %9s %9s | %8s | %-9s %-9s", "pen", "points", "cheapest caps", "cost", "- ImpD", "- ConvD", "dearest",
         "gap bus 5", "gap bus 7")
    for row in table("virtual_congested_curve.csv")
        f(name) = num(row[name])
        sayf("  %5.3f | %6d | %7.1f / %7.1f %9.1f %9.1f %9.1f | %8.1f | %9.2f %9.2f", f("penetration"), round(Int, f("n_points")),
             f("cheapest_cap5"), f("cheapest_cap7"), f("cheapest_cost"), f("cheapest_minus_impd"), f("cheapest_minus_convd"), f("dearest_cost"),
             (f("gap5_lo") + f("gap5_hi")) / 2, (f("gap7_lo") + f("gap7_hi")) / 2)
    end
end

# ------------------------------------------------------------------ 4. tie-breaking rules
say("\n\n4. TIE-BREAKING RULES, NO OFFSETS: expected cost \$ under the best, the pro-rata and the worst tied dispatch")
all_rules = vcat([table("pessimistic_rules_$(case.file).csv") for case in CASES]...)
sayf("  exact enumeration: %d vertices over %d points; largest difference between the exact worst case and the directional search: %.4f \$",
     sum(int(row["vertices"]) for row in all_rules), length(all_rules),
     maximum(max(abs(num(row["impd_worst"]) - num(row["impd_worst_search"])), abs(num(row["convd_worst"]) - num(row["convd_worst_search"])))
             for row in all_rules))
sayf("  %-26s %5s | %8s %8s %8s | %8s %8s %8s | %-21s | %-21s", "case", "pen", "ConvD", "pro rata", "worst", "ImpD", "pro rata", "worst",
     "worst-case cap: worst", "pro-rata cap: pro rata")
for row in all_rules
    f(name) = num(row[name])
    wide = f("impd_worst") - f("impd_best") > 1.0 || f("convd_worst") - f("convd_best") > 1.0
    wide || continue
    sayf("  %-26s %5.3f | %8.1f %8.1f %8.1f | %8.1f %8.1f %8.1f | %8.1f %-12s | %8.1f %-12s", row["case"], f("penetration"),
         f("convd_best"), f("convd_prorata"), f("convd_worst"), f("impd_best"), f("impd_prorata"), f("impd_worst"),
         f("pess_worst"), row["pess_searched"] == "true" ? "(upper bound)" : "", f("pr_prorata"), row["pr_searched"] == "true" ? "(upper bound)" : "")
end
say("  Only the points where the worst case is more than 1 \$ above the best under ConvD or ImpD are listed.")
for case in CASES
    rows = filter(row -> row["case"] == case.label, all_rules)
    sayf("  %-26s pro rata above best, max: ConvD %.1f \$, ImpD %.1f \$;  worst above best, max: ConvD %.1f \$, ImpD %.1f \$",
         case.label, maximum(num(r["convd_prorata"]) - num(r["convd_best"]) for r in rows),
         maximum(num(r["impd_prorata"]) - num(r["impd_best"]) for r in rows),
         maximum(num(r["convd_worst"]) - num(r["convd_best"]) for r in rows),
         maximum(num(r["impd_worst"]) - num(r["impd_best"]) for r in rows))
end

# ------------------------------------------------------------------ 5. default big-M on five seeds
say("\n\n5. DEFAULT BIG-M AT THE TABLE 7 POINT, FIVE SEEDS (paper's ImpD profits: 170.2, 263.7, 531.6, 178.7 \$)")
runs = table("table7_bigm_seeds.csv")
sayf("  %-9s %-14s | %-22s %-19s %-16s %-18s %s", "offsets", "formulation", "wind at bus 5 / 7, MW", "cost above SOS1, \$",
     "MILP - re-clear", "unit 1 profit, \$", "bus 7 saturated")
for tiebreak in ("true", "false"), formulation in ("SOS1", "big-M default", "indicator")
    rows = filter(row -> row["tiebreak"] == tiebreak && row["formulation"] == formulation, runs)
    range_of(name) = extrema(num(row[name]) for row in rows)
    sayf("  %-9s %-14s | %4.0f-%-4.0f / %4.0f-%-4.0f   %8.2f to %-7.2f %7.2f to %-5.2f %6.1f to %-8.1f %d of %d seeds", tiebreak == "true" ? "on" : "off",
         formulation, range_of("wind5")..., range_of("wind7")..., range_of("cost_above_sos1")..., range_of("milp_minus_reclear")...,
         range_of("profit_u1")..., count(row -> row["on_paper_branch"] == "true", rows), length(rows))
end
sayf("  Smallest distance to the paper's four profits over all %d runs: %.0f%% (largest relative error among the four units).",
     length(runs), 100minimum(num(row["max_rel_to_paper"]) for row in runs))
# ------------------------------------------------------------------ 6. virtual bidding over five seeds
say("\n\n6. VIRTUAL BIDDING OVER FIVE SCENARIO SEEDS (virtual_bidding.jl seed=N)")
const SEED_SUFFIXES = ["" => "2014", "_seed1" => "1", "_seed2" => "2", "_seed3" => "3", "_seed4" => "4"]
for case in CASES
    case.congested && continue
    say("\n$(case.label): VB cost above ImpD in %, per seed (2014, 1, 2, 3, 4), and the share of ImpD's gain over ConvD that VB keeps")
    tables = [table("virtual_summary_$(case.file)$(suffix).csv") for (suffix, _) in SEED_SUFFIXES]
    sayf("  %5s | %-36s | %-31s", "pen", "VB above ImpD, %", "gain kept, %")
    for i in eachindex(tables[1])
        impd_of(r) = min(num(r["impd_sweep"]), num(r["impd_milp"]))
        extra = [100 * (num(t[i]["vb_cost_lo"]) - impd_of(t[i])) / impd_of(t[i]) for t in tables]
        kept = [num(t[i]["convd"]) - impd_of(t[i]) > 1 ?
                100 * (num(t[i]["convd"]) - num(t[i]["vb_cost_lo"])) / (num(t[i]["convd"]) - impd_of(t[i])) : NaN for t in tables]
        sayf("  %5.3f | %s | %s", num(tables[1][i]["penetration"]), join((Printf.format(Printf.Format("%6.1f"), x) for x in extra), " "),
             join((Printf.format(Printf.Format("%5.0f"), x) for x in kept), " "))
    end
    for (t, (_, seed)) in zip(tables, SEED_SUFFIXES)
        impd_of(r) = min(num(r["impd_sweep"]), num(r["impd_milp"]))
        extra = [100 * (num(r["vb_cost_lo"]) - impd_of(r)) / impd_of(r) for r in t]
        kept = [(num(r["convd"]) - num(r["vb_cost_lo"])) / (num(r["convd"]) - impd_of(r)) for r in t if num(r["convd"]) - impd_of(r) > 1]
        sayf("  seed %4s: VB above ImpD mean %.2f%%, max %.2f%%; gain kept mean %.0f%%, min %.0f%%; q of VB in [q of ImpD, forecast] at %d of %d; one consistent q at %d of %d; sweep minimum against MILP within %.2f \$",
             seed, mean(extra), maximum(extra), 100mean(kept), 100minimum(kept),
             count(r -> num(r["impd_sweep_q"]) - 0.26 <= num(r["vb_q_lo"]) <= num(r["forecast"]) + 1e-6, t), length(t),
             count(r -> r["n_consistent_sets"] == "1", t), length(t), maximum(abs(num(r["impd_sweep"]) - num(r["impd_milp"])) for r in t))
    end
end
say("\nCongested case, restricted version, per seed: largest smallest-|gap| on the grid over the penetrations, and the largest extra cost of that point over ImpD")
for (suffix, seed) in SEED_SUFFIXES
    t = table("virtual_summary_$(CASES[3].file)$(suffix).csv")
    sayf("  seed %4s: smallest |gap| at most %.2f \$/MWh; extra cost up to %.0f \$", seed, maximum(num(r["mingap"]) for r in t),
         maximum(num(r["mingap_cost"]) - num(r["impd_milp"]) for r in t))
end

# ------------------------------------------------------------------ 7. out of sample
say("\n\n7. OUT OF SAMPLE: decisions on the 100 scenarios, cost on 5000 fresh samples (out_of_sample.jl)")
for case in CASES
    rows = table("out_of_sample_$(case.file).csv")
    vb = case.congested ? "VBgrid" : "VB"
    say("\n$(case.label): in-sample cost / out-of-sample mean ± standard error, \$")
    sayf("  %5s | %-24s | %-24s | %-24s | %-25s | %-16s | %s", "pen", "StochD", "ImpD", vb, "ConvD", "$vb - ImpD, out", "best q out: cost - ImpD")
    for penetration in unique(row["penetration"] for row in rows)
        at(design) = only(filter(row -> row["penetration"] == penetration && row["design"] == design, rows))
        cell(design) = Printf.format(Printf.Format("%7.1f / %7.1f ± %-5.1f"), num(at(design)["in_sample"]), num(at(design)["out_of_sample"]), num(at(design)["standard_error"]))
        best = filter(row -> row["penetration"] == penetration && row["design"] == "best q out of sample", rows)
        sayf("  %5.3f | %s | %s | %s | %s | %7.1f ± %-5.1f | %s", num(penetration), cell("StochD"), cell("ImpD"), cell(vb), cell("ConvD"),
             num(at(vb)["minus_impd"]), num(at(vb)["minus_impd_se"]),
             isempty(best) ? "" : Printf.format(Printf.Format("%7.1f ± %.1f"), num(best[1]["minus_impd"]), num(best[1]["minus_impd_se"])))
    end
    for design in ("StochD", "ImpD", vb, "ConvD")
        selected = filter(row -> row["design"] == design, rows)
        shift = [100 * (num(r["out_of_sample"]) - num(r["in_sample"])) / num(r["in_sample"]) for r in selected]
        sayf("  %-7s out of sample against in sample: mean %+.1f%%, range [%+.1f%%, %+.1f%%]; largest shedding probability %.3f", design,
             mean(shift), minimum(shift), maximum(shift), maximum(num(r["shed_probability"]) for r in selected))
    end
    order_kept = count(unique(row["penetration"] for row in rows)) do penetration
        cost(design) = num(only(filter(row -> row["penetration"] == penetration && row["design"] == design, rows))["out_of_sample"])
        cost("StochD") <= cost("ImpD") + 0.5 && cost("ImpD") <= cost("ConvD") + 0.5
    end
    sayf("  StochD <= ImpD <= ConvD out of sample at %d of %d penetrations", order_kept, length(unique(row["penetration"] for row in rows)))
end

# ------------------------------------------------------------------ 8. RTS-GMLC
for (suffix, title) in (("", "demand 0.6 of peak (5130 MW)"), ("_load90", "demand 0.9 of peak (7695 MW)"))
    isfile(results_path("gmlc_summary$(suffix).csv")) || continue
    rows = table("gmlc_summary$(suffix).csv")
    isempty(rows) && continue
    long = isfile(results_path("gmlc_milp_long$(suffix).csv")) ?
           Dict(row["penetration"] => row for row in table("gmlc_milp_long$(suffix).csv")) : Dict{String, Any}()
    say("\n\n8. RTS-GMLC, 73 BUSES, $title (run_gmlc.jl)")
    sayf("  %5s | %9s %9s %9s %9s %9s %9s | %9s %9s | %7s %7s %8s | %-17s | %-26s | %s", "pen", "StochD", "ImpD", "search", "on line", "VB", "ConvD",
         "VB - ImpD", "gain kept", "q line", "q VB", "forecast", "ConvD gap", "MILP: status, gap", "seconds: StochD, sweep, MILP")
    for row in rows
        f(name) = num(row[name])
        impd = isnan(f("milp_cost")) ? f("search_cost") : min(f("search_cost"), f("milp_cost"))      # best caps known
        status, gap, seconds = row["milp_status"], f("milp_gap"), f("milp_seconds")
        if haskey(long, row["penetration"])                                                          # the run with the longer limit
            longer = long[row["penetration"]]
            impd = min(impd, num(longer["incumbent_cost"]))
            status, gap, seconds = longer["status"], num(longer["gap"]), num(longer["seconds"])
        end
        sayf("  %5.3f | %9.1f %9.1f %9.1f %9.1f %9.1f %9.1f | %9.1f %8.0f%% | %7.0f %7.0f %8.0f | [%7.2f,%7.2f] | %-12s %6.2f%% %5s | %.0f, %.0f, %.0f", f("penetration"),
             f("stochd"), impd, f("search_cost"), f("sweep_min"), f("vb_cost"), f("convd"), f("vb_cost") - impd,
             100 * (f("convd") - f("vb_cost")) / (f("convd") - impd), f("sweep_min_q"), f("vb_q"), f("forecast"),
             f("convd_gap_lo"), f("convd_gap_hi"), status, 100gap,
             impd < f("search_cost") - 0.5 ? "best" : "", f("stochd_seconds"), f("sweep_seconds"), seconds)
    end
    say("  ImpD: the best caps known, the cheaper of the pattern search over the four caps ('search', started from the minimum 'on line',")
    say("  the sweep along caps proportional to the forecasts) and the incumbent of the SOS1 MILP started from the search ('best' where the")
    say("  MILP improved on it; where gmlc_milp_long.jl reran a point with a longer limit, that run is shown). OPTIMAL: ImpD proven optimal.")
    say("  gain kept: share of ImpD's gain over ConvD that VB keeps. VB is the price-consistent q on the line of proportional caps.")
    sayf("  Day-ahead lines at a limit somewhere on the sweep at %d of %d penetrations (then the split between farms matters).",
         count(row -> num(row["da_congested_points"]) > 0, rows), length(rows))
    for row in table("gmlc_formulations$(suffix).csv")
        row["start"] == "none" || continue
        sayf("  without a start, pen %s, %-26s %3.0f s: %s", row["penetration"], row["formulation"] * ",", num(row["time_limit"]), row["status"])
    end
    say("  Out of sample (all real hours behind the scenarios), \$: design, in sample, out of sample ± standard error, shedding probability")
    for row in table("gmlc_out_of_sample$(suffix).csv")
        sayf("    %5.3f %-22s %10.1f %10.1f ± %-7.1f %.3f", num(row["penetration"]), row["design"], num(row["in_sample"]), num(row["out_of_sample"]),
             num(row["standard_error"]), num(row["shed_probability"]))
    end
    isfile(results_path("gmlc_ties$(suffix).csv")) || continue
    say("  Ties without offsets (gmlc_ties.jl): caps, tied blocks, best, pro rata, worst (search), worst (exact), exact vertices")
    for row in table("gmlc_ties$(suffix).csv")
        sayf("    %5.3f %-9s %2d | %10.1f %10.1f %10.1f %10s %s", num(row["penetration"]), row["caps"], round(Int, num(row["free_blocks"])), num(row["best"]),
             num(row["prorata"]), num(row["worst_search"]), row["worst_exact"] == "NaN" ? "-" : Printf.format(Printf.Format("%.1f"), num(row["worst_exact"])),
             row["exact_vertices"] == "-1" ? "not attempted" : row["exact_vertices"])
    end
end
close(OUT)
println("\nWrote ", results_path("summary_tables.txt"))
