#=
ImpD at the Table 7 point (38%, rho = 0.35, base seed) under every lower-level
formulation, with and without the tie-breaking offsets: which cap does each return, and
how far are the resulting profits of units 1, 6, 11 and 12 from the paper's?

Result (2026-10-29, results/table7_variants.log): with offsets every formulation returns
cap (473.8, 169.2) and the profits 18.5, 178.7, 355.9, 234.8. Without offsets SOS1 returns
the same cap while big-M and indicator return (205, 438): same 643 MW total, same cost,
same profits, so the optimal cap is not unique at this point. Default big-M on our
scenarios does not produce the paper's cap (~258 at bus 5, see table7_inverse_cap.jl).

Run: julia table7_variants.jl
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

units = [1, 6, 11, 12]
paper = [170.2, 263.7, 531.6, 178.7]
for tiebreak in (true, false)
    sys = load_case(CASES[1], 0.38; tiebreak)
    println("\n== tiebreak = $tiebreak, forecast per farm ", round.(forecast(sys); digits = 1),
            " installed ", round.(wind_caps(sys); digits = 1))
    for (compl, params) in ((:sos1, Dict{String, Any}()), (:bigM, Dict{String, Any}()),
                            (:indicator, Dict{String, Any}()), (:bigM, Dict{String, Any}("IntegralityFocus" => 1)))
        result = impd(sys; compl, params)
        expected = profits(sys, result).gen * sys.prob
        @printf("  %-10s%-9s MILP %8.2f re-clear %8.2f  milp cap (%6.1f, %6.1f) cleared wind (%6.1f, %6.1f)  profits %s  rms rel err %.3f\n",
                compl, isempty(params) ? "" : "+IF", result.milp_obj, result.offer_total,
                result.pmax_milp[1], result.pmax_milp[2], result.pw[1], result.pw[2],
                join([@sprintf("%.1f", v) for v in expected[units]], ", "),
                sqrt(sum(((expected[units] .- paper) ./ paper) .^ 2) / length(units)))
    end
end
sys = load_case(CASES[1], 0.38)
clearing = clear_dayahead(sys, [257.7, 473.8])
balancing_eval = evaluate(sys, clearing.p)
@printf("\nmatched cap (257.7, 473.8): cleared wind (%.1f, %.1f), total %.2f\n", clearing.pw[1], clearing.pw[2],
        sum(block.cost * clearing.p[k] for (k, block) in enumerate(sys.blocks)) + balancing_eval.reg + balancing_eval.lost)
