#=
Are StochD's prices and profits at the Table 7 point (38%, rho = 0.35, base seed)
uniquely determined, or a choice among the optimal duals of a degenerate LP?

table7_profit_bounds.jl answers this for ConvD and ImpD, whose prices are duals of
separate LPs (src/dualrange.jl). StochD's prices are duals of the one two-stage LP (3):
    lambda_D,n   = a_n + sum_w m_nw         a: dual of the day-ahead balance (3b)
    lambda_B,nw  = m_nw / pi_w              m: dual of the real-time balance of scenario w
The set of optimal duals is the subdifferential of the LP's value function V with
respect to the right-hand sides, so the range of any linear function of the duals is a
pair of directional derivatives of V. For a direction (dD, dR) that shifts the day-ahead
demand by dD and the real-time demand of scenario w by dR[:, w]:
    max over valid duals of (a'dD + sum_w m_w'dR_w) = right derivative, min = left derivative.
  - lambda_D,n:            dD = e_n, dR[n, w] = 1 for every w
  - lambda_B,nw:           dR[n, w] = 1, result divided by pi_w
  - expected revenue of g: dD[n] = P_g, dR[n, w] = P_g + R_gw  (n its node, P_g its
                           day-ahead output, R_gw its net regulation in w), since
                           lambda_D P + sum_w pi_w lambda_B,w R_w = a P + sum_w m_w (P + R_w)
The last gives the exact range of the unit's expected profit over all valid duals with the
primal fixed, in one pair of solves, and does not assume anything about independence.
V is piecewise linear, so a small step gives the derivative exactly; a second step checks
that no kink lies within it (as in dualrange.jl).

Run: julia table7_stochd_bounds.jl        (writes results/table7_stochd_bounds.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "dualrange.jl"))

sys::System = load_case(CASES[1], 0.38)
const UNITS = [1, 6, 11, 12]
const PAPER = [45.6, 48.4, 99.7, 64.9]
n_scen, n_nodes = nscen(sys), sys.nnodes

log_note("StochD at the Table 7 point")
result = stochd(sys)
expected = profits(sys, result).gen * sys.prob
P = result.g                                       # day-ahead output per unit
R = zeros(ngen(sys), n_scen)                       # net regulation per unit and scenario (the program's own)
for (k, block) in enumerate(sys.blocks), s in 1:n_scen
    R[block.gen, s] += result.rblk[k, s]
end

"Optimal value of the two-stage LP with the day-ahead demand shifted by dD and scenario w's by dR[:, w]."
function stochd_value(dD::AbstractVector{<:Real}, dR::AbstractMatrix{<:Real})
    model = tight_lp_model()
    clearing = add_clearing!(model, sys, wind_caps(sys); dshift = dD)
    balancing = [add_balancing!(model, sys, clearing.p, s; dshift = dR[:, s]) for s in 1:n_scen]
    return solve_value(model, clearing.cost + sum(sys.prob[s] * (balancing[s].reg + balancing[s].lost) for s in 1:n_scen))
end

seconds = @elapsed V0 = stochd_value(zeros(n_nodes), zeros(n_nodes, n_scen))
@printf("StochD LP: value %.6f (model result %.6f), %.2f s per solve\n", V0, result.offer_total, seconds)

"(lo, hi, agree): range of the dual functional along (dD, dR); the step keeps the largest shift at DUAL_EPS MW."
function range_along(dD::AbstractVector{<:Real}, dR::AbstractMatrix{<:Real})
    scale = max(maximum(abs, dD), maximum(abs, dR))
    derivative(e) = (stochd_value(e .* dD, e .* dR) - V0) / e
    e, e_check = DUAL_EPS / scale, DUAL_EPS_CHECK / scale
    hi, lo = derivative(e), derivative(-e)
    agree = abs(hi - derivative(e_check)) <= 0.01 + 1e-4abs(hi) && abs(lo - derivative(-e_check)) <= 0.01 + 1e-4abs(lo)
    return lo, hi, agree
end

# 1. Expected profit of the four units over all valid duals: exact, four solves each.
println("\nExpected profit under StochD over all optimal duals of the two-stage LP (primal fixed):")
@printf("  %4s %4s %9s   %-20s %6s %7s\n", "unit", "node", "solver", "valid range", "width", "paper")
out = open(results_path("table7_stochd_bounds.csv"), "w")
println(out, "kind,unit,node,scenario,solver,lo,hi,agree")
profit_width = Float64[]
for g in UNITS
    n = node_of(sys, g)
    dD = zeros(n_nodes); dD[n] = P[g]
    dR = zeros(n_nodes, n_scen); dR[n, :] .= P[g] .+ R[g, :]
    lo, hi, agree = range_along(dD, dR)
    cost = (result.λD[n] * P[g] + sum(sys.prob[s] * result.λB[n, s] * R[g, s] for s in 1:n_scen)) - expected[g]
    plo, phi = lo - cost, hi - cost
    push!(profit_width, phi - plo)
    @printf("  %4d %4d %9.2f   [%8.2f, %8.2f] %6.2f %7.1f%s\n", g, n, expected[g], plo, phi, phi - plo,
            PAPER[findfirst(==(g), UNITS)], agree ? "" : "   (kink within 4e-3 MW, trust the 1e-3 step)")
    println(out, join(("profit", g, n, "", expected[g], plo, phi, agree), ","))
end

# 2. Day-ahead and balancing prices at the nodes of the four units.
println("\nPrices at the units' nodes over all optimal duals:")
@printf("  %4s %-26s %-40s %s\n", "node", "lambda_D [lo, hi]", "lambda_B: scenarios with width > 1e-6 \$/MWh", "max width")
for n in unique(node_of(sys, g) for g in UNITS)
    dD = zeros(n_nodes); dD[n] = 1.0
    dR = zeros(n_nodes, n_scen); dR[n, :] .= 1.0
    lo, hi, agree = range_along(dD, dR)
    println(out, join(("lambda_D", "", n, "", result.λD[n], lo, hi, agree), ","))
    n_wide, max_width, n_disagree = 0, 0.0, 0
    for s in 1:n_scen
        dRs = zeros(n_nodes, n_scen); dRs[n, s] = 1.0
        blo, bhi, bagree = range_along(zeros(n_nodes), dRs)
        blo, bhi = blo / sys.prob[s], bhi / sys.prob[s]
        width = bhi - blo
        n_wide += width > 1e-6; max_width = max(max_width, width); n_disagree += !bagree
        println(out, join(("lambda_B", "", n, s, result.λB[n, s], blo, bhi, bagree), ","))
    end
    @printf("  %4d [%8.3f, %8.3f] %-6s %3d of %d%-25s %9.3f\n", n, lo, hi, agree ? "" : "(kink)",
            n_wide, n_scen, n_disagree > 0 ? "  ($n_disagree kink checks failed)" : "", max_width)
    flush(out)
end
close(out)
@printf("\nLargest profit range width over the four units: %.3f \$\n", maximum(profit_width))
println("Wrote table7_stochd_bounds.csv")
