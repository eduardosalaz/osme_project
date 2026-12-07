#=
Check of src/virtual.jl against Morales and Pineda (EJOR 2017): the stylised single-node
system of their Definition 1 (one inflexible block, one flexible block, one wind farm),
Examples 1 and 2, Tables 2 and 5.

The paper solves the market with virtual bidding (ConvM-VB) as a complementarity problem.
Here the same market is the conventional auction with the zero-price quantity q = pW + pV
as a free parameter: sweep q, clear, balance, and read
  ConvM     q = forecast
  ConvM-VB  the q at which the price gap λD - E[λB] changes sign (0 a valid gap)
  ConvM-CD  the q that minimises the expected cost (the paper's name for ImpD),
            cross-checked with the bilevel MILP of src/impd.jl
  StoM      the two-stage stochastic program.
If the sweep returns the paper's q and cost for ConvM-VB, a virtual bid acts as a shift
in q in our formulation as it does in theirs.

Wind: capacity factor Beta with mean 0.5 and the standard deviation of their (19),
0.01837 + 0.20355 * mean, discretised into N_SCEN equiprobable quantile midpoints. The
paper works with the continuous distribution, so quantities agree to the discretisation.

Result (results/virtual_stylised.csv): ConvM-VB comes out at q = 63.2, 58.4 and 58.4 MW with
costs 6094.6, 6153.8 and 3303.8 in cases a, b and e, against the paper's 63.5, 58.5, 58.5
and 6095, 6154, 3304. In case c we get 50.5 MW and 3738.4 against 51.5 and 3737: there
E[λB] contains VOLL times the probability of wind below 20 MW, 0.0039 for the continuous
Beta and 0.004 for the 1000 scenarios, so the consistent q is sensitive to the tail. In
case e the cost of ConvM-CD is flat in q over a range (the sweep and the MILP return
different q with the same 3271.4), and the paper's 18.5 MW is one of them.

Run: julia virtual_stylised.jl        (writes results/virtual_stylised.csv)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "virtual.jl"))
using Distributions

const N_SCEN = 1000
const Q_STEP = 0.5

"Stylised system: inflexible block (no regulation), flexible block, wind farm, one node."
function stylised_system(; pI, pF, pW, cI, cF, cFup, cFdn, load, mean_cf = 0.5, voll = 1000.0)
    σ = 0.01837 + 0.20355 * mean_cf
    α = mean_cf * (mean_cf * (1 - mean_cf) / σ^2 - 1)
    β = α * (1 - mean_cf) / mean_cf
    quantiles = quantile.(Beta(α, β), ((1:N_SCEN) .- 0.5) ./ N_SCEN)
    return System(; nnodes = 1, ref = 1, lines = Line[],
                  blocks = [Block(1, 1, pI, cI, cI, cI), Block(2, 1, pF, cF, cFup, cFdn)],
                  Rup = [0.0, pF], Rdn = [0.0, pF], demand = [float(load)],
                  wind = [Wind(1, pW)], W = reshape(pW .* quantiles, 1, N_SCEN),
                  prob = fill(1 / N_SCEN, N_SCEN), voll)
end

# data of Tables 1 and 4, and the paper's results (q, cost) per design from Tables 2 and 5
cases = [
    ("a", (pI = 500, pF = 500, pW = 100, cI = 30, cF = 35, cFup = 35, cFdn = 30, load = 250),
     (StoM = (63.5, 6095), ConvM = (50, 6170), VB = (63.5, 6095), CD = (NaN, NaN))),
    ("b", (pI = 500, pF = 500, pW = 100, cI = 30, cF = 35, cFup = 40, cFdn = 30, load = 250),
     (StoM = (50.5, 6139), ConvM = (50, 6195), VB = (58.5, 6154), CD = (NaN, NaN))),
    ("c", (pI = 100, pF = 50, pW = 100, cI = 30, cF = 35, cFup = 35, cFdn = 30, load = 170),
     (StoM = (70, 3717), ConvM = (50, 3740), VB = (51.5, 3737), CD = (NaN, NaN))),
    ("e", (pI = 100, pF = 50, pW = 100, cI = 30, cF = 35, cFup = 40, cFdn = 35, load = 155),
     (StoM = (18.5, 3245), ConvM = (50, 3296), VB = (58.5, 3304), CD = (18.5, 3272))),
]

out = open(results_path("virtual_stylised.csv"), "w")
println(out, "case,design,q,cost,lambdaD,ElambdaB_lo,ElambdaB_hi,paper_q,paper_cost")
@printf("%-4s %-9s %8s %9s %8s %-19s | %7s %7s\n", "case", "design", "q", "cost", "λD", "E[λB] valid range", "paper q", "cost")
for (name, data, paper) in cases
    sys = stylised_system(; data...)
    pool = MarketPool(sys)
    cache = Dict{Float64, NamedTuple}()
    point_at(q) = get!(() -> market_point(pool, [q]), cache, Float64(q))
    function report(design, point, reference)
        @printf("%-4s %-9s %8.2f %9.1f %8.2f [%7.2f, %7.2f]  | %7.1f %7.0f\n", name, design, point.q, point.total,
                point.λD, point.EλB_lo, point.EλB_hi, reference...)
        println(out, join((name, design, point.q, point.total, point.λD, point.EλB_lo, point.EλB_hi, reference...), ","))
    end
    stoch = stochd(sys)
    @printf("%-4s %-9s %8.2f %9.1f %8.2f %19s  | %7.1f %7.0f\n", name, "StoM", sum(stoch.pw), stoch.total, stoch.λD[1], "", paper.StoM...)
    println(out, join((name, "StoM", sum(stoch.pw), stoch.total, stoch.λD[1], "", "", paper.StoM...), ","))
    report("ConvM", point_at(sum(forecast(sys))), paper.ConvM)
    # below load - pI - pF the day-ahead market is infeasible (no load shedding day-ahead)
    qs = collect(max(0.0, data.load - data.pI - data.pF):Q_STEP:data.load)
    points = point_at.(qs)
    for set in consistent_sets(point_at, qs, gap_sign.(points))
        lo, hi = point_at(set.q_lo), point_at(set.q_hi)
        report(set.kink ? "VB (kink)" : "VB lo", lo, paper.VB)
        set.q_hi - set.q_lo > 2e-3 && report("VB hi", hi, paper.VB)
    end
    best = argmin(point.total for point in points)
    report("CD sweep", points[best], paper.CD)
    bilevel = impd(sys)
    @printf("%-4s %-9s %8.2f %9.1f\n", name, "CD MILP", sum(bilevel.pw), bilevel.total)
    println(out, join((name, "CD MILP", sum(bilevel.pw), bilevel.total, bilevel.λD[1], "", "", paper.CD...), ","))
    println()
end
close(out)
println("Wrote virtual_stylised.csv")
