#=
Two-bus example of Morales et al. (2014), Section 3.1. Validation run for the models in src/:
compares the dispatch (Table 2) and expected costs (Table 3) with the paper.
Run: julia twobus.jl
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))

sys::System = System(;
    nnodes = 2, ref = 1,
    lines  = [Line(1, 2, 1 / 0.13, 100.0)],
    # Table 1. Only G1 is flexible: sells balancing energy at 40, buys back at 34.
    blocks = [Block(1, 1, 100.0, 35.0, 40.0, 34.0),
              Block(2, 1, 110.0, 30.0, 30.0, 30.0),
              Block(3, 2, 50.0, 10.0, 10.0, 10.0)],
    Rup = [20.0, 0.0, 0.0], Rdn = [40.0, 0.0, 0.0],
    demand = [80.0, 90.0],
    wind = [Wind(1, 50.0)],
    W = [50.0 10.0],            # scenarios high, low
    prob = [0.6, 0.4],
    voll = 200.0,
)

# Paper values: (G1, G2, G3, WP day-ahead), (total, day-ahead, balancing, curtailment)
paper_tables_2_3 = Dict(
    "ConvD"  => ([0, 86, 50, 34], (3720, 3080, 320, 320)),
    "StochD" => ([40, 70, 50, 10], (3184, 4000, -816, 0)),
    "ImpD"   => ([0, 90, 50, 30], (3520, 3200, 320, 0)),
)

results = [("ConvD", convd(sys)), ("StochD", stochd(sys)), ("ImpD", impd(sys))]

all_ok = true
println("\nDay-ahead dispatch (MW)       G1     G2     G3     WP   | paper")
for (name, result) in results
    dispatch = vcat(result.g, result.pw)
    pass = all(abs.(dispatch .- paper_tables_2_3[name][1]) .< 1e-4)
    global all_ok &= pass
    @printf("  %-8s %18.1f %6.1f %6.1f %6.1f   | %s  %s\n", name, dispatch[1], dispatch[2], dispatch[3], dispatch[4],
            join(paper_tables_2_3[name][1], ", "), pass ? "OK" : "MISMATCH")
end

println("\nExpected cost (\$)        total  day-ahead  balancing  curtail. | paper")
for (name, result) in results
    costs = (result.total, result.dacost, result.reg, result.lost)
    pass = all(abs.(costs .- paper_tables_2_3[name][2]) .< 1e-4)
    global all_ok &= pass
    @printf("  %-8s %13.2f %10.2f %10.2f %9.2f | %s  %s\n", name, costs[1], costs[2], costs[3], costs[4],
            join(paper_tables_2_3[name][2], ", "), pass ? "OK" : "MISMATCH")
end

println("\nBalancing actions (high | low): G1 net regulation, wind spill, shed at bus 1 and 2")
for (name, result) in results
    @printf("  %-8s G1 %6.1f | %6.1f   spill %5.1f | %5.1f   shed %4.1f %4.1f | %4.1f %4.1f\n",
            name, result.netreg[1, 1], result.netreg[1, 2], result.spill[1, 1], result.spill[1, 2],
            result.shed[1, 1], result.shed[2, 1], result.shed[1, 2], result.shed[2, 2])
end

println("\nPrices (\$/MWh): day-ahead at bus 1, 2 | balancing high | balancing low")
for (name, result) in results
    @printf("  %-8s %6.2f %6.2f | %6.2f %6.2f | %6.2f %6.2f\n",
            name, result.λD[1], result.λD[2], result.λB[1, 1], result.λB[2, 1], result.λB[1, 2], result.λB[2, 2])
end
println("  (paper Table 4: day-ahead 30 everywhere; balancing high/low ConvD 0/200, ",
        "StochD 25.67/36.50, ImpD 0/75. Balancing prices are degenerate here, see src/replication.jl.)")

impd_result = results[3][2]
@printf("\nImpD cap p_W^max = %.2f MW (paper 30), max dual %.1f\n", impd_result.pmax[1], impd_result.maxdual)

grid_check = impd_grid(sys, [0:0.5:50])
@printf("Grid check: best cap %.1f MW, expected cost %.2f (should match ImpD)\n", grid_check.pmax[1], grid_check.total)
all_ok &= abs(grid_check.total - impd_result.total) < 1e-4

# Table 5: profits (expected | high | low). Only ConvD is checked: its balancing prices
# are unique (set by spillage and load shedding); StochD's and ImpD's are not.
paper_table_5 = Dict(
    "ConvD"  => Dict("G1" => (1320, 0, 3300), "G3" => (1000, 1000, 1000), "WP" => (-900, 1020, -3780)),
    "StochD" => Dict("G1" => (24, 173.33, -200), "G3" => (1000, 1000, 1000), "WP" => (916, 1326.66, 300)),
    "ImpD"   => Dict("G1" => (320, 0, 800), "G3" => (1000, 1000, 1000), "WP" => (300, 900, -600)),
)
println("\nProfits (\$): expected | high | low                       paper")
for (name, result) in results
    profit = profits(sys, result)
    rows = ("G1" => profit.gen[1, :], "G3" => profit.gen[3, :], "WP" => profit.wind[1, :])
    for (agent, per_scenario) in rows
        expected = sys.prob' * per_scenario
        reference = paper_table_5[name][agent]
        pass = all(abs.((expected, per_scenario[1], per_scenario[2]) .- reference) .< 0.01)
        name == "ConvD" && (global all_ok &= pass)
        @printf("  %-7s %-3s %9.2f | %9.2f | %9.2f    %9.2f | %9.2f | %9.2f  %s\n",
                name, agent, expected, per_scenario[1], per_scenario[2], reference[1], reference[2], reference[3],
                name == "ConvD" ? (pass ? "OK" : "MISMATCH") : (pass ? "same" : "differs (non-unique prices)"))
    end
end

println(all_ok ? "\nALL CHECKS PASSED" : "\nSOME CHECKS FAILED")
