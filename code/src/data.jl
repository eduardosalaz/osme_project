#=
Loader for the 24-bus case of Section 3.2. The CSV files in data/ are written by
scripts/build_data.jl (generators, offer blocks, loads, lines) and
scripts/make_scenarios.jl (wind scenarios).
=#

"""
Build the 24-bus system of Section 3.2 from a scenario file.

penetration: forecast wind / demand. Both farms get the same capacity C, so the
forecast is C * (mean_5 + mean_7) with the means taken from the scenario set.
Balancing offers are 1.05 x and 0.96 x each block's day-ahead price.

tiebreak: makes the day-ahead clearing have a unique solution, which ImpD needs.
Without it, equal offers tie: the identical units 1 and 2, and 6, 7 and 11 (same block
prices at different buses), the two wind farms (0), and nuclear and hydro (0). The KKT
reformulation then lets the upper level choose among the tied dispatches (optimistic
bilevel), which a market operator would not allow. scripts/run_rts24_notiebreak.jl and
scripts/run_pessimistic.jl measure the effect; it comes almost entirely from the
identical thermal units, whose split decides the balancing capacity available in real
time. With tiebreak, every offer is distinct: must-take units at -mt_eps * (1 + unit/10)
(strict priority over wind, as the paper intends), wind farms at blk_eps and 2 blk_eps,
and every thermal block at price + unit * blk_eps. Balancing prices use the unperturbed
offers. Reported costs use the true block costs (see make_result), so the offsets only affect
which tied dispatch is chosen, never the accounting.
The offsets must stay well above the solver tolerances (see impd_milp).
"""
function load_rts24(scen_file::AbstractString; penetration::Real, congested::Bool = false,
                    datadir::AbstractString = DATA_DIR, voll::Real = 1000.0, total_demand::Real = 2000.0,
                    up_premium::Real = 1.05, dn_discount::Real = 0.96,
                    tiebreak::Bool = true, mt_eps::Real = 1e-3, blk_eps::Real = 1e-4)
    generator_rows = read_csv(joinpath(datadir, "generators.csv"))
    bus_of_unit = Dict(int(row["unit"]) => int(row["bus"]) for row in generator_rows)
    must_take = Dict(int(row["unit"]) => row["must_take"] == "1" for row in generator_rows)
    Rup = zeros(length(generator_rows))
    Rdn = zeros(length(generator_rows))
    for row in generator_rows
        Rup[int(row["unit"])] = num(row["R_up_MW"])
        Rdn[int(row["unit"])] = num(row["R_down_MW"])
    end

    blocks = Block[]
    for row in read_csv(joinpath(datadir, "offer_blocks.csv"))
        unit, price = int(row["unit"]), num(row["price_USD_per_MWh"])
        # must-take: -mt_eps * (1 + unit/10), distinct per unit and below every wind offer
        offer = !tiebreak ? price : must_take[unit] ? -mt_eps * (1 + unit / 10) : price + unit * blk_eps
        push!(blocks, Block(unit, bus_of_unit[unit], num(row["size_MW"]), offer,
                            up_premium * price, dn_discount * price, price))
    end

    demand = zeros(24)
    for row in read_csv(joinpath(datadir, "loads.csv"))
        demand[int(row["bus"])] = total_demand * num(row["share_pct"]) / 100
    end

    lines = Line[]
    for row in read_csv(joinpath(datadir, "lines.csv"))
        capacity_column = congested ? "capacity_congested_MW" : "capacity_base_MW"
        push!(lines, Line(int(row["from_bus"]), int(row["to_bus"]), 100 / num(row["x_pu"]),
                          num(row[capacity_column])))
    end

    scenario_rows = read_csv(scen_file)
    prob = [num(row["prob"]) for row in scenario_rows]
    wind5_pu = [num(row["w5_pu"]) for row in scenario_rows]
    wind7_pu = [num(row["w7_pu"]) for row in scenario_rows]
    capacity_per_farm = penetration * total_demand / (prob' * wind5_pu + prob' * wind7_pu)
    W = permutedims(hcat(capacity_per_farm .* wind5_pu, capacity_per_farm .* wind7_pu))      # 2 x S

    wind = tiebreak ? [Wind(5, capacity_per_farm, blk_eps), Wind(7, capacity_per_farm, 2blk_eps)] :
                      [Wind(5, capacity_per_farm), Wind(7, capacity_per_farm)]
    return System(; nnodes = 24, ref = 13, lines, blocks, Rup, Rdn, demand, wind,
                  W, prob = prob ./ sum(prob), voll)
end

"Convenience: load a case of CASES at a penetration, with its base scenario file."
load_case(case::NamedTuple, penetration::Real; kw...) =
    load_rts24(scen_file(case); penetration, congested = case.congested, kw...)

"""
The two-bus example of Section 3.1 (Fig. 1 and Table 1). G1 and G2 and the wind farm sit
at bus 1 with the 80 MW load, G3 at bus 2 with the 90 MW load, one 100 MW line between
them. Only G1 is flexible: it sells balancing energy at 40 and buys back at 34. Wind is
50 MW with probability 0.6 (high) and 10 MW with 0.4 (low), so the forecast is 34 MW.
"""
twobus_system() = System(;
    nnodes = 2, ref = 1,
    lines  = [Line(1, 2, 1 / 0.13, 100.0)],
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
