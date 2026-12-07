#=
Loader for the single-hour RTS-GMLC case (73 buses, three areas), built by
scripts/build_rts_gmlc.jl from NREL's data; the modelling choices are listed there.
Include after replication.jl.
=#

const GMLC_DIR = joinpath(DATA_DIR, "rts_gmlc")

"""
The RTS-GMLC system at a wind penetration (forecast wind / demand).

load_factor scales the bus loads of the data, which are the annual peak (8550 MW); the
default 0.6 gives 5130 MW against 9076 MW of conventional capacity, the same ratio of
load to capacity as the 24-bus case of the paper (2000 against 3375 MW).
The four farms keep their relative sizes and are scaled together to the penetration; the
forecast is the mean of the scenario set. `scenario_file` may be the 100 reduced
scenarios (default) or any file with the same columns, e.g. wind_hours.csv with
equiprobable hours (then pass `equiprobable = true`).
Balancing offers are 1.05 x and 0.96 x each block's price, as in the paper. With
`tiebreak` every offer is made distinct exactly as in load_rts24: must-take units at
-mt_eps (1 + unit/10), wind farms at j * blk_eps, thermal blocks at price + unit * blk_eps;
costs are always reported with the true prices. Without `tiebreak` the must-take units
keep their negative offers unless `must_take_priority = false`: on this network the
auction cannot always clear all the wind, and at a common price of zero hydro and
nuclear would then tie with the wind, which the paper rules out by giving must-take
units priority. The ties left are those between thermal offers and between farms.
"""
function load_gmlc(; penetration::Real, load_factor::Real = 0.6, voll::Real = 1000.0,
                   up_premium::Real = 1.05, dn_discount::Real = 0.96, tiebreak::Bool = true, must_take_priority::Bool = true,
                   mt_eps::Real = 1e-3, blk_eps::Real = 1e-4, line_factor::Real = 1.0,
                   scenario_file::AbstractString = joinpath(GMLC_DIR, "wind_scenarios.csv"),
                   equiprobable::Bool = false, capacity_factor::Union{Nothing, Real} = nothing)
    load_rows = read_csv(joinpath(GMLC_DIR, "loads.csv"))
    index_of_bus = Dict(int(row["bus"]) => n for (n, row) in enumerate(load_rows))
    demand = [load_factor * num(row["peak_load_MW"]) for row in load_rows]

    generator_rows = read_csv(joinpath(GMLC_DIR, "generators.csv"))
    node_of_unit = Dict(int(row["unit"]) => index_of_bus[int(row["bus"])] for row in generator_rows)
    must_take = Dict(int(row["unit"]) => row["must_take"] == "1" for row in generator_rows)
    Rup = [num(row["R_up_MW"]) for row in generator_rows]
    Rdn = [num(row["R_down_MW"]) for row in generator_rows]
    blocks = Block[]
    for row in read_csv(joinpath(GMLC_DIR, "offer_blocks.csv"))
        unit, price = int(row["unit"]), num(row["price_USD_per_MWh"])
        offer = must_take[unit] ? ((tiebreak || must_take_priority) ? -mt_eps * (1 + unit / 10) : price) :
                tiebreak ? price + unit * blk_eps : price
        push!(blocks, Block(unit, node_of_unit[unit], num(row["size_MW"]), offer, up_premium * price, dn_discount * price, price))
    end

    lines = [Line(index_of_bus[int(row["from_bus"])], index_of_bus[int(row["to_bus"])], 100 / num(row["x_pu"]),
                  line_factor * num(row["capacity_MW"])) for row in read_csv(joinpath(GMLC_DIR, "lines.csv"))]

    farm_rows = read_csv(joinpath(GMLC_DIR, "wind_farms.csv"))
    data_capacity = [num(row["capacity_MW"]) for row in farm_rows]
    scenario_rows = read_csv(scenario_file)
    prob = equiprobable ? fill(1 / length(scenario_rows), length(scenario_rows)) : [num(row["prob"]) for row in scenario_rows]
    prob ./= sum(prob)
    per_unit = [num(row["w$(j)_pu"]) for j in eachindex(farm_rows), row in scenario_rows]      # farms x scenarios
    # common scaling of the four farms so that forecast wind / demand = penetration; with
    # `capacity_factor` given, that scaling is imposed instead (to evaluate another sample
    # of the wind at the capacities of a system built from the reduced scenarios)
    scale = capacity_factor === nothing ? penetration * sum(demand) / sum(data_capacity .* (per_unit * prob)) : capacity_factor
    capacity = scale .* data_capacity
    W = capacity .* per_unit
    wind = [Wind(index_of_bus[int(row["bus"])], capacity[j], tiebreak ? j * blk_eps : 0.0) for (j, row) in enumerate(farm_rows)]
    return System(; nnodes = length(load_rows), ref = 1, lines, blocks, Rup, Rdn, demand, wind, W, prob, voll)
end

"Scaling of the data's farm capacities in a system built by load_gmlc (for `capacity_factor`)."
gmlc_capacity_factor(sys::System) = sys.wind[1].cap / num(read_csv(joinpath(GMLC_DIR, "wind_farms.csv"))[1]["capacity_MW"])
