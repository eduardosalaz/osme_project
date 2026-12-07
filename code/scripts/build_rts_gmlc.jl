#=
Builds a single-hour market case from RTS-GMLC, the 2019 update of the three-area
IEEE RTS-96 (73 buses) published by NREL with a year of wind data
(github.com/GridMod/RTS-GMLC, files copied unchanged to data/rts_gmlc/source/).
Writes data/rts_gmlc/*.csv, read by src/gmlc.jl. The case follows the modelling of the
24-bus case of Morales et al. (2014) wherever RTS-GMLC leaves a choice, so that the two
can be compared; every choice is listed here.

Generators (gen.csv)
  - Kept: steam (coal, oil), combined cycle, combustion turbines, nuclear, hydro.
    Dropped: PV, rooftop PV, CSP, storage and synchronous condensers. The case is one hour
    with wind as the only uncertain source, as in the paper.
  - Units at the same bus with identical cost data are merged into one unit (the paper's
    Table 6 does the same for the RTS-79 units).
  - Offer blocks from the heat-rate curve: three blocks per unit, [0, pct_1], [pct_1, pct_2],
    [pct_2, 1] of capacity, priced at the incremental heat rate of the segment times the
    fuel price, plus variable O&M. The first block extends the first incremental segment
    down to zero output: no commitment and no no-load cost, as in the 24-bus case
    (ASSUMPTIONS.md, items 1 and 2).
  - Nuclear and hydro are must-take at zero price and provide no regulation, as in the
    paper.
  - Regulation limits R+ = R- = ramp rate x 10 minutes, at most the capacity. For the
    unit types the paper also has, this gives the paper's Table 6 values (U155: 30 MW,
    U350: 40 MW, two U76: 40 MW).
Network (branch.csv, bus.csv)
  - All 120 branches as lines with their reactance and continuous rating; parallel
    circuits are kept as separate lines. DC power flow.
  - Loads: the bus loads of bus.csv (the annual peak, 8550 MW), scaled in the loader.
Wind (DAY_AHEAD_wind.csv, REAL_TIME_wind.csv)
  - The four RTS-GMLC farms at buses 309, 317, 303 and 122, with their relative sizes.
  - Scenarios are real outcomes: all hours of the year whose day-ahead forecast of total
    wind lies between FORECAST_BAND of installed capacity, each hour giving one joint
    realisation of the four farms (the hourly mean of the 5-minute real-time series, per
    unit of capacity). The hours are reduced to N_KEEP scenarios by fast forward
    selection (Euclidean distance in per-unit space, probability of a removed hour moved
    to its nearest kept one), the method of the 24-bus case in four dimensions. The joint
    distribution, including the correlation between farms, is therefore the data's and
    not a fitted one.

Run: julia build_rts_gmlc.jl
=#

include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc_wind.jl"))

const GMLC_DIR = joinpath(DATA_DIR, "rts_gmlc")
const SOURCE = joinpath(GMLC_DIR, "source")
const KEPT_TYPES = ("STEAM", "CC", "CT", "NUCLEAR", "HYDRO", "ROR")
const FORECAST_BAND = (0.45, 0.55)
const N_KEEP = 100
source(name) = read_csv(joinpath(SOURCE, name))

# ------------------------------------------------------------------ generators
struct UnitData
    bus::Int; group::String; kind::String; fuel::String
    capacity::Float64; ramp::Float64; must_take::Bool
    sizes::Vector{Float64}; prices::Vector{Float64}
end

units = UnitData[]
for row in source("gen.csv")
    row["Unit Type"] in KEPT_TYPES || continue
    capacity = num(row["PMax MW"])
    must_take = row["Unit Type"] in ("NUCLEAR", "HYDRO", "ROR")
    if must_take
        sizes, prices = [capacity], [0.0]
    else
        breakpoints = [num(row["Output_pct_$i"]) for i in 1:3]         # upper ends of the three blocks, per unit
        heat_rates = [num(row["HR_incr_$i"]) for i in 1:3]             # Btu/kWh
        sizes = capacity .* [breakpoints[1], breakpoints[2] - breakpoints[1], breakpoints[3] - breakpoints[2]]
        prices = heat_rates .* num(row["Fuel Price \$/MMBTU"]) ./ 1000 .+ num(row["VOM"])
        issorted(prices) || error("offer prices of $(row["GEN UID"]) are not increasing: $prices")
        abs(sum(sizes) - capacity) < 1e-6 || error("blocks of $(row["GEN UID"]) do not add up")
    end
    push!(units, UnitData(int(row["Bus ID"]), row["Unit Group"], row["Unit Type"], row["Fuel"], capacity,
                          num(row["Ramp Rate MW/Min"]), must_take, sizes, prices))
end

# merge units at the same bus with identical cost data
merged = Dict{Any, Vector{UnitData}}()
order = Any[]
for unit in units
    key = (unit.bus, unit.group, unit.kind == "ROR" ? "HYDRO" : unit.kind, round.(unit.prices; digits = 6), round.(unit.sizes; digits = 6))
    haskey(merged, key) || push!(order, key)
    push!(get!(merged, key, UnitData[]), unit)
end

open(joinpath(GMLC_DIR, "generators.csv"), "w") do generators
    open(joinpath(GMLC_DIR, "offer_blocks.csv"), "w") do blocks
        println(generators, "unit,type,bus,capacity_MW,R_up_MW,R_down_MW,n_units,fuel,must_take")
        println(blocks, "unit,block,size_MW,price_USD_per_MWh")
        for (u, key) in enumerate(order)
            members = merged[key]
            first_unit, n = members[1], length(members)
            capacity = n * first_unit.capacity
            regulation = first_unit.must_take ? 0.0 : min(10 * first_unit.ramp * n, capacity)
            println(generators, join((u, first_unit.group, first_unit.bus, capacity, regulation, regulation, n, first_unit.fuel,
                                      first_unit.must_take ? 1 : 0), ","))
            for (k, (size, price)) in enumerate(zip(first_unit.sizes, first_unit.prices))
                println(blocks, join((u, k, n * size, price), ","))
            end
        end
    end
end
thermal = sum(length(merged[key]) * merged[key][1].capacity for key in order if !merged[key][1].must_take)
must_take = sum(length(merged[key]) * merged[key][1].capacity for key in order if merged[key][1].must_take)
@printf("generators: %d units kept, merged into %d; thermal %.0f MW, must-take %.0f MW\n", length(units), length(order), thermal, must_take)

# ------------------------------------------------------------------ network
bus_rows = source("bus.csv")
open(joinpath(GMLC_DIR, "loads.csv"), "w") do io
    println(io, "bus,area,peak_load_MW")
    for row in bus_rows
        println(io, join((row["Bus ID"], row["Area"], row["MW Load"]), ","))
    end
end
branch_rows = source("branch.csv")
open(joinpath(GMLC_DIR, "lines.csv"), "w") do io
    println(io, "uid,from_bus,to_bus,x_pu,capacity_MW")
    for row in branch_rows
        println(io, join((row["UID"], row["From Bus"], row["To Bus"], row["X"], row["Cont Rating"]), ","))
    end
end
@printf("network: %d buses, peak load %.0f MW, %d lines\n", length(bus_rows), sum(num(row["MW Load"]) for row in bus_rows), length(branch_rows))

# ------------------------------------------------------------------ wind
wind = gmlc_wind_sample(FORECAST_BAND)
farm_ids, farm_capacity = wind.farms.ids, wind.farms.capacity
open(joinpath(GMLC_DIR, "wind_farms.csv"), "w") do io
    println(io, "farm,uid,bus,capacity_MW")
    for j in eachindex(farm_ids)
        println(io, join((j, farm_ids[j], wind.farms.buses[j], farm_capacity[j]), ","))
    end
end
hours, sample, total_forecast_pu = wind.hours, wind.sample, wind.total_forecast_pu
@printf("wind: %d hours of %d with a total forecast in [%.2f, %.2f] of capacity\n", length(hours), length(total_forecast_pu), FORECAST_BAND...)
@printf("  forecast of those hours, per unit of capacity: mean total %.3f; realised: mean total %.3f, std %.3f\n",
        mean(total_forecast_pu[hours]), mean(sample * farm_capacity) / sum(farm_capacity), std(sample * farm_capacity) / sum(farm_capacity))
println("  correlation between farms (realised, those hours):")
display(round.(cor(sample); digits = 2)); println()

selected, prob = write_gmlc_scenarios(joinpath(GMLC_DIR, "wind_scenarios.csv"), sample, N_KEEP)
# the unreduced hours, for out-of-sample evaluation
open(joinpath(GMLC_DIR, "wind_hours.csv"), "w") do io
    println(io, "hour_of_year,total_forecast_pu,", join(("w$(j)_pu" for j in eachindex(farm_ids)), ","))
    for (i, hour) in enumerate(hours)
        println(io, join((hour, total_forecast_pu[hour], sample[i, :]...), ","))
    end
end
reduced_mean = vec(prob' * sample[selected, :])
@printf("  %d scenarios: mean per farm %s (all hours: %s)\n", N_KEEP, round.(reduced_mean; digits = 3), round.(vec(mean(sample; dims = 1)); digits = 3))
println("wrote ", GMLC_DIR)
