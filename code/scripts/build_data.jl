#=
Builds the 24-bus data for the Morales, Zugno, Pineda, Pinson (EJOR 2014) case study.

Every number below is transcribed by hand from the cited table. Check them against
the papers before trusting results; the scanned Grigg et al. PDF is hard to read.

Sources
  [M14]  Morales et al. (2014), EJOR 235, Section 3.2 and Table 6
  [B05]  Bouffard, Galiana, Conejo (2005), Part II, IEEE TPWRS 20(4), Table XIV
  [G99]  Grigg et al. (1999), "The IEEE Reliability Test System-1996", IEEE TPWRS 14(3),
         Tables 5, 9 (official version, not Schneider's alternative) and 12

Modelling choices that are mine, not stated in [M14] (see ../ASSUMPTIONS.md)
  - Block k of a unit covers the output range from row k-1 to row k of [G99] Table 9
    and is priced with the incremental heat rate listed at row k. Block 1 starts at 0 MW
    (no minimum output).
  - Parallel circuits (A25, A31, A32, A33) are merged into one corridor with half the
    reactance and twice the rating, which gives the 34 lines [M14] reports.

Output (written to data/): generators.csv, offer_blocks.csv, loads.csv, lines.csv
Run: julia build_data.jl
=#

include(joinpath(@__DIR__, "..", "src", "cases.jl"))

# ---------------------------------------------------------------- fuel costs [B05] Table XIV, $/MBtu
const FUEL_COST = Dict("#6 oil" => 2.30, "#2 oil" => 3.00, "coal" => 1.20, "nuclear" => 0.60)

# ---------------------------------------------------------------- heat rates [G99] Table 9
# Per single RTS unit: output (MW) at each row, incremental heat rate (Btu/kWh) at each row, fuel.
const TABLE9 = Dict(
    "U12"  => ([2.40, 6.00, 9.60, 12.00],       [10179, 10330, 11668, 13219], "#6 oil"),
    "U76"  => ([15.20, 38.00, 60.80, 76.00],    [9548, 9966, 11576, 13311],   "coal"),
    "U100" => ([25.00, 50.00, 80.00, 100.00],   [8089, 8708, 9420, 9877],     "#6 oil"),
    "U155" => ([54.25, 93.00, 124.00, 155.00],  [8265, 8541, 8900, 9381],     "coal"),
    "U197" => ([68.95, 118.20, 157.60, 197.00], [8348, 8833, 9225, 9620],     "#6 oil"),
    "U350" => ([140.00, 227.50, 280.00, 350.00],[8402, 8896, 9244, 9768],     "coal"),
)

# ---------------------------------------------------------------- generators [M14] Table 6
# (unit, RTS type, bus, capacity MW, R = R+ = R- MW, number of RTS units aggregated)
# Nuclear (U400) and hydro (U50) are must-take: zero-price offers, no balancing [M14].
const GENERATORS = [
    (1,  "U76",  1,  152, 40,  2),
    (2,  "U76",  2,  152, 40,  2),
    (3,  "U100", 7,  300, 70,  3),
    (4,  "U197", 13, 591, 180, 3),
    (5,  "U12",  15, 60,  60,  5),
    (6,  "U155", 15, 155, 30,  1),
    (7,  "U155", 16, 155, 30,  1),
    (8,  "U400", 18, 400, 0,   1),
    (9,  "U400", 21, 400, 0,   1),
    (10, "U50",  22, 300, 0,   6),
    (11, "U155", 23, 310, 60,  2),
    (12, "U350", 23, 350, 40,  1),
]
is_must_take(unit_type::AbstractString) = unit_type in ("U400", "U50")
fuel_of(unit_type::AbstractString) =
    unit_type == "U400" ? "nuclear" : unit_type == "U50" ? "hydro" : TABLE9[unit_type][3]

# ---------------------------------------------------------------- loads [G99] Table 5, % of system load
const LOAD_SHARE = [
    1 => 3.8, 2 => 3.4, 3 => 6.3, 4 => 2.6, 5 => 2.5, 6 => 4.8, 7 => 4.4,
     8 => 6.0, 9 => 6.1, 10 => 6.8, 13 => 9.3, 14 => 6.8, 15 => 11.1,
     16 => 3.5, 18 => 11.7, 19 => 6.4, 20 => 4.5]
const TOTAL_DEMAND = 2000.0   # [M14]

# ---------------------------------------------------------------- branches [G99] Table 12, Area A
# (id, from, to, x pu on 100 MVA, continuous rating MW)
const BRANCHES = [
    ("A1", 1, 2, 0.014, 175),   ("A2", 1, 3, 0.211, 175),   ("A3", 1, 5, 0.085, 175),
    ("A4", 2, 4, 0.127, 175),   ("A5", 2, 6, 0.192, 175),   ("A6", 3, 9, 0.119, 175),
    ("A7", 3, 24, 0.084, 400),  ("A8", 4, 9, 0.104, 175),   ("A9", 5, 10, 0.088, 175),
    ("A10", 6, 10, 0.061, 175), ("A11", 7, 8, 0.061, 175),  ("A12", 8, 9, 0.165, 175),
    ("A13", 8, 10, 0.165, 175), ("A14", 9, 11, 0.084, 400), ("A15", 9, 12, 0.084, 400),
    ("A16", 10, 11, 0.084, 400),("A17", 10, 12, 0.084, 400),("A18", 11, 13, 0.048, 500),
    ("A19", 11, 14, 0.042, 500),("A20", 12, 13, 0.048, 500),("A21", 12, 23, 0.097, 500),
    ("A22", 13, 23, 0.087, 500),("A23", 14, 16, 0.059, 500),("A24", 15, 16, 0.017, 500),
    ("A25-1", 15, 21, 0.049, 500), ("A25-2", 15, 21, 0.049, 500),
    ("A26", 15, 24, 0.052, 500),("A27", 16, 17, 0.026, 500),("A28", 16, 19, 0.023, 500),
    ("A29", 17, 18, 0.014, 500),("A30", 17, 22, 0.105, 500),
    ("A31-1", 18, 21, 0.026, 500), ("A31-2", 18, 21, 0.026, 500),
    ("A32-1", 19, 20, 0.040, 500), ("A32-2", 19, 20, 0.040, 500),
    ("A33-1", 20, 23, 0.022, 500), ("A33-2", 20, 23, 0.022, 500),
    ("A34", 21, 22, 0.068, 500),
]
const RAISED_TO_350 = [(1, 5), (5, 10), (7, 8)]   # [M14] base case
const HALVED        = [(3, 24), (9, 11), (10, 12)] # [M14] Fig. 3 (limited access to the north)

# ---------------------------------------------------------------- build
function build(dir::AbstractString = DATA_DIR)
    # generators.csv
    open(joinpath(dir, "generators.csv"), "w") do io
        println(io, "unit,type,bus,capacity_MW,R_up_MW,R_down_MW,n_rts_units,fuel,must_take")
        for (unit, unit_type, bus, capacity, reserve, n_units) in GENERATORS
            println(io, join((unit, unit_type, bus, capacity, reserve, reserve, n_units,
                              fuel_of(unit_type), Int(is_must_take(unit_type))), ","))
        end
    end

    # offer_blocks.csv: (unit, block, size MW, price $/MWh)
    blocks = Tuple{Int,Int,Float64,Float64}[]
    for (unit, unit_type, bus, capacity, reserve, n_units) in GENERATORS
        if is_must_take(unit_type)
            push!(blocks, (unit, 1, Float64(capacity), 0.0))
            continue
        end
        output_mw, incremental_heat_rate, fuel = TABLE9[unit_type]
        previous_output = 0.0
        for k in 1:4
            size  = (output_mw[k] - previous_output) * n_units
            price = incremental_heat_rate[k] * FUEL_COST[fuel] / 1000   # Btu/kWh * $/MBtu / 1000 = $/MWh
            push!(blocks, (unit, k, round(size; digits = 4), round(price; digits = 4)))
            previous_output = output_mw[k]
        end
    end
    open(joinpath(dir, "offer_blocks.csv"), "w") do io
        println(io, "unit,block,size_MW,price_USD_per_MWh")
        for block in blocks
            println(io, join(block, ","))
        end
    end

    # loads.csv
    open(joinpath(dir, "loads.csv"), "w") do io
        println(io, "bus,share_pct,load_MW")
        for (bus, share) in LOAD_SHARE
            println(io, join((bus, share, round(TOTAL_DEMAND * share / 100; digits = 4)), ","))
        end
    end

    # lines.csv: merge parallel circuits, keeping first-appearance order
    corridors = Dict{Tuple{Int,Int},Vector{Tuple{String,Float64,Float64}}}()
    corridor_order = Tuple{Int,Int}[]
    for (id, from, to, reactance, rating) in BRANCHES
        key = (from, to)
        haskey(corridors, key) || (corridors[key] = Tuple{String,Float64,Float64}[]; push!(corridor_order, key))
        push!(corridors[key], (id, reactance, rating))
    end
    open(joinpath(dir, "lines.csv"), "w") do io
        println(io, "line,from_bus,to_bus,n_circuits,x_pu,capacity_base_MW,capacity_congested_MW,grigg_ids")
        for (l, key) in enumerate(corridor_order)
            circuits = corridors[key]
            n_circuits = length(circuits)
            reactance = circuits[1][2] / n_circuits          # identical parallel circuits
            capacity = sum(circuit[3] for circuit in circuits)
            key in RAISED_TO_350 && (capacity = 350.0)
            capacity_congested = key in HALVED ? capacity / 2 : capacity
            println(io, join((l, key..., n_circuits, round(reactance; digits = 5), capacity, capacity_congested,
                              join(first.(circuits), "+")), ","))
        end
    end

    # ------------------------------------------------------------ checks
    for (unit, unit_type, bus, capacity, reserve, n_units) in GENERATORS
        unit_blocks = filter(block -> block[1] == unit, blocks)
        @assert isapprox(sum(block[3] for block in unit_blocks), capacity; atol = 1e-6) "unit $unit: blocks do not sum to capacity"
        @assert issorted([block[4] for block in unit_blocks]) "unit $unit: block prices not increasing"
    end
    @assert isapprox(sum(last.(LOAD_SHARE)), 100.0) && length(LOAD_SHARE) == 17
    @assert length(corridor_order) == 34 "expected 34 corridors, got $(length(corridor_order))"
    @assert sum(gen[4] for gen in GENERATORS) == 3325
    println("ok: $(length(blocks)) offer blocks, $(length(corridor_order)) lines, ",
            "$(length(LOAD_SHARE)) loads, fleet $(sum(gen[4] for gen in GENERATORS)) MW")
end

build()
