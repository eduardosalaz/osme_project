#=
How the RTS-GMLC results depend on the two choices that the data does not make for us:
the demand level of the single hour and the forecast level that selects the wind scenarios.

For every combination, ConvD and StochD only (two LPs): StochD is the efficiency bound, so
the excess of ConvD over StochD is the most any design that keeps the auction, ImpD or
virtual bidding, can recover. Where the excess is small the choice of design does not
matter; where it is large the paper's problem is present.

  1. Demand level: 0.5 to 0.9 of the peak of bus.csv (8550 MW), every penetration, with
     the base scenarios (forecast 45 to 55% of capacity). For each level, the share of the
     hours of the year in which RTS-GMLC's own load series is at least that high.
  2. Forecast level: scenarios built from the hours with a forecast of 25 to 35% and of
     65 to 75% of capacity instead of 45 to 55%, at demand 0.6 and 0.9 of peak.

Run: julia gmlc_sensitivity.jl       (writes results/gmlc_sensitivity.csv; about half an hour)
=#

include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc.jl"))
include(joinpath(@__DIR__, "..", "src", "gmlc_wind.jl"))

const PENS = collect(0.10:0.05:0.45)
const LOADS = [0.5, 0.6, 0.7, 0.8, 0.9]
const BANDS = [(0.25, 0.35), (0.65, 0.75)]
const BAND_LOADS = [0.6, 0.9]
const BASE_BAND = (0.45, 0.55)
const PEAK = 8550.0

# load duration: share of the hours of the year at or above each demand level
load_rows = read_csv(joinpath(GMLC_SOURCE, "DAY_AHEAD_regional_Load.csv"))
hourly_load = [sum(num(row[region]) for region in ("1", "2", "3")) for row in load_rows]
share_above(level) = count(>=(level * PEAK), hourly_load) / length(hourly_load)
@printf("RTS-GMLC hourly load: mean %.0f MW, maximum %.0f MW (bus.csv peak %.0f MW)\n", sum(hourly_load) / length(hourly_load),
        maximum(hourly_load), PEAK)

"Scenario file for a forecast band: the base file, or one written on first use."
function band_file(band)
    band == BASE_BAND && return joinpath(GMLC_DIR, "wind_scenarios.csv")
    dir = joinpath(GMLC_DIR, "scenarios")
    mkpath(dir)
    path = joinpath(dir, @sprintf("wind_scenarios_forecast%02d_%02d.csv", round(Int, 100band[1]), round(Int, 100band[2])))
    if !isfile(path)
        wind = gmlc_wind_sample(band)
        write_gmlc_scenarios(path, wind.sample, 100)
        @printf("  scenarios for a forecast of %.0f to %.0f%%: %d hours, realised mean %.2f, std %.2f of capacity\n", 100band[1], 100band[2],
                length(wind.hours), mean(wind.sample * wind.farms.capacity) / sum(wind.farms.capacity),
                std(wind.sample * wind.farms.capacity) / sum(wind.farms.capacity))
    end
    return path
end

out = open(results_path("gmlc_sensitivity.csv"), "w")
println(out, "forecast_lo,forecast_hi,load_factor,demand_MW,share_of_hours_at_or_above,penetration,stochd,convd,excess_pct,convd_lost_load,stochd_lost_load")

function run_block(band, load_factor)
    excess = Float64[]
    for penetration in PENS
        sys = load_gmlc(; penetration, load_factor, scenario_file = band_file(band))
        conv, stoch = convd(sys), stochd(sys)
        push!(excess, 100 * (conv.total / stoch.total - 1))
        println(out, join((band..., load_factor, sum(sys.demand), share_above(load_factor), penetration, stoch.total, conv.total,
                           excess[end], conv.lost, stoch.lost), ","))
        flush(out)
    end
    @printf("  forecast %2.0f-%2.0f%%, demand %.1f of peak (%4.0f MW, %5.1f%% of hours at or above) | %s\n", 100band[1], 100band[2], load_factor,
            load_factor * PEAK, 100share_above(load_factor), join((@sprintf("%5.1f", x) for x in excess), " "))
    flush(stdout)
end

println("\nConvD above StochD, %, at penetration ", join((@sprintf("%.0f", 100p) for p in PENS), ", "), "%")
println("1. Demand level, base scenarios")
for load_factor in LOADS
    run_block(BASE_BAND, load_factor)
end
println("2. Forecast level")
for band in BANDS, load_factor in BAND_LOADS
    run_block(band, load_factor)
end
close(out)
println("Wrote gmlc_sensitivity.csv")
