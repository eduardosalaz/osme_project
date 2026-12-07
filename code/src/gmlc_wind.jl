#=
Wind scenarios for the RTS-GMLC case from NREL's day-ahead forecast and real-time series
(data/rts_gmlc/source/). Used by scripts/build_rts_gmlc.jl for the base scenario set and
by scripts/gmlc_sensitivity.jl for other forecast levels. Include after cases.jl.
=#

using Statistics

const GMLC_SOURCE = joinpath(DATA_DIR, "rts_gmlc", "source")

"The four wind farms of RTS-GMLC: ids, buses and capacities (MW), from gen.csv."
function gmlc_farms()
    rows = filter(row -> row["Unit Type"] == "WIND", read_csv(joinpath(GMLC_SOURCE, "gen.csv")))
    return (; ids = [row["GEN UID"] for row in rows], buses = [int(row["Bus ID"]) for row in rows],
            capacity = [num(row["PMax MW"]) for row in rows])
end

"Hourly matrix (hours x farms) from a time series file with `per_hour` periods per hour."
function gmlc_hourly(name::AbstractString, per_hour::Int, ids::Vector{<:AbstractString})
    rows = read_csv(joinpath(GMLC_SOURCE, name))
    values = [num(row[id]) for row in rows, id in ids]
    n_hours = size(values, 1) ÷ per_hour
    return [mean(values[(h-1)*per_hour+1:h*per_hour, j]) for h in 1:n_hours, j in eachindex(ids)]
end

"""
The hours of the year whose day-ahead forecast of total wind lies in `band` (shares of
installed capacity), with the realised output of each farm in those hours per unit of its
capacity (hourly mean of the 5-minute real-time series). Returns (hours, sample,
total_forecast_pu): hour indices, hours x farms matrix, and the forecast of every hour of
the year.
"""
function gmlc_wind_sample(band::Tuple{<:Real, <:Real})
    farms = gmlc_farms()
    forecast_MW = gmlc_hourly("DAY_AHEAD_wind.csv", 1, farms.ids)
    actual_MW = gmlc_hourly("REAL_TIME_wind.csv", 12, farms.ids)
    size(forecast_MW) == size(actual_MW) || error("forecast and real-time series have different lengths")
    total_forecast_pu = vec(sum(forecast_MW; dims = 2)) ./ sum(farms.capacity)
    hours = findall(f -> band[1] <= f <= band[2], total_forecast_pu)
    sample = clamp.(actual_MW[hours, :] ./ farms.capacity', 0.0, 1.0)
    return (; hours, sample, total_forecast_pu, farms)
end

"Fast forward selection in any dimension; rows of `points` are equiprobable samples."
function forward_selection(points::Matrix{Float64}, keep::Int)
    n = size(points, 1)
    distance = [sqrt(sum(abs2, points[i, :] .- points[j, :])) for i in 1:n, j in 1:n]
    to_selected = fill(Inf, n)
    selected = Int[]
    for _ in 1:keep
        scores = [i in selected ? Inf : sum(min(distance[k, i], to_selected[k]) for k in 1:n) for i in 1:n]
        chosen = argmin(scores)
        push!(selected, chosen)
        to_selected .= min.(to_selected, distance[:, chosen])
    end
    prob = zeros(keep)
    for k in 1:n
        prob[argmin(distance[k, selected])] += 1 / n
    end
    return selected, prob
end

"Write a reduced scenario file (scenario, prob, w1_pu, ...) for a sample; returns the selection."
function write_gmlc_scenarios(path::AbstractString, sample::Matrix{Float64}, keep::Int)
    selected, prob = forward_selection(sample, min(keep, size(sample, 1)))
    open(path, "w") do io
        println(io, "scenario,prob,", join(("w$(j)_pu" for j in axes(sample, 2)), ","))
        for (s, row) in enumerate(selected)
            println(io, join((s, prob[s], sample[row, :]...), ","))
        end
    end
    return selected, prob
end
