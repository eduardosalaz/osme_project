#=
Figures for the RTS-GMLC case, drawn after Tufte like the others (src/tufte.jl). No solver:
run after run_gmlc.jl (and gmlc_milp_long.jl, whose results are used where they exist).

  fig_gmlc_network   the 73-bus network at the buses' coordinates, the three areas, the
                     four wind farms with their share of the installed wind, the
                     conventional capacity per bus
  fig_gmlc_wind      the wind data behind the scenarios: total output in the 620 real
                     hours with a day-ahead forecast of 45 to 55% of capacity, the 100
                     reduced scenarios, and the outcomes of each farm
  fig_gmlc_costs     expected cost above StochD, in %, against penetration, for ConvD, the
                     market with virtual bidding (VB) and ImpD, at the two demand levels
  fig_gmlc_milp      time the bilevel MILP needs to prove ImpD optimal from a warm start

Run: julia --project=. scripts/plots_gmlc.jl          (writes .pdf and .png to figures/)
     julia --project=. scripts/plots_gmlc.jl slides   (slide versions, <stem>_slides)
=#

using CairoMakie, Statistics
include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
const SLIDES = "slides" in ARGS     # slide versions: larger text, no figure title (the frame has one),
const FS = SLIDES ? 1.8 : 1.0        # written as <stem>_slides
stem_of(name) = SLIDES ? name * "_slides" : name
tufte_theme!(; scale = FS)

const BLUE = colorant"#2f5d8a"
const GMLC_DIR = joinpath(DATA_DIR, "rts_gmlc")
const VARIANTS = [("", "Demand 0.6 of peak, 5130 MW"), ("_load90", "Demand 0.9 of peak, 7695 MW")]
data(name) = read_csv(joinpath(GMLC_DIR, name))
write_figure(fig, stem) = (save(figure_path(stem_of(stem) * ".pdf"), fig); save(figure_path(stem_of(stem) * ".png"), fig; px_per_unit = 2))

"Summary rows of a variant with the best ImpD known and the time and status of its proof."
function variant_rows(suffix)
    long_path = results_path("gmlc_milp_long$(suffix).csv")
    long = isfile(long_path) ? Dict(num(row["penetration"]) => row for row in read_csv(long_path)) : Dict{Float64, Any}()
    return map(read_csv(results_path("gmlc_summary$(suffix).csv"))) do row
        penetration = num(row["penetration"])
        costs = filter(isfinite, [num(row["search_cost"]), num(row["milp_cost"])])
        optimal, seconds = row["milp_status"] == "OPTIMAL", num(row["milp_seconds"])
        if haskey(long, penetration)
            push!(costs, num(long[penetration]["incumbent_cost"]))
            optimal, seconds = long[penetration]["status"] == "OPTIMAL", num(long[penetration]["seconds"])
        end
        (; pen = 100penetration, stochd = num(row["stochd"]), convd = num(row["convd"]), vb = num(row["vb_cost"]),
         impd = minimum(costs), optimal, seconds)
    end
end

# ------------------------------------------------------------------ network
buses = read_csv(joinpath(GMLC_DIR, "source", "bus.csv"))
position = Dict(int(row["Bus ID"]) => Point2f(num(row["lng"]), num(row["lat"])) for row in buses)
area = Dict(int(row["Bus ID"]) => int(row["Area"]) for row in buses)
capacity_at = Dict{Int, Float64}()
for row in data("generators.csv")
    capacity_at[int(row["bus"])] = get(capacity_at, int(row["bus"]), 0.0) + num(row["capacity_MW"])
end
farms = data("wind_farms.csv")
fig = Figure(size = SLIDES ? (620, 450) : (900, 640))      # slides: a half-width column
ax = Axis(fig[1, 1]; title = SLIDES ? "" : "RTS-GMLC: 73 buses, 120 lines, three areas, four wind farms", aspect = DataAspect(),
          xticksvisible = false, yticksvisible = false, xticklabelsvisible = false, yticklabelsvisible = false,
          leftspinevisible = false, bottomspinevisible = false,
          yautolimitmargin = SLIDES ? (0.12, 0.17) : (0.05, 0.05),
          xautolimitmargin = SLIDES ? (0.2, 0.05) : (0.05, 0.05))
for row in data("lines.csv")
    from, to = int(row["from_bus"]), int(row["to_bus"])
    tie = area[from] != area[to]
    lines!(ax, [position[from], position[to]]; color = tie ? INK : GRAY2, linewidth = tie ? 1.4 : 0.8)
end
bus_ids = collect(keys(position))
scatter!(ax, [position[b] for b in bus_ids]; color = GRAY3, markersize = [4 + sqrt(get(capacity_at, b, 0.0)) / 2.2 for b in bus_ids])
for row in farms
    bus, share = int(row["bus"]), num(row["capacity_MW"]) / sum(num(r["capacity_MW"]) for r in farms)
    scatter!(ax, [position[bus]]; color = ACCENT, markersize = 8 + 40 * sqrt(share), strokecolor = PAPER, strokewidth = 1)
    # slides: the farms at buses 303 and 309 are labelled on their left, clear of bus 317
    left = SLIDES && bus in (303, 309)
    text!(ax, position[bus]; text = SLIDES ? "bus $bus, $(round(Int, 100share))%" : "wind, bus $bus\n$(round(Int, 100share))% of capacity", color = ACCENT, fontsize = 11FS,
          align = (left ? :right : :left, :bottom), offset = (left ? -9 : 9, 5))
end
for a in 1:3
    members = [position[b] for b in bus_ids if area[b] == a]
    text!(ax, Point2f(mean(first.(members)), maximum(last.(members))); text = "Area $a", color = GRAY3, fontsize = 13FS,
          align = (:center, :bottom), offset = (0, 12))
end
note(ax, minimum(first.(values(position))), minimum(last.(values(position))),
     SLIDES ? "black lines: ties between areas" :
     "grey dots: buses, sized by conventional capacity; black lines: ties between areas"; align = (:left, :top), offset = (0, -8))
write_figure(fig, "fig_gmlc_network")

# ------------------------------------------------------------------ wind data
hours = data("wind_hours.csv")
scenario_rows = data("wind_scenarios.csv")
farm_capacity = [num(row["capacity_MW"]) for row in farms]
total(rows) = [sum(farm_capacity[j] * num(row["w$(j)_pu"]) for j in eachindex(farm_capacity)) / sum(farm_capacity) for row in rows]
hour_total, scenario_total = total(hours), total(scenario_rows)
scenario_prob = [num(row["prob"]) for row in scenario_rows]
forecast_mean = sum(scenario_prob .* scenario_total)
fig = Figure(size = (1100, 430))
ax = Axis(fig[1, 1]; title = "Total wind in the 620 hours with a forecast of 45 to 55% of capacity",
          xlabel = "Realised output, share of installed capacity", ylabel = "Hours", xticks = 0:0.25:1)
hist!(ax, hour_total; bins = 0:0.05:1, color = GRAY2, strokecolor = PAPER, strokewidth = 1)
scatter!(ax, scenario_total, fill(-4.0, length(scenario_total)); color = (ACCENT, 0.55), markersize = 4 .+ 220 .* scenario_prob)
vlines!(ax, [forecast_mean]; color = INK, linewidth = 0.8, linestyle = :dot)
vspan!(ax, 0.45, 0.55; color = (BLUE, 0.12))
note(ax, forecast_mean, 62, " mean of the scenarios $(round(forecast_mean; digits = 2)):\n the forecast used by ConvD"; align = (:left, :top))
note(ax, 0.55, 78, " day-ahead forecast\n of these hours"; align = (:left, :top), color = BLUE)
text!(ax, 0.0, -4.0; text = "the 100 scenarios, sized by probability  ", color = ACCENT, fontsize = 11FS, align = (:left, :top), offset = (0, -6))
ylims!(ax, -14, nothing)
ax2 = Axis(fig[1, 2]; title = "Each farm in the same hours", xlabel = "Realised output, share of the farm's capacity",
           yticks = (1:4, ["bus $(row["bus"])" for row in farms]), xticks = 0:0.25:1)
for j in eachindex(farms)
    values = sort([num(row["w$(j)_pu"]) for row in hours])
    scatter!(ax2, values, fill(Float64(j), length(values)) .+ 0.5 .* (rand(length(values)) .- 0.5); color = (GRAY3, 0.25), markersize = 3)
    quartiles = quantile(values, [0.25, 0.5, 0.75])
    lines!(ax2, quartiles[[1, 3]], [j + 0.36, j + 0.36]; color = INK, linewidth = 2)
    scatter!(ax2, [quartiles[2]], [j + 0.36]; color = ACCENT, markersize = 8)
end
note(ax2, 0.0, 4.75, "bar: middle half of the hours, red dot: median"; align = (:left, :center))
ylims!(ax2, 0.5, 4.95)
colsize!(fig.layout, 1, Relative(0.56))
write_figure(fig, "fig_gmlc_wind")

# ------------------------------------------------------------------ cost above StochD
fig = Figure(size = (1100, 440))
for (i, (suffix, title)) in enumerate(VARIANTS)
    rows = variant_rows(suffix)
    x = [row.pen for row in rows]
    ax = Axis(fig[1, i]; title, xlabel = "Wind power penetration, %", yticks = 0:2:10,
              ylabel = i == 1 ? "Expected cost above StochD, %" : "", yticklabelsvisible = i == 1, yticksvisible = i == 1,
              leftspinevisible = i == 1)
    hlines!(ax, [0.0]; color = GRAY3, linewidth = 1)
    series = [(:convd, "ConvD", INK), (:vb, "VB", BLUE), (:impd, "ImpD", ACCENT)]
    ends = Float64[]
    for (field, label, color) in series
        y = [100 * (getfield(row, field) / row.stochd - 1) for row in rows]
        lines!(ax, x, y; color, linewidth = 1.5)
        scatter!(ax, x, y; color, markersize = 5)
        push!(ends, y[end])
    end
    label_y = copy(ends)                                   # keep the VB and ImpD labels apart
    label_y[2] = max(label_y[2], label_y[3] + 0.55FS)
    for (k, (_, label, color)) in enumerate(series)
        text!(ax, x[end] + 0.5, label_y[k]; text = label, align = (:left, :center), fontsize = 13FS, color)
    end
    text!(ax, x[end] + 0.5, -0.45; text = "StochD", align = (:left, :center), fontsize = 13FS, color = GRAY3)
    worst = argmax([row.convd / row.stochd for row in rows])
    note(ax, x[1], 9.6, "ConvD at most $(round(100 * (rows[worst].convd / rows[worst].stochd - 1); digits = 1))%" * (SLIDES ? "" : " above StochD") * "\n" *
         "ImpD at most $(round(100 * maximum(row.impd / row.stochd - 1 for row in rows); digits = 2))%"; align = (:left, :top))
    ylims!(ax, -0.9, 10)
    xlims!(ax, x[1] - 1, x[end] + 5.5FS)
end
SLIDES || Label(fig[0, 1:2], "RTS-GMLC: expected cost above StochD at two demand levels";
      fontsize = 15FS, halign = :left, tellwidth = false)
write_figure(fig, "fig_gmlc_costs")

# ------------------------------------------------------------------ MILP: time to a proof
fig = Figure(size = SLIDES ? (560, 360) : (820, 420))      # slides: a half-width column
ax = Axis(fig[1, 1]; title = SLIDES ? "" : "RTS-GMLC: time for the bilevel MILP (SOS1) to prove ImpD optimal, from a warm start",
          xlabel = "Wind power penetration, %", ylabel = "Minutes", yticks = 0:10:60, xticks = 10:10:50)
for (k, (suffix, title)) in enumerate(VARIANTS)
    rows = variant_rows(suffix)
    color = k == 1 ? GRAY3 : INK
    x, y = [row.pen for row in rows], [row.seconds / 60 for row in rows]
    lines!(ax, x, y; color, linewidth = 1)
    scatter!(ax, x, y; color = [row.optimal ? color : PAPER for row in rows], strokecolor = color, strokewidth = 1.2, markersize = 9)
    text!(ax, x[end] + 0.6, y[end]; text = SLIDES ? (k == 1 ? "0.6 of peak" : "0.9 of peak") : (k == 1 ? "demand 0.6 of peak" : "demand 0.9 of peak"), color, fontsize = 12FS, align = (:left, :center))
end
note(ax, 10, 58, SLIDES ? "filled: proven optimal\nopen: time limit, gap left" :
     "filled: proven optimal; open: stopped at the limit with a gap left\n" *
     "without a warm start neither SOS1 nor big-M finds a feasible point in 5 minutes"; align = (:left, :top))
xlims!(ax, 8, SLIDES ? 60 : 56)
ylims!(ax, 0, 62)
write_figure(fig, "fig_gmlc_milp")
println("wrote ", join(stem_of.(["fig_gmlc_network", "fig_gmlc_wind", "fig_gmlc_costs", "fig_gmlc_milp"]), ", "), " (.pdf, .png)")
