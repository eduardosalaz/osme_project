#=
Plots of the input data of the 24-bus case (Section 3.2 of Morales et al. 2014), read
from data/. No solver is needed.

Drawn after Tufte (the tufte skill: show the data, erase non-data ink, range frames, no
legends, direct labels, grey for context and one red accent on the focal value):

input_offers    (a) the day-ahead supply curve, every block sorted by price, labelled by
                    unit, with the 2000 MW demand and the block it lands on in red, and the
                    residual demand at the paper's breaking points; (b) dot plot of the
                    capacity and the balancing limit R of every unit, sorted by capacity.
input_demand    one row per bus, four small multiples on a shared scale: load, flexible
                    thermal capacity, must-take capacity and wind capacity at one penetration.
input_scenarios the 100 reduced wind scenarios per correlation (bus 7 against bus 5) with
                    the other seeds behind, the weighted marginals of each farm as small
                    multiples, and the weighted distribution of total wind.
input_lines     dot plot of the line ratings, sorted, with the three lines halved in Fig. 3.

Run:  julia --project=. scripts/plot_inputs.jl   (writes figures/input_*.pdf and .png)
=#

using CairoMakie, Statistics
include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
tufte_theme!()

const TOTAL_DEMAND = 2000.0
const SHOW_PENETRATION = 0.30      # wind capacity drawn in the demand figure

# ---- data ----------------------------------------------------------------------------
generators = read_csv(joinpath(DATA_DIR, "generators.csv"))
blocks = read_csv(joinpath(DATA_DIR, "offer_blocks.csv"))
loads = read_csv(joinpath(DATA_DIR, "loads.csv"))
lines = read_csv(joinpath(DATA_DIR, "lines.csv"))

nunits = length(generators)
unit_bus = [int(g["bus"]) for g in generators]
unit_cap = [num(g["capacity_MW"]) for g in generators]
unit_rup = [num(g["R_up_MW"]) for g in generators]
unit_rdn = [num(g["R_down_MW"]) for g in generators]
unit_fuel = [g["fuel"] for g in generators]
unit_mt = [g["must_take"] == "1" for g in generators]

blk_unit = [int(b["unit"]) for b in blocks]
blk_size = [num(b["size_MW"]) for b in blocks]
blk_price = [num(b["price_USD_per_MWh"]) for b in blocks]

load_bus = [int(l["bus"]) for l in loads]
load_mw = [TOTAL_DEMAND * num(l["share_pct"]) / 100 for l in loads]
demand = zeros(24); demand[load_bus] .= load_mw

"Scenario file as (prob, w5, w7) vectors."
function read_scenarios(path)
    rows = read_csv(path)
    return (prob = [num(r["prob"]) for r in rows], w5 = [num(r["w5_pu"]) for r in rows],
            w7 = [num(r["w7_pu"]) for r in rows])
end
wmean(x, p) = sum(p .* x) / sum(p)
function wcor(x, y, p)
    mx, my = wmean(x, p), wmean(y, p)
    return sum(p .* (x .- mx) .* (y .- my)) / sqrt(sum(p .* (x .- mx) .^ 2) * sum(p .* (y .- my) .^ 2))
end
"Per-farm capacity that gives `pen` penetration with the scenario set `s` (as in load_rts24)."
farm_capacity(s, pen) = pen * TOTAL_DEMAND / (wmean(s.w5, s.prob) + wmean(s.w7, s.prob))

rhos = [0.35, 0.75]
base = Dict(rho => read_scenarios(joinpath(DATA_DIR, "wind_scenarios_rho$(round(Int, 100rho)).csv")) for rho in rhos)
seed_file(rho, seed) = joinpath(SCEN_DIR, "wind_rho$(round(Int, 100rho))_seed$seed.csv")
others = Dict(rho => [read_scenarios(seed_file(rho, seed)) for seed in 1:4 if isfile(seed_file(rho, seed))] for rho in rhos)

# ---- figure 1: offers ----------------------------------------------------------------
fig = Figure(size = (1400, 520))

# (a) merit order. Units with identical block prices are labelled as one family.
ax = Axis(fig[1, 1]; title = "(a) Day-ahead supply curve: 39 blocks of 12 units, sorted by price",
          xlabel = "Cumulative offered quantity, MW", ylabel = "Offer price, \$/MWh",
          xticks = 0:500:3000, yticks = 0:10:30)
order = sortperm(collect(zip(blk_price, blk_unit)))
x_left = zeros(length(blocks)); x_right = zeros(length(blocks))
let x0 = 0.0
    for k in order
        x_left[k] = x0; x0 += blk_size[k]; x_right[k] = x0
    end
end
total_offer = maximum(x_right)
marginal = order[findfirst(k -> x_right[k] >= TOTAL_DEMAND, order)]   # block the demand lands on, no wind
for k in order
    fill = k == marginal ? ACCENT : GRAY2
    poly!(ax, Rect(x_left[k], 0.0, blk_size[k], blk_price[k]); color = fill, strokecolor = PAPER, strokewidth = 0.6)
end
# step outline on top of the fills
xs = Float64[]; ys = Float64[]
for k in order
    push!(xs, x_left[k], x_right[k]); push!(ys, blk_price[k], blk_price[k])
end
lines!(ax, xs, ys; color = INK, linewidth = 1)
families = [([8, 9, 10], "nuclear and hydro, must-take\n1100 MW at 0 \$/MWh", 0, 0.8),
            ([6, 7, 11], "U6 U7 U11 coal", 0, 1.2), ([12], "U12 coal", 60, 2.6),
            ([1, 2], "U1 U2 coal", 0, 1.2), ([4], "U4 oil", -120, 1.2), ([3], "U3 oil", 60, 2.2),
            ([5], "U5 oil", -110, -4.0)]
for (units, label, dx, dy) in families
    ks = findall(in(units), blk_unit)
    xc = (minimum(x_left[ks]) + maximum(x_right[ks])) / 2
    note(ax, xc + dx, maximum(blk_price[ks]) + dy, label; align = (:center, :bottom), color = INK)
end
vlines!(ax, [TOTAL_DEMAND]; color = ACCENT, linewidth = 1)
text!(ax, TOTAL_DEMAND, 31.5; text = " demand, 2000 MW", align = (:left, :top), fontsize = 12, color = ACCENT)
text!(ax, TOTAL_DEMAND, 31.5; text = "without wind the demand lands on \nthe $(round(blk_price[marginal]; digits = 2)) \$/MWh block of U6, U7, U11 ",
      align = (:right, :top), fontsize = 12, color = ACCENT)
note(ax, 1400, 24.8, "dotted: demand minus forecast wind at the paper's breaking points"; align = (:center, :bottom))
for (case, s, align) in ((CASES[1], base[0.35], (:right, :bottom)), (CASES[3], base[0.75], (:left, :bottom)))
    residual = TOTAL_DEMAND * (1 - case.paper_break / 100)
    lines!(ax, [residual, residual], [0, 22]; color = GRAY3, linewidth = 0.6, linestyle = :dot)
    label = align[1] == :right ? "$(case.paper_break)%, $(case.file) " : " $(case.paper_break)%, $(case.file)"
    note(ax, residual, 22.3, label; align)
end
xlims!(ax, -20, total_offer * 1.03); ylims!(ax, 0, 32)

# (b) dot plot: capacity and the balancing limit per unit, sorted by capacity
all(unit_rup .== unit_rdn) || error("R_up differs from R_down for some unit: draw both")
sorted = sortperm(unit_cap; rev = true)
rows = [Int(findfirst(==(u), sorted)) for u in 1:nunits]      # row of unit u, 1 at the top
ax = Axis(fig[1, 2]; title = "(b) Capacity and balancing limit R per unit, MW (R up = R down)",
          xticks = 0:200:600, yticks = (1:nunits, ["U$(u) $(unit_fuel[u]), bus $(unit_bus[u])" for u in sorted]),
          yreversed = true, leftspinevisible = false, yticksvisible = false, yticklabelcolor = INK)
for u in 1:nunits
    r = rows[u]
    lines!(ax, [0, unit_cap[u]], [r, r]; color = GRAY2, linewidth = 0.6)
    scatter!(ax, [unit_cap[u]], [r]; color = INK, markersize = 8)
    text!(ax, unit_cap[u] + 10, r; text = fmt(unit_cap[u]), align = (:left, :center), fontsize = 12, color = GRAY3)
    scatter!(ax, [unit_rup[u]], [r]; color = ACCENT, markersize = 8)
    unit_mt[u] || text!(ax, unit_rup[u] + 10, r; text = fmt(unit_rup[u]), align = (:left, :center), fontsize = 12, color = ACCENT)
end
text!(ax, 12, rows[8]; text = "must-take, R = 0 (U8, U9, U10)", align = (:left, :center), fontsize = 12, color = ACCENT)
note(ax, 15, 0.1, "black: capacity   red: R, the most a unit can move up or down in balancing"; align = (:left, :center))
xlims!(ax, -5, 680); ylims!(ax, nunits + 0.7, -0.4)
colsize!(fig.layout, 1, Relative(0.6))
save(figure_path("input_offers.pdf"), fig)
save(figure_path("input_offers.png"), fig; px_per_unit = 2)

# ---- figure 2: demand and installed generation per bus, four small multiples -----------
fig = Figure(size = (1200, 620))
cap_per_farm = farm_capacity(base[0.35], SHOW_PENETRATION)
flex_cap = zeros(24); must_cap = zeros(24); wind_cap = zeros(24)
for u in 1:nunits
    (unit_mt[u] ? must_cap : flex_cap)[unit_bus[u]] += unit_cap[u]
end
wind_cap[5] = wind_cap[7] = cap_per_farm
columns = [("Load", demand, INK), ("Flexible thermal capacity", flex_cap, INK),
           ("Must-take capacity (nuclear, hydro)", must_cap, INK),
           ("Wind capacity at $(round(Int, 100SHOW_PENETRATION))% penetration", wind_cap, ACCENT)]
Label(fig[0, 1:4], "Demand, 2000 MW in total, and installed generation per bus, MW. Buses in RTS order; 1 to 10 are the 138 kV south, 11 to 24 the 230 kV north.";
      fontsize = 15, halign = :left, tellwidth = false)
for (j, (title, values, color)) in enumerate(columns)
    local ax = Axis(fig[1, j]; title, xticks = 0:200:600, yreversed = true, leftspinevisible = false, yticksvisible = false,
              yticks = (1:24, string.(1:24)), yticklabelcolor = j == 1 ? INK : PAPER)
    for b in 1:24
        values[b] > 0 || continue
        lines!(ax, [0, values[b]], [b, b]; color = GRAY2, linewidth = 0.6)
        scatter!(ax, [values[b]], [b]; color, markersize = 7)
        text!(ax, values[b] + 12, b; text = fmt(values[b]), align = (:left, :center), fontsize = 11, color = color == ACCENT ? ACCENT : GRAY3)
    end
    hlines!(ax, [10.5]; color = RULE, linewidth = 0.6)
    j == 1 && note(ax, 760, 10.5, "138 kV\n230 kV"; align = (:right, :center))
    j == 4 && note(ax, 760, 6, "$(fmt(cap_per_farm)) MW per farm, equal at both buses"; align = (:right, :center), color = ACCENT)
    xlims!(ax, -5, 770); ylims!(ax, 24.7, 0.3)
    sum(values) > 0 && note(ax, 760, 24.5, "total $(fmt(sum(values)))"; align = (:right, :center))
end
save(figure_path("input_demand.pdf"), fig)
save(figure_path("input_demand.png"), fig; px_per_unit = 2)

# ---- figure 3: wind scenarios ---------------------------------------------------------
fig = Figure(size = (1300, 900))
nbins = 25
edges = range(0, 1; length = nbins + 1)
centers = (edges[1:end-1] .+ edges[2:end]) ./ 2
"Probability-weighted histogram on `edges`."
function whist(x, p)
    h = zeros(nbins)
    for (xi, pi) in zip(x, p)
        h[clamp(searchsortedlast(edges, xi), 1, nbins)] += pi
    end
    return h ./ sum(p)
end
Label(fig[0, 1:3], "Wind scenarios: 100 reduced from 10,000 Beta samples per correlation ρ (seed 2014); grey, the same for seeds 1 to 4";
      fontsize = 15, halign = :left, tellwidth = false)
for (j, rho) in enumerate(rhos)
    s = base[rho]
    local ax = Axis(fig[1, j]; title = "ρ = $rho, output per unit of capacity", xlabel = "farm at bus 5",
                    ylabel = "farm at bus 7", aspect = 1, xticks = 0:0.5:1, yticks = 0:0.5:1)
    for o in others[rho]
        scatter!(ax, o.w5, o.w7; markersize = 4, color = GRAY2)
    end
    scatter!(ax, s.w5, s.w7; markersize = 6, color = INK)
    m5, m7 = wmean(s.w5, s.prob), wmean(s.w7, s.prob)
    scatter!(ax, [m5], [m7]; color = ACCENT, markersize = 11)
    text!(ax, m5 - 0.03, m7; text = "weighted mean $(round(m5; digits = 3)), $(round(m7; digits = 3))\nweighted correlation $(round(wcor(s.w5, s.w7, s.prob); digits = 2))",
          align = (:right, :center), fontsize = 12, color = ACCENT)
    note(ax, 0.0, 0.02, "probabilities $(round(minimum(s.prob); digits = 3)) to $(round(maximum(s.prob); digits = 3)),\nsee the marginals below";
         align = (:left, :bottom))
    xlims!(ax, -0.02, 1.02); ylims!(ax, -0.02, 1.02)

    for (i, (farm, x, beta)) in enumerate((("bus 5", s.w5, "Beta(0.71, 0.08)"), ("bus 7", s.w7, "Beta(3.78, 1.62)")))
        local axh = Axis(fig[1 + i, j]; title = "ρ = $rho, weighted marginal of the farm at $farm, $beta",
                         xticks = 0:0.5:1, yticks = 0:0.4:0.8, xlabel = i == 2 ? "output per unit of capacity" : "")
        h = whist(x, s.prob)
        barplot!(axh, centers, h; width = 0.03, color = INK, gap = 0)
        k = argmax(h)
        peak = "$(round(h[k]; digits = 2)) at $(round(centers[k]; digits = 2))"
        if h[k] > 0.4
            text!(axh, centers[k] - 0.03, h[k]; text = peak, align = (:right, :top), fontsize = 12, color = GRAY3)
        else
            text!(axh, centers[k], h[k] + 0.03; text = peak, align = (:center, :bottom), fontsize = 12, color = GRAY3)
        end
        xlims!(axh, -0.02, 1.02); ylims!(axh, 0, 0.8)
    end
end
ax = Axis(fig[1:3, 3]; title = "Total wind over its forecast, cumulative probability",
          xlabel = "(w5 + w7) / E[w5 + w7]", xticks = 0.25:0.25:1.25, yticks = 0:0.25:1)
curves = Dict()
for (rho, color) in zip(rhos, (INK, GRAY3))
    s = base[rho]
    total = (s.w5 .+ s.w7) ./ (wmean(s.w5, s.prob) + wmean(s.w7, s.prob))
    o = sortperm(total)
    cdf = cumsum(s.prob[o]) ./ sum(s.prob)
    stairs!(ax, total[o], cdf; step = :post, color, linewidth = 1.5)
    curves[rho] = (total[o], cdf)
end
# direct labels where the two curves are furthest apart
cdf_at(rho, x) = (c = curves[rho]; i = searchsortedlast(c[1], x); i == 0 ? 0.0 : c[2][i])
text!(ax, 0.5, cdf_at(0.75, 0.5) + 0.02; text = "ρ = 0.75 ", align = (:right, :bottom), fontsize = 13, color = GRAY3)
text!(ax, 0.75, cdf_at(0.35, 0.75) - 0.02; text = " ρ = 0.35", align = (:left, :top), fontsize = 13, color = INK)
vlines!(ax, [1.0]; color = ACCENT, linewidth = 0.8)
p_below = Dict(rho => sum(base[rho].prob[(base[rho].w5 .+ base[rho].w7) ./ (wmean(base[rho].w5, base[rho].prob) + wmean(base[rho].w7, base[rho].prob)) .< 1]) for rho in rhos)
text!(ax, 0.99, 0.7; text = "forecast, the wind ConvD schedules\nday-ahead. Below it with probability\n$(round(p_below[0.35]; digits = 2)) (ρ = 0.35) and $(round(p_below[0.75]; digits = 2)) (ρ = 0.75)",
      align = (:right, :center), fontsize = 12, color = ACCENT)
xlims!(ax, 0.05, 1.3); ylims!(ax, 0, 1.02)
rowsize!(fig.layout, 1, Relative(0.55))
colsize!(fig.layout, 3, Relative(0.3))
save(figure_path("input_scenarios.pdf"), fig)
save(figure_path("input_scenarios.png"), fig; px_per_unit = 2)

# ---- figure 4: line ratings, dot plot sorted by rating ----------------------------------
nl = length(lines)
cap_base = [num(l["capacity_base_MW"]) for l in lines]
cap_cong = [num(l["capacity_congested_MW"]) for l in lines]
from = [int(l["from_bus"]) for l in lines]; to = [int(l["to_bus"]) for l in lines]
ncirc = [int(l["n_circuits"]) for l in lines]
halved = cap_cong .< cap_base
labels = ["$(from[i]) to $(to[i])" * (ncirc[i] > 1 ? ", $(ncirc[i]) circuits" : "") for i in 1:nl]
order = sortperm(collect(zip(-cap_base, from, to)))
fig = Figure(size = (900, 820))
ax = Axis(fig[1, 1]; title = "Line ratings, MW, sorted. Red: the three lines halved to 200 MW in the congested case of Fig. 3",
          xticks = [0, 175, 350, 500, 1000], yticks = (1:nl, labels[order]), yreversed = true,
          leftspinevisible = false, yticksvisible = false, yticklabelcolor = INK)
for (r, i) in enumerate(order)
    lines!(ax, [0, cap_base[i]], [r, r]; color = GRAY2, linewidth = 0.6)
    scatter!(ax, [cap_base[i]], [r]; color = halved[i] ? GRAY3 : INK, markersize = 7)
    if halved[i]
        lines!(ax, [cap_cong[i], cap_base[i]], [r, r]; color = ACCENT, linewidth = 1)
        scatter!(ax, [cap_cong[i]], [r]; color = ACCENT, markersize = 8)
    end
end
r_first = findfirst(i -> halved[i], order)
text!(ax, cap_base[order[r_first]] + 15, r_first; text = "halved to $(fmt(cap_cong[order[r_first]])) MW in Fig. 3",
      align = (:left, :center), fontsize = 12, color = ACCENT)
xlims!(ax, -5, 1050); ylims!(ax, nl + 0.7, 0.3)
save(figure_path("input_lines.pdf"), fig)
save(figure_path("input_lines.png"), fig; px_per_unit = 2)

println("wrote input_offers, input_demand, input_scenarios and input_lines (.pdf, .png) to figures/")
