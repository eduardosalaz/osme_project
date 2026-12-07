#=
Figures for the conventional market with virtual bidding (results of
scripts/virtual_bidding.jl), drawn after Tufte like the others (src/tufte.jl).

  figs_virtual_all     expected cost against penetration for the four designs in the two
                       cases without congestion: ConvD black, StochD grey, ImpD red and the
                       market with virtual bidding (VB) blue, labelled at the line ends
  fig_virtual_curve    the one curve behind the comparison, at CURVE_PEN: expected cost
                       against q, the zero-price energy cleared day-ahead (top), and the
                       interval of the load-weighted price gap over all valid duals
                       (bottom). ConvD sits at the forecast, ImpD at the minimum of the
                       cost, VB where the gap crosses zero
  fig_virtual_grid     the congested case at GRID_PEN: the two-cap grid, shaded by the
                       smallest valid |gap|, with the cost contours, the ConvD and ImpD
                       caps and the grid point of smallest gap

Run: julia --project=. scripts/plots_virtual.jl          (writes .pdf and .png to figures/)
     julia --project=. scripts/plots_virtual.jl slides   (slide versions, <stem>_slides)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
const SLIDES = "slides" in ARGS     # slide versions: larger text, no figure title (the frame has one),
const FS = SLIDES ? 1.8 : 1.0        # written as <stem>_slides
stem_of(name) = SLIDES ? name * "_slides" : name
tufte_theme!(; scale = FS)

const BLUE = colorant"#2f5d8a"      # the fourth design; red stays with ImpD
const CURVE_PEN = 0.375
const GRID_PEN = 0.275

column(rows, name) = [num(row[name]) for row in rows]
uncongested = [case for case in CASES if !case.congested]

# ------------------------------------------------------------------ cost against penetration
fig = Figure(size = (1100, 440))
for (i, case) in enumerate(uncongested)
    rows = read_csv(results_path("virtual_summary_$(case.file).csv"))
    x = 100 .* column(rows, "penetration")
    ax = Axis(fig[1, i]; title = case.title, xlabel = "Wind power penetration, %", yticks = 0:2000:6000,
              ylabel = i == 1 ? "Expected cost, \$" : "", yticklabelsvisible = i == 1, yticksvisible = i == 1,
              leftspinevisible = i == 1)
    series = [("convd", "ConvD", INK), ("stochd", "StochD", GRAY3), ("vb_cost_lo", "VB", BLUE), ("impd_sweep", "ImpD", ACCENT)]
    ends = [column(rows, name)[end] for (name, _, _) in series]
    for (name, label, color) in series
        y = column(rows, name)
        lines!(ax, x, y; color, linewidth = 1.5)
        scatter!(ax, x, y; color, markersize = 5)
    end
    # labels at the line ends, pushed apart where two lines end close together
    order = sortperm(ends)
    label_y = copy(ends)
    for k in 2:length(order)
        label_y[order[k]] = max(label_y[order[k]], label_y[order[k-1]] + 330FS)
    end
    for (k, (_, label, color)) in enumerate(series)
        text!(ax, x[end] + 0.4, label_y[k]; text = label, align = (:left, :center), fontsize = 13FS, color)
    end
    ylims!(ax, 0, 7000)
    xlims!(ax, x[1] - 1, x[end] + 4FS)
end
SLIDES || Label(fig[0, 1:2], "Expected cost of the four designs without congestion (VB: conventional market with virtual bidding)";
      fontsize = 15FS, halign = :left, tellwidth = false)
save(figure_path(stem_of("figs_virtual_all") * ".pdf"), fig)
save(figure_path(stem_of("figs_virtual_all") * ".png"), fig; px_per_unit = 2)

# ------------------------------------------------------------------ the curve cost(q) and the gap
fig = Figure(size = (1100, 620))
for (i, case) in enumerate(uncongested)
    summary = only(filter(row -> num(row["penetration"]) == CURVE_PEN, read_csv(results_path("virtual_summary_$(case.file).csv"))))
    sweep = sort(filter(row -> num(row["penetration"]) == CURVE_PEN, read_csv(results_path("virtual_sweep_$(case.file).csv")));
                 by = row -> num(row["q"]))
    q_forecast, q_impd, q_vb = num(summary["forecast"]), num(summary["impd_sweep_q"]), num(summary["vb_q_lo"])
    window = filter(row -> q_impd - 150 <= num(row["q"]) <= q_forecast + (SLIDES ? 30 : 60), sweep)
    q, cost = column(window, "q"), column(window, "total")
    gap_lo, gap_hi = column(window, "gap_lo"), column(window, "gap_hi")

    ax = Axis(fig[1, i]; title = "$(case.title), $(round(100CURVE_PEN; digits = 1))% penetration",
              ylabel = i == 1 ? (SLIDES ? "Cost, \$" : "Expected cost, \$") : "", xticklabelsvisible = false, xticksvisible = false,
              bottomspinevisible = false)
    lines!(ax, q, cost; color = GRAY3, linewidth = 1.5)
    # slides: one-line labels, ConvD's to the left of its point so it stays inside the axis
    marks = [(q_forecast, num(summary["convd"]), SLIDES ? "ConvD" : "ConvD\nthe forecast", INK, SLIDES ? (:right, :bottom) : (:left, :bottom)),
             (q_impd, num(summary["impd_sweep"]), SLIDES ? "ImpD" : "ImpD\nlowest cost", ACCENT, (:right, :top)),
             (q_vb, num(summary["vb_cost_lo"]), SLIDES ? "VB" : "VB\nλD = E[λB]", BLUE, (:left, :top))]
    for (x, y, label, color, align) in marks
        scatter!(ax, [x], [y]; color, markersize = 10)
        offset = align[2] == :bottom ? (align[1] == :right ? (-6, 6) : (6, 6)) : align[1] == :right ? (-4, -8) : (4, -8)
        text!(ax, x, y; text = label, color, fontsize = 12FS, align, offset)
    end
    note(ax, q[1], maximum(cost), "StochD $(fmt(num(summary["stochd"]))) \$"; align = (:left, :top))
    ylims!(ax, minimum(cost) - 0.16FS * (maximum(cost) - minimum(cost)), nothing)      # room for the labels under the curve

    ax2 =Axis(fig[2, i]; xlabel = SLIDES ? "q, MW" : "q: zero-price energy cleared day-ahead, MW",
               ylabel = i == 1 ? (SLIDES ? "Gap, \$/MWh" : "Price gap λD − E[λB], \$/MWh") : "")
    band!(ax2, q, gap_lo, gap_hi; color = GRAY2)
    lines!(ax2, q, gap_lo; color = GRAY3, linewidth = 1)
    lines!(ax2, q, gap_hi; color = GRAY3, linewidth = 1)
    hlines!(ax2, [0.0]; color = INK, linewidth = 0.6)
    for (x, _, _, color, _) in marks
        vlines!(ax2, [x]; color, linewidth = 0.8, linestyle = :dot)
    end
    i == 1 && note(ax2, q[1], minimum(gap_lo), SLIDES ? "range over all valid duals" :
                   "range over all valid duals\n(it widens at the kinks of the price curves)"; align = (:left, :bottom))
    linkxaxes!(ax, ax2)
    rowsize!(fig.layout, 2, Relative(0.4))
end
SLIDES || Label(fig[0, 1:2], "Expected cost and price gap against q, with the q of ConvD, ImpD and virtual bidding (VB)";
      fontsize = 15FS, halign = :left, tellwidth = false)
save(figure_path(stem_of("fig_virtual_curve") * ".pdf"), fig)
save(figure_path(stem_of("fig_virtual_curve") * ".png"), fig; px_per_unit = 2)

# ------------------------------------------------------------------ the congested case: two-cap grid
case = CASES[3]
summary = only(filter(row -> num(row["penetration"]) == GRID_PEN, read_csv(results_path("virtual_summary_$(case.file).csv"))))
rows = filter(row -> num(row["penetration"]) == GRID_PEN, read_csv(results_path("virtual_sweep_$(case.file).csv")))
grid = rows[1:end-2]                       # the last two rows are the ConvD and ImpD caps
caps5, caps7 = sort(unique(column(grid, "cap5"))), sort(unique(column(grid, "cap7")))
lookup = Dict((num(row["cap5"]), num(row["cap7"])) => row for row in grid)
gap = [min(num(lookup[(a, b)]["min_abs_gap"]), 10.0) for a in caps5, b in caps7]
cost = [num(lookup[(a, b)]["total"]) for a in caps5, b in caps7]
fig = Figure(size = SLIDES ? (560, 460) : (720, 560))      # slides: a half-width column
ax = Axis(fig[1, 1]; title = SLIDES ? "$(round(100GRID_PEN; digits = 1))% penetration" :
                                      "$(case.title), $(round(100GRID_PEN; digits = 1))% penetration",
          xlabel = "Cap at bus 5, MW", ylabel = "Cap at bus 7, MW", aspect = DataAspect())
heat = heatmap!(ax, caps5, caps7, gap; colormap = cgrad([PAPER, GRAY2, GRAY3]), colorrange = (0, 10))
contour!(ax, caps5, caps7, cost; levels = collect(4000.0:500.0:7000.0), color = INK, linewidth = 0.6, labels = true, labelsize = SLIDES ? 13 : 10)
Colorbar(fig[1, 2], heat; label = SLIDES ? "Smallest valid |gap|, \$/MWh" :
         "Smallest valid |λD − E[λB]|, \$/MWh (load-weighted, capped at 10)", height = Relative(0.7))
points = [(num(summary["forecast5"]), num(summary["forecast7"]), "ConvD $(fmt(num(summary["convd"]))) \$", INK),
          (num(summary["impd_cap5"]), num(summary["impd_cap7"]), "ImpD $(fmt(num(summary["impd_milp"]))) \$", ACCENT),
          (num(summary["mingap_cap5"]), num(summary["mingap_cap7"]), "smallest gap $(fmt(num(summary["mingap_cost"]))) \$", BLUE)]
for (x, y, label, color) in points
    scatter!(ax, [x], [y]; color, markersize = 11, strokecolor = PAPER, strokewidth = 1)
    high = y > 0.9maximum(caps7)                  # near the top edge: label below the point
    text!(ax, x, y; text = label, color, fontsize = 12FS, offset = (0, high ? -7 : 7),
          align = (x > 0.6maximum(caps5) ? :right : :left, high ? :top : :bottom))
end
text!(ax, caps5[1], caps7[1]; text = " contours: expected cost, \$", fontsize = 12FS, color = PAPER, align = (:left, :bottom))
save(figure_path(stem_of("fig_virtual_grid") * ".pdf"), fig)
save(figure_path(stem_of("fig_virtual_grid") * ".png"), fig; px_per_unit = 2)
println("wrote ", join(stem_of.(["figs_virtual_all", "fig_virtual_curve", "fig_virtual_grid"]), ", "), " (.pdf, .png)")
