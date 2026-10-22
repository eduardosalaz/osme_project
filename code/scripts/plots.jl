#=
Figures 2a, 2b and 3 of Morales et al. (2014) from results_rts24.csv: expected system
cost against wind penetration for ConvD, StochD and ImpD. Dashed vertical lines mark the
paper's breaking points (38%, 33%, 22%) for comparison.

Setup: ] add CairoMakie
Run:   julia plots.jl     (writes fig2a, fig2b, fig3 and a combined figure to figures/, .pdf and .png)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "cases.jl"))

"Rows of results_rts24.csv as named tuples (penetration in %)."
function read_results(path::AbstractString)
    lines = filter(!isempty, strip.(readlines(path)))
    header = split(lines[1], ",")
    column = Dict(name => i for (i, name) in enumerate(header))
    rows = split.(lines[2:end], ",")
    cell(row, name) = row[column[name]]
    return [(case = String(cell(row, "case")),
             pen = 100 * parse(Float64, cell(row, "penetration")),
             convd = parse(Float64, cell(row, "convd")),
             stochd = parse(Float64, cell(row, "stochd")),
             impd = parse(Float64, cell(row, "impd"))) for row in rows]
end

results = read_results(results_path("results_rts24.csv"))

panels = [(case.label, case.file, case.title, case.paper_break) for case in CASES]

# Same visual encoding as the paper: one line per model, distinct markers.
styles = [(:convd, "ConvD", :circle, :solid),
          (:stochd, "StochD", :rect, :solid),
          (:impd, "ImpD", :utriangle, :solid)]
colors = Makie.wong_colors()

function draw!(ax::Axis, case_label::AbstractString, paper_break::Real)
    rows = filter(row -> row.case == case_label, results)
    for (i, (field, label, marker, linestyle)) in enumerate(styles)
        x = [row.pen for row in rows]
        y = [getfield(row, field) for row in rows]
        scatterlines!(ax, x, y; label, marker, linestyle, color = colors[i], markersize = 9)
    end
    vlines!(ax, [paper_break]; color = :gray50, linestyle = :dash, linewidth = 1)
    text!(ax, paper_break, 0; text = " paper's breaking point", align = (:left, :bottom),
          fontsize = 10, color = :gray40, space = :data)
    ylims!(ax, 0, nothing)
end

for (case_label, file_stem, title, paper_break) in panels
    fig = Figure(size = (560, 400))
    ax = Axis(fig[1, 1]; title, xlabel = "Wind power penetration (%)", ylabel = "Expected cost (\$)")
    draw!(ax, case_label, paper_break)
    axislegend(ax; position = :rt, framevisible = false)
    save(figure_path(file_stem * ".pdf"), fig)
    save(figure_path(file_stem * ".png"), fig; px_per_unit = 2)
end

fig = Figure(size = (1500, 420))
for (i, (case_label, _, title, paper_break)) in enumerate(panels)
    ax = Axis(fig[1, i]; title, xlabel = "Wind power penetration (%)",
              ylabel = i == 1 ? "Expected cost (\$)" : "")
    draw!(ax, case_label, paper_break)
    i == 1 && axislegend(ax; position = :rt, framevisible = false)
end
save(figure_path("figs_all.pdf"), fig)
save(figure_path("figs_all.png"), fig; px_per_unit = 2)
println("wrote fig2a, fig2b, fig3 and figs_all (.pdf, .png)")
