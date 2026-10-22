#=
Figures for the optimistic vs pessimistic experiment (results/results_pessimistic.csv): the same
three panels as plots.jl, without tie-breaking offsets. For ConvD and ImpD the band spans
the expected cost under the best (optimistic) and worst (pessimistic) tie-break of the
day-ahead clearing; StochD has no ties to break. "ImpD, hedged cap" is the worst-case cost
of the cap that minimizes the worst case (grid search, refined by refine_pessimistic.jl
where results/pessimistic_refined.csv exists), i.e. the pessimistic bilevel.

Run: julia plots_pessimistic.jl   (writes fig_pess_2a, fig_pess_2b, fig_pess_3, figs_pess_all to figures/)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "cases.jl"))

"Rows of results_pessimistic.csv as named tuples (penetration in %)."
function read_results(path::AbstractString)
    lines = filter(!isempty, strip.(readlines(path)))
    header = split(lines[1], ",")
    column = Dict(name => i for (i, name) in enumerate(header))
    rows = split.(lines[2:end], ",")
    cell(row, name) = parse(Float64, row[column[name]])
    return [(case = String(row[column["case"]]), pen = 100cell(row, "penetration"), stochd = cell(row, "stochd"),
             convd_opt = cell(row, "convd_opt"), convd_pess = cell(row, "convd_pess"),
             impd_opt = cell(row, "impd_opt"), impd_pess = cell(row, "impd_opt_pess"),
             impd_hedged = cell(row, "impd_pess_grid")) for row in rows]
end

results = read_results(results_path("results_pessimistic.csv"))

# Where refine_pessimistic.jl has run, its pattern-search cap replaces the grid cap.
let refined_path = results_path("pessimistic_refined.csv")
    if isfile(refined_path)
        lines = filter(!isempty, strip.(readlines(refined_path)))
        header = split(lines[1], ",")
        column = Dict(name => i for (i, name) in enumerate(header))
        refined = Dict((String(row[column["case"]]), 100 * parse(Float64, row[column["penetration"]])) =>
                       parse(Float64, row[column["refined_pess"]])
                       for row in split.(lines[2:end], ","))
        global results = [haskey(refined, (row.case, row.pen)) ?
                          merge(row, (impd_hedged = refined[(row.case, row.pen)],)) : row for row in results]
        println("using refined hedged caps at $(length(refined)) points")
    end
end

panels = [(case.label, "fig_pess_" * case.file[4:end], case.title, case.paper_break) for case in CASES]
colors = Makie.wong_colors()

function draw!(ax::Axis, case_label::AbstractString, paper_break::Real)
    rows = sort(filter(row -> row.case == case_label, results); by = row -> row.pen)
    x = [row.pen for row in rows]
    # ConvD: band between best and worst tie-break
    band!(ax, x, [row.convd_opt for row in rows], [row.convd_pess for row in rows]; color = (colors[1], 0.25))
    scatterlines!(ax, x, [row.convd_pess for row in rows]; label = "ConvD, worst tie-break", marker = :circle,
                  color = colors[1], markersize = 9)
    scatterlines!(ax, x, [row.convd_opt for row in rows]; label = "ConvD, best tie-break", marker = :circle,
                  color = colors[1], linestyle = :dash, markersize = 9, strokecolor = colors[1],
                  strokewidth = 1, markercolor = :white)
    # StochD: reference
    scatterlines!(ax, x, [row.stochd for row in rows]; label = "StochD", marker = :rect, color = colors[2], markersize = 9)
    # ImpD at the optimistic (paper's) cap: band between best and worst tie-break
    band!(ax, x, [row.impd_opt for row in rows], [row.impd_pess for row in rows]; color = (colors[3], 0.25))
    scatterlines!(ax, x, [row.impd_pess for row in rows]; label = "ImpD cap, worst tie-break", marker = :utriangle,
                  color = colors[3], markersize = 9)
    scatterlines!(ax, x, [row.impd_opt for row in rows]; label = "ImpD cap, best tie-break (paper's MILP)", marker = :utriangle,
                  color = colors[3], linestyle = :dash, markersize = 9, strokecolor = colors[3],
                  strokewidth = 1, markercolor = :white)
    # pessimistic bilevel: the cap chosen against the worst tie-break
    scatter!(ax, x, [row.impd_hedged for row in rows]; label = "ImpD, hedged cap (worst case)", marker = :xcross,
             color = colors[6], markersize = 11)
    vlines!(ax, [paper_break]; color = :gray50, linestyle = :dash, linewidth = 1)
    text!(ax, paper_break, 0; text = " paper's breaking point", align = (:left, :bottom),
          fontsize = 10, color = :gray40, space = :data)
    ylims!(ax, 0, nothing)
end

for (case_label, file_stem, title, paper_break) in panels
    fig = Figure(size = (620, 440))
    ax = Axis(fig[1, 1]; title, xlabel = "Wind power penetration (%)", ylabel = "Expected cost (\$)")
    draw!(ax, case_label, paper_break)
    axislegend(ax; position = :rt, framevisible = false, labelsize = 10)
    save(figure_path(file_stem * ".pdf"), fig)
    save(figure_path(file_stem * ".png"), fig; px_per_unit = 2)
end

fig = Figure(size = (1500, 480))
for (i, (case_label, _, title, paper_break)) in enumerate(panels)
    ax = Axis(fig[1, i]; title, xlabel = "Wind power penetration (%)",
              ylabel = i == 1 ? "Expected cost (\$)" : "")
    draw!(ax, case_label, paper_break)
end
Legend(fig[2, 1:3], fig.content[1]; orientation = :horizontal, framevisible = false, nbanks = 2, labelsize = 11)
Label(fig[0, 1:3], "No tie-breaking offsets: cost under the best and worst tie-break of the day-ahead clearing";
      fontsize = 14)
save(figure_path("figs_pess_all.pdf"), fig)
save(figure_path("figs_pess_all.png"), fig; px_per_unit = 2)
println("wrote fig_pess_2a, fig_pess_2b, fig_pess_3 and figs_pess_all (.pdf, .png)")
