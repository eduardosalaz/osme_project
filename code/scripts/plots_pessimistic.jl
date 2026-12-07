#=
Figures for the optimistic vs pessimistic experiment (results/results_pessimistic.csv): the same
three panels as plots.jl, without tie-breaking offsets. For ConvD and ImpD the band spans
the expected cost under the best (optimistic) and worst (pessimistic) tie-break of the
day-ahead clearing; StochD has no ties to break. "ImpD, hedged cap" is the worst-case cost
of the cap that minimizes the worst case (grid search, refined by refine_pessimistic.jl
where results/pessimistic_refined.csv exists), i.e. the pessimistic bilevel.

Drawn after Tufte (src/tufte.jl): ConvD band in grey with a black edge, StochD a grey
line, ImpD band in red, the hedged cap as red crosses, all labelled at the line ends.

Run: julia --project=. scripts/plots_pessimistic.jl   (writes fig_pess_2a, fig_pess_2b, fig_pess_3, figs_pess_all to figures/)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
tufte_theme!()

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
const YMAX = 8000
const YTICKS = 0:2000:8000
let top = maximum(filter(isfinite, [v for row in results for v in (row.convd_pess, row.impd_pess, row.stochd, row.impd_hedged)]))
    top <= YMAX || error("cost $(round(top; digits = 1)) is above the fixed axis limit YMAX = $YMAX; raise YMAX")
end

function draw!(ax::Axis, case_label::AbstractString, paper_break::Real)
    rows = sort(filter(row -> row.case == case_label, results); by = row -> row.pen)
    x = [row.pen for row in rows]
    convd_opt, convd_pess = [row.convd_opt for row in rows], [row.convd_pess for row in rows]
    impd_opt, impd_pess = [row.impd_opt for row in rows], [row.impd_pess for row in rows]
    stochd, hedged = [row.stochd for row in rows], [row.impd_hedged for row in rows]
    # ConvD: band between best and worst tie-break, worst as the solid edge
    band!(ax, x, convd_opt, convd_pess; color = GRAY2)
    lines!(ax, x, convd_pess; color = INK, linewidth = 1.5)
    lines!(ax, x, convd_opt; color = INK, linewidth = 0.8, linestyle = :dash)
    scatter!(ax, x, convd_pess; color = INK, markersize = 5)
    # StochD: no ties to break
    lines!(ax, x, stochd; color = GRAY3, linewidth = 1.5)
    scatter!(ax, x, stochd; color = GRAY3, markersize = 5)
    # ImpD at the paper's (optimistic) cap: band between best and worst tie-break
    band!(ax, x, impd_opt, impd_pess; color = (ACCENT, 0.3))
    lines!(ax, x, impd_pess; color = ACCENT, linewidth = 1.5)
    lines!(ax, x, impd_opt; color = ACCENT, linewidth = 0.8, linestyle = :dash)
    scatter!(ax, x, impd_pess; color = ACCENT, markersize = 5)
    # the pessimistic bilevel: the cap chosen against the worst tie-break
    scatter!(ax, x, hedged; color = ACCENT, marker = :xcross, markersize = 10)
    # direct labels at the right end, one per model; the bands are labelled where they are widest
    x1 = x[end] + 0.4
    text!(ax, x1, convd_pess[end]; text = "ConvD", align = (:left, :center), fontsize = 13, color = INK)
    text!(ax, x1, stochd[end]; text = "StochD", align = (:left, :center), fontsize = 13, color = GRAY3)
    text!(ax, x1, hedged[end]; text = "ImpD", align = (:left, :center), fontsize = 13, color = ACCENT)
    text!(ax, x[end] + 5, YMAX;
          text = "solid: worst tie-break, dashed: best, shaded: the gap between them\n" *
                 "(ConvD in grey, ImpD at the paper's cap in red)\n" *
                 "× ImpD with the hedged cap, chosen against the worst tie-break, worst case",
          align = (:right, :top), fontsize = 11, color = GRAY3)
    lines!(ax, [paper_break, paper_break], [0, YMAX * 0.7]; color = GRAY3, linewidth = 0.6, linestyle = :dot)
    note(ax, paper_break, YMAX * 0.02, " paper's breaking point $(paper_break)%"; align = (:left, :bottom))
    ylims!(ax, 0, YMAX)
    xlims!(ax, x[1] - 1, x[end] + 5)
end

for (case_label, file_stem, title, paper_break) in panels
    fig = Figure(size = (720, 440))
    ax = Axis(fig[1, 1]; title, xlabel = "Wind power penetration, %", ylabel = "Expected cost, \$", yticks = YTICKS)
    draw!(ax, case_label, paper_break)
    save(figure_path(file_stem * ".pdf"), fig)
    save(figure_path(file_stem * ".png"), fig; px_per_unit = 2)
end

fig = Figure(size = (1600, 480))
Label(fig[0, 1:3], "No tie-breaking offsets: expected cost under the best and worst tie-break of the day-ahead clearing";
      fontsize = 15, halign = :left, tellwidth = false)
for (i, (case_label, _, title, paper_break)) in enumerate(panels)
    ax = Axis(fig[1, i]; title, xlabel = "Wind power penetration, %", yticks = YTICKS,
              ylabel = i == 1 ? "Expected cost, \$" : "", yticklabelsvisible = i == 1, yticksvisible = i == 1,
              leftspinevisible = i == 1)
    draw!(ax, case_label, paper_break)
end
save(figure_path("figs_pess_all.pdf"), fig)
save(figure_path("figs_pess_all.png"), fig; px_per_unit = 2)
println("wrote fig_pess_2a, fig_pess_2b, fig_pess_3 and figs_pess_all (.pdf, .png)")
