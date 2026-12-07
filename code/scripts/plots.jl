#=
Figures 2a, 2b and 3 of Morales et al. (2014) from results_rts24.csv: expected system
cost against wind penetration for ConvD, StochD and ImpD. Drawn after Tufte
(src/tufte.jl): ConvD in black, StochD in grey, ImpD in red, labelled at the line ends,
no legend. A dotted line marks the paper's breaking point and a note gives our two
readings for the base seed, taken from results/refine_breaks.csv (the 0.5-point grid of
scripts/refine_breaks.jl, the same source as the table of the report): the first local
minimum of ConvD, which is what the paper's marks correspond to, and the first
penetration where ConvD costs 5% more than StochD. If refine_breaks.csv is missing, the
5% reading is interpolated on the sweep grid instead and labelled as such. The three
panels share the cost axis so they can be compared.

Run:   julia --project=. scripts/plots.jl   (writes fig2a, fig2b, fig3 and figs_all to figures/, .pdf and .png)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
tufte_theme!()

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

"Breaking points of the base seed from refine_breaks.csv: case => (first_local_min, 5% reading), or nothing."
function read_refined_breaks(path::AbstractString; seed::AbstractString = "2014")
    isfile(path) || return nothing
    out = Dict{String, Tuple{Float64, Float64}}()
    for row in read_csv(path)
        row["seed"] == seed || continue
        out[row["case"]] = (parse(Float64, row["first_local_min"]), parse(Float64, row["convd_5pct_above_stochd"]))
    end
    return isempty(out) ? nothing : out
end
refined = read_refined_breaks(results_path("refine_breaks.csv"))
panels = [(case.label, case.file, case.title, case.paper_break) for case in CASES]
const YMAX = 8000     # shared cost axis, all three panels
const YTICKS = 0:2000:8000
let top = maximum(filter(isfinite, [v for row in results for v in (row.convd, row.stochd, row.impd)]))
    top <= YMAX || error("cost $(round(top; digits = 1)) is above the fixed axis limit YMAX = $YMAX; raise YMAX")
end

series = [(:convd, "ConvD", INK), (:stochd, "StochD", GRAY3), (:impd, "ImpD", ACCENT)]

function draw!(ax::Axis, case_label::AbstractString, paper_break::Real)
    rows = sort(filter(row -> row.case == case_label, results); by = row -> row.pen)
    x = [row.pen for row in rows]
    for (field, label, color) in series
        y = [getfield(row, field) for row in rows]
        lines!(ax, x, y; color, linewidth = 1.5)
        scatter!(ax, x, y; color, markersize = 5)
        text!(ax, x[end] + 0.4, y[end]; text = label, align = (:left, :center), fontsize = 13, color)
    end
    if refined !== nothing && haskey(refined, case_label)
        local_min, five_pct = refined[case_label]
        label = "paper's breaking point $(paper_break)%\nours: ConvD minimum $(round(local_min; digits = 1))%\n" *
                "ConvD 5% above StochD $(round(five_pct; digits = 1))%"
    else
        ours = rel_break(x ./ 100, [row.convd for row in rows], [row.stochd for row in rows])
        label = "paper's breaking point $(paper_break)%\nours (5% above StochD, sweep grid) $(round(ours; digits = 1))%"
    end
    lines!(ax, [paper_break, paper_break], [0, YMAX * 0.78]; color = GRAY3, linewidth = 0.6, linestyle = :dot)
    note(ax, paper_break, YMAX * 0.79, label; align = (:center, :bottom))
    ylims!(ax, 0, YMAX)
    xlims!(ax, x[1] - 1, x[end] + 5)
end

for (case_label, file_stem, title, paper_break) in panels
    fig = Figure(size = (560, 420))
    ax = Axis(fig[1, 1]; title, xlabel = "Wind power penetration, %", ylabel = "Expected cost, \$", yticks = YTICKS)
    draw!(ax, case_label, paper_break)
    save(figure_path(file_stem * ".pdf"), fig)
    save(figure_path(file_stem * ".png"), fig; px_per_unit = 2)
end

fig = Figure(size = (1500, 440))
for (i, (case_label, _, title, paper_break)) in enumerate(panels)
    ax = Axis(fig[1, i]; title, xlabel = "Wind power penetration, %", yticks = YTICKS,
              ylabel = i == 1 ? "Expected cost, \$" : "", yticklabelsvisible = i == 1, yticksvisible = i == 1,
              leftspinevisible = i == 1)
    draw!(ax, case_label, paper_break)
end
save(figure_path("figs_all.pdf"), fig)
save(figure_path("figs_all.png"), fig; px_per_unit = 2)
println("wrote fig2a, fig2b, fig3 and figs_all (.pdf, .png)")
