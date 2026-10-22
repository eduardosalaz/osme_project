#=
One-line diagram of the 24-bus system with results drawn on it.

Left panel: the system. Generators (squares, flexible in blue, must-take in grey, area
proportional to capacity), loads (circles, area proportional to demand), wind farms
(triangles at buses 5 and 7), line width proportional to the rating; the lines the paper
raises to 350 MW and the ones it halves in Fig. 3 are marked.

Other panels: day-ahead line loading |f| / F under ConvD and ImpD at one point, with
lines at their limit in red, the probability that a line is at its limit in real time
written next to it when it exceeds 0.05, and the expected load shed per bus as a red
circle.

Run: julia plot_network.jl                  (Fig. 3 case at 30 %, writes figures/network_*.png/.pdf)
     julia plot_network.jl 3 0.30           (case number of CASES and penetration)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "replication.jl"))

const CASE = CASES[isempty(ARGS) ? 3 : parse(Int, ARGS[1])]
const PENETRATION = length(ARGS) >= 2 ? parse(Float64, ARGS[2]) : CASE.quick_pen

# Bus coordinates following the IEEE RTS one-line diagram: 138 kV south, 230 kV north.
const XY = Dict(
    1 => (2.0, 0.0),  2 => (5.0, 0.0),  3 => (1.0, 2.0),  4 => (4.0, 1.3),  5 => (2.4, 1.1),
    6 => (6.2, 1.5),  7 => (8.5, 0.4),  8 => (8.0, 2.3),  9 => (3.2, 3.0), 10 => (6.0, 3.0),
    11 => (3.2, 4.6), 12 => (6.0, 4.6), 13 => (8.3, 5.6), 14 => (1.4, 5.6), 15 => (0.6, 7.2),
    16 => (2.6, 7.2), 17 => (2.6, 8.7), 18 => (1.4, 10.0), 19 => (5.0, 7.2), 20 => (7.0, 7.2),
    21 => (0.6, 9.3), 22 => (5.0, 9.6), 23 => (8.6, 7.4), 24 => (0.4, 4.2),
)
const RAISED = [(1, 5), (5, 10), (7, 8)]
const HALVED = [(3, 24), (9, 11), (10, 12)]

"Day-ahead flows, real-time binding probability per line and expected shed per bus for a dispatch."
function line_usage(sys::System, pmax::AbstractVector{<:Real})
    clearing = clear_dayahead(sys, pmax)
    n_lines, n_scen = length(sys.lines), nscen(sys)
    binding_prob = zeros(n_lines)
    shed_expected = zeros(sys.nnodes)
    for scen in 1:n_scen
        model = new_model()
        balancing = add_balancing!(model, sys, clearing.p, scen)
        @objective(model, Min, balancing.reg + balancing.lost)
        optimize!(model); assert_optimal(model)
        flows = value.(balancing.f)
        for l in 1:n_lines
            abs(abs(flows[l]) - sys.lines[l].cap) < 1e-4 && (binding_prob[l] += sys.prob[scen])
        end
        shed_expected .+= sys.prob[scen] .* value.(balancing.shed)
    end
    return (; flow = clearing.flow, pw = clearing.pw, binding_prob, shed_expected)
end

function draw_system!(ax, sys::System)
    gens = read_csv(joinpath(DATA_DIR, "generators.csv"))
    for (l, line) in enumerate(sys.lines)
        (x1, y1), (x2, y2) = XY[line.from], XY[line.to]
        key = (line.from, line.to)
        style = key in HALVED ? :dash : :solid
        color = key in HALVED ? :firebrick : key in RAISED ? :darkorange : :gray55
        lines!(ax, [x1, x2], [y1, y2]; linewidth = 1.0 + 3line.cap / 500, linestyle = style, color)
    end
    for row in gens
        bus = int(row["bus"]); cap = num(row["capacity_MW"]); must = row["must_take"] == "1"
        x, y = XY[bus]
        scatter!(ax, [x + 0.28], [y + 0.22]; marker = :rect, markersize = 6 + 0.045cap,
                 color = must ? (:gray40, 0.8) : (:royalblue, 0.8), strokecolor = :black, strokewidth = 0.5)
    end
    for (n, d) in enumerate(sys.demand)
        d > 0 || continue
        x, y = XY[n]
        scatter!(ax, [x - 0.28], [y + 0.22]; marker = :circle, markersize = 4 + 0.09d,
                 color = (:seagreen, 0.7), strokecolor = :black, strokewidth = 0.5)
    end
    for farm in sys.wind
        x, y = XY[farm.node]
        scatter!(ax, [x], [y - 0.35]; marker = :utriangle, markersize = 18, color = (:gold, 0.9),
                 strokecolor = :black, strokewidth = 0.6)
    end
    for (n, (x, y)) in XY
        scatter!(ax, [x], [y]; marker = :circle, markersize = 13, color = :white, strokecolor = :black, strokewidth = 1)
        text!(ax, x, y; text = string(n), align = (:center, :center), fontsize = 8)
    end
end

function draw_usage!(ax, sys::System, usage, title)
    for (l, line) in enumerate(sys.lines)
        (x1, y1), (x2, y2) = XY[line.from], XY[line.to]
        u = abs(usage.flow[l]) / line.cap
        binding = u > 0.999
        color = binding ? :red : get(cgrad(:Blues), 0.2 + 0.8u)
        lines!(ax, [x1, x2], [y1, y2]; linewidth = binding ? 4.5 : 1.0 + 3line.cap / 500,
               linestyle = (line.from, line.to) in HALVED ? :dash : :solid, color)
        if usage.binding_prob[l] > 0.05
            text!(ax, (x1 + x2) / 2, (y1 + y2) / 2; text = @sprintf("%.2f", usage.binding_prob[l]),
                  fontsize = 8, color = :firebrick, align = (:center, :bottom))
        end
    end
    for (n, (x, y)) in XY
        shed = usage.shed_expected[n]
        shed > 1e-3 && scatter!(ax, [x], [y]; marker = :circle, markersize = 14 + 12sqrt(shed),
                                color = (:red, 0.35))
        scatter!(ax, [x], [y]; marker = :circle, markersize = 13, color = :white, strokecolor = :black, strokewidth = 1)
        text!(ax, x, y; text = string(n), align = (:center, :center), fontsize = 8)
    end
    for (j, farm) in enumerate(sys.wind)
        x, y = XY[farm.node]
        text!(ax, x + (x > 7 ? -0.3 : 0.3), y - 0.45; text = @sprintf("wind %.0f MW", usage.pw[j]), fontsize = 8,
              align = (x > 7 ? :right : :left, :top))
    end
    ax.title = title
end

sys = load_case(CASE, PENETRATION)
conv = convd(sys)
imp = impd(sys)
conv_usage = line_usage(sys, forecast(sys))
impd_usage = line_usage(sys, imp.pmax)

fig = Figure(size = (1500, 620))
titles = ("The 24-bus system",
          @sprintf("ConvD, %.0f%% wind: cost %.0f \$", 100PENETRATION, conv.total),
          @sprintf("ImpD, %.0f%% wind: cost %.0f \$", 100PENETRATION, imp.total))
axes = [Axis(fig[1, i]; title = titles[i], aspect = DataAspect(), xticksvisible = false, yticksvisible = false,
             xticklabelsvisible = false, yticklabelsvisible = false, xgridvisible = false, ygridvisible = false)
        for i in 1:3]
foreach(ax -> limits!(ax, -0.4, 9.5, -1.1, 10.7), axes)
draw_system!(axes[1], sys)
draw_usage!(axes[2], sys, conv_usage, titles[2])
draw_usage!(axes[3], sys, impd_usage, titles[3])
Label(fig[2, 1], "squares: generators (blue flexible, grey must-take); circles: loads; triangles: wind farms;\n" *
                 "orange: lines raised to 350 MW; dashed red: lines halved in Fig. 3", fontsize = 10, justification = :left)
Label(fig[2, 2:3], "line colour: day-ahead loading |f|/F (red = at the limit); number: probability the line is at its limit in real time;\n" *
                   "red halo: expected load shed at the bus (MWh)", fontsize = 10, justification = :left)
stem = @sprintf("network_%s_%02d", CASE.file, round(Int, 100PENETRATION))
save(figure_path(stem * ".pdf"), fig)
save(figure_path(stem * ".png"), fig; px_per_unit = 2)
println("wrote ", stem, " (.pdf, .png)")
