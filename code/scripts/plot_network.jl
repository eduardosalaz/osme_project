#=
The 24-bus system and the dispatch results drawn on it, three figures.

network_system: the system as an IEC 60617 one-line diagram. Bus positions follow the IEEE
RTS drawing (Grigg et al. 1999, Fig. 1). Buses are bars (thick for 230 kV, thin for 138 kV).
Every line, generator and load has its own tap on the bar and leaves it with a short
vertical riser, as in an engineering one-line. Generators are G circles above the bar
with their capacity (black flexible, grey must-take, red with a rotor for the wind farms
at buses 5 and 7), loads are arrows leaving the bar downwards with length proportional
to demand, and the five transformers between the voltage levels are two overlapping
circles on the branch. Line width is proportional to the rating. The lines the paper
raises to 350 MW are labelled and the ones it halves in Fig. 3 are dashed and labelled.

network_<case>_<penetration>_convd: ConvD's day-ahead schedule. Line width is the
day-ahead flow in MW and the five 138/230 kV links are labelled with it. A line at its
limit day-ahead is red, with the share of scenarios in which it binds in real time; a red
disc behind a bus is expected load shed. Buses are annotated with the scheduled thermal
generation and wind.

network_<case>_<penetration>_impd: what ImpD changes relative to ConvD. Line width is
the change in day-ahead flow, red where ImpD loads the line more and blue where less, the
largest changes labelled in MW. Buses are annotated with the change in scheduled
generation and wind, and the halved line that binds carries ImpD's and ConvD's binding
probabilities. Both results figures use the same width scale.

Style after Tufte (src/tufte.jl).

Run: julia plot_network.jl           (Fig. 3 case at 30 %, writes figures/network_system,
                                      network_fig3_30_convd and network_fig3_30_impd, .png/.pdf)
     julia plot_network.jl 3 0.30    (case number of CASES and penetration)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
tufte_theme!()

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
const TRANSFORMERS = [(3, 24), (9, 11), (9, 12), (10, 11), (10, 12)]   # Grigg et al. 1999, Table 12
const KV230 = 11:24          # 230 kV buses; 1 to 10 are 138 kV
const LIMITS = (-0.8, 9.9, -1.2, 11.3)

# Geometry of the one-line, in data units.
const RISER = 0.22           # vertical stub between the bar and the line
const TAP_GAP = 0.3          # distance between neighbouring taps on a bar
const BAR_MIN = 0.3          # half-length of a bar with few taps
const GEN_Y = 0.6            # height of a generator circle above the bar

# Palette: the Tufte tokens of src/tufte.jl; red is kept for what matters (wind, binding
# lines, load shed, more flow under ImpD), blue for less flow under ImpD.
const C_LINE = GRAY3
const C_BAR = INK
const C_FLEX = INK                          # flexible units
const C_MUST = GRAY2                        # must-take units
const C_WIND = ACCENT                       # wind farms
const C_TEXT = GRAY3
const C_MORE = ACCENT                       # ImpD loads the line more than ConvD
const C_LESS = colorant"#3b6ea5"            # less
const C_SHED = (ACCENT, 0.35)
const PX_PER_MW = 6 / 400                   # results figures: line width 6 px at 400 MW

# ------------------------------------------------------------------ lines

rating_width(cap::Real) = 0.8 + 2.2cap / 1000
is_halved(line::Line) = (line.from, line.to) in HALVED
is_raised(line::Line) = (line.from, line.to) in RAISED
is_transformer(line::Line) = (line.from, line.to) in TRANSFORMERS
segment(line::Line) = (Point2f(XY[line.from]...), Point2f(XY[line.to]...))

# ------------------------------------------------------------------ one-line (system panel)

"""
Tap of every item on its bus bar. Items leave the bar upwards (lines towards a higher or
equal y, generators, wind) or downwards (lines towards a lower y, loads). On each side
the taps are ordered by the direction the item leaves in, from left to right, so lines
never cross each other or a generator stub next to the bar. Returns the tap x of every
line end, generator, wind farm and load, and the half-length of every bar.
"""
function allocate_taps(sys::System, gens)
    top = Dict(n => Tuple{Float64, Symbol, Int}[] for n in 1:sys.nnodes)     # (direction key, kind, id)
    bottom = Dict(n => Tuple{Float64, Symbol, Int}[] for n in 1:sys.nnodes)
    for (l, line) in enumerate(sys.lines), (n, other) in ((line.from, line.to), (line.to, line.from))
        dx, dy = XY[other] .- XY[n]
        push!(dy >= 0 ? top[n] : bottom[n], (atan(dx, abs(dy)), :line, l))   # -π/2 leftwards .. π/2 rightwards
    end
    for (i, row) in enumerate(gens)
        push!(top[int(row["bus"])], (-0.02i, :gen, i))                        # generators cluster at the centre
    end
    for (j, farm) in enumerate(sys.wind)
        push!(top[farm.node], (0.02j, :wind, j))
    end
    for (n, d) in enumerate(sys.demand)
        d > 0 && push!(bottom[n], (0.0, :load, n))
    end
    tap_x = Dict{Tuple{Symbol, Int, Int}, Float64}()                           # (kind, id, bus) => x
    half = Dict{Int, Float64}()
    for n in 1:sys.nnodes
        k = max(length(top[n]), length(bottom[n]))
        half[n] = max(BAR_MIN, TAP_GAP * (k - 1) / 2 + 0.12)
        for list in (top[n], bottom[n])
            sort!(list; by = first)
            m = length(list)
            for (i, (_, kind, id)) in enumerate(list)
                tap_x[(kind, id, n)] = XY[n][1] + (m == 1 ? 0.0 : (i - (m + 1) / 2) * min(TAP_GAP, 2(half[n] - 0.12) / (m - 1)))
            end
        end
    end
    return tap_x, half
end

"Polyline of a line: tap, riser, straight run, riser, tap."
function line_path(line::Line, l::Int, tap_x)
    xa, xb = tap_x[(:line, l, line.from)], tap_x[(:line, l, line.to)]
    ya, yb = XY[line.from][2], XY[line.to][2]
    sa = yb >= ya ? 1 : -1                     # the riser leaves towards the other bus
    sb = -sa
    (yb == ya) && (sb = 1)                     # horizontal run: both risers go up
    return Point2f[(xa, ya), (xa, ya + sa * RISER), (xb, yb + sb * RISER), (xb, yb)]
end

function panel_system!(ax, sys::System)
    gens = read_csv(joinpath(DATA_DIR, "generators.csv"))
    tap_x, half = allocate_taps(sys, gens)

    # Lines, with the transformer symbol and the rating label of the halved lines on the straight run.
    for (l, line) in enumerate(sys.lines)
        path = line_path(line, l, tap_x)
        lines!(ax, path; linewidth = rating_width(line.cap), color = C_LINE)
        is_halved(line) && lines!(ax, path; linewidth = 1.0, color = INK, linestyle = :dash)
        a, b = path[2], path[3]
        d = (b - a) / sqrt(sum((b - a) .^ 2))
        if is_transformer(line)
            m = a + 0.3 * (b - a)
            scatter!(ax, Point2f[m - 0.085d, m + 0.085d]; marker = :circle, markersize = 11, color = PAPER,
                     strokecolor = INK, strokewidth = 1.1)
        end
        if is_halved(line) || is_raised(line)      # the ratings the paper changes, labelled on the line
            m = a + 0.62 * (b - a)
            normal = Point2f(-d[2], d[1])
            text!(ax, m + 0.1 * normal; text = @sprintf("%.0f MW", line.cap), fontsize = 7, color = C_TEXT,
                  rotation = atan(d[2], d[1]), align = (:center, :bottom))
        end
    end

    # Loads: riser down from the tap, arrow head at the end, length proportional to demand.
    for (n, d) in enumerate(sys.demand)
        d > 0 || continue
        x, y = tap_x[(:load, n, n)], XY[n][2]
        len = 0.25 + 0.0022d
        lines!(ax, [x, x], [y, y - len]; linewidth = 1.1, color = C_BAR)
        scatter!(ax, [x], [y - len]; marker = :dtriangle, markersize = 7, color = C_BAR)
    end

    # Generators and wind farms: stub, G circle, capacity above (rotor for wind).
    units = [(bus = int(row["bus"]), cap = num(row["capacity_MW"]), key = (:gen, i),
              color = row["must_take"] == "1" ? C_MUST : C_FLEX, wind = false) for (i, row) in enumerate(gens)]
    append!(units, [(bus = farm.node, cap = farm.cap, key = (:wind, j), color = C_WIND, wind = true)
                    for (j, farm) in enumerate(sys.wind)])
    for unit in units
        x, y = tap_x[(unit.key..., unit.bus)], XY[unit.bus][2]
        lines!(ax, [x, x], [y, y + GEN_Y - 0.16]; linewidth = 1.0, color = C_BAR)
        scatter!(ax, [x], [y + GEN_Y]; marker = :circle, markersize = 16, color = unit.color,
                 strokecolor = INK, strokewidth = 0.9)
        text!(ax, x, y + GEN_Y; text = "G", fontsize = 7.5, align = (:center, :center), font = :bold,
              color = unit.color == C_MUST ? INK : PAPER)
        if unit.wind
            hub = Point2f(x, y + GEN_Y + 0.42)
            lines!(ax, Point2f[(x, y + GEN_Y + 0.16), hub]; linewidth = 1.0, color = C_BAR)
            for angle in (90, 210, 330)
                lines!(ax, Point2f[hub, hub + 0.19 * Point2f(cosd(angle), sind(angle))]; linewidth = 1.5, color = C_BAR)
            end
        else
            text!(ax, x, y + GEN_Y + 0.19; text = @sprintf("%.0f", unit.cap), fontsize = 6.5, color = C_TEXT,
                  align = (:center, :bottom))
        end
    end

    # Bus bars last, so they cover the ends of the risers; number at the left end.
    for n in 1:sys.nnodes
        x, y = XY[n]
        lines!(ax, [x - half[n], x + half[n]], [y, y]; linewidth = n in KV230 ? 4 : 2.2, color = C_BAR)
        text!(ax, x - half[n] - 0.07, y; text = string(n), fontsize = 7.5, color = C_TEXT, align = (:right, :center))
    end
end

"Caption of the one-line, in place of a legend."
function system_caption!(pos)
    Label(pos, "Bars are buses, thick 230 kV and thin 138 kV. G circles are units with their capacity in MW: black flexible,\n" *
               "grey must-take (nuclear, hydro), red the wind farms. Arrows are loads, length proportional to demand. Paired\n" *
               "circles are the 138 / 230 kV transformers. Line width follows the rating; the 350 MW lines are the ones the paper\n" *
               "raises, the dashed 200 MW lines the ones it halves in Fig. 3.",
          fontsize = 8, color = C_TEXT, justification = :left, tellwidth = false, tellheight = true, halign = :left)
end

# ------------------------------------------------------------------ results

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
    loading = [abs(clearing.flow[l]) / line.cap for (l, line) in enumerate(sys.lines)]
    return (; flow = clearing.flow, loading, binding = loading .> 0.999, pw = clearing.pw, binding_prob, shed_expected)
end

"Scheduled generation plus wind per bus for a model result."
function bus_injection(sys::System, result)
    injection = zeros(sys.nnodes)
    for (g_idx, block_ids) in enumerate(gen_blocks(sys))
        isempty(block_ids) && continue
        injection[sys.blocks[first(block_ids)].node] += result.g[g_idx]
    end
    for (j, farm) in enumerate(sys.wind)
        injection[farm.node] += result.pw[j]
    end
    return injection
end

# ------------------------------------------------------------------ results figures

flow_width(mw::Real) = 0.4 + PX_PER_MW * abs(mw)

"Scheduled thermal generation per bus of a model result."
function bus_generation(sys::System, result)
    gen = zeros(sys.nnodes)
    for (g_idx, block_ids) in enumerate(gen_blocks(sys))
        isempty(block_ids) && continue
        gen[sys.blocks[first(block_ids)].node] += result.g[g_idx]
    end
    return gen
end

"Bus circles with their number, drawn last so they sit on the lines."
function draw_buses!(ax, sys::System)
    pts = [Point2f(XY[n]...) for n in 1:sys.nnodes]
    scatter!(ax, pts; markersize = 15, color = PAPER, strokecolor = GRAY3, strokewidth = 0.8)
    text!(ax, pts; text = string.(1:sys.nnodes), fontsize = 7.5, color = INK, align = (:center, :center))
end

"""
Label beside a line, at fraction t of the way from its first bus, pushed off the line
along its normal and aligned away from it. The crossing transformer links take t = 0.3 so
their labels do not meet at the crossing; 3-24 takes t = 0.7 so its label clears line 3-9. 3-24 takes t = 0.7 so its label clears line 3-9.
"""
function line_label!(ax, line::Line, s::AbstractString; color = C_TEXT,
                     t = (line.from, line.to) == (3, 24) ? 0.7 : is_transformer(line) ? 0.3 : 0.5)
    a, b = segment(line)
    d = (b - a) / sqrt(sum((b - a) .^ 2))
    normal = Point2f(-d[2], d[1])
    normal[1] < 0 && (normal = -normal)          # push to the right-hand side of the line
    pos = a + t * (b - a) + 0.14 * normal
    halign = normal[1] > 0.3 ? :left : :center
    valign = normal[1] > 0.3 ? :center : (normal[2] > 0 ? :bottom : :top)
    text!(ax, pos; text = s, fontsize = 7, color, align = (halign, valign))
end

# Where a note sits relative to its bus: right and slightly above by default, left near the
# right edge, below where a line leaves the bus to the upper right (3, 5, 21).
const NOTE_BELOW = (3, 5, 21)

"Note beside a bus; notes on one bus stack away from the bus."
function bus_note!(ax, used::Dict{Int, Int}, n::Int, s::AbstractString; color = C_TEXT)
    k = get(used, n, 0)
    used[n] = k + 1
    x, y = XY[n]
    right = x > 7
    dy = n in NOTE_BELOW ? -0.2 - 0.24k : 0.17 - 0.24k
    text!(ax, x + (right ? -0.28 : 0.28), y + dy; text = s, fontsize = 7.5, color,
          align = (right ? :right : :left, :center))
end

function results_figure(title::AbstractString, caption::AbstractString)
    fig = Figure(size = (640, 760), fontsize = 10)
    ax = Axis(fig[1, 1]; title, titlesize = 13, aspect = DataAspect())
    hidedecorations!(ax); hidespines!(ax)
    limits!(ax, LIMITS...)
    Label(fig[2, 1], caption; fontsize = 8, color = C_TEXT, justification = :left, tellwidth = false,
          tellheight = true, halign = :left)
    rowgap!(fig.layout, 1, 2)
    return fig, ax
end

"ConvD's day-ahead schedule: flows as line width, the binding line, load shed, generation and wind per bus."
function figure_convd(sys::System, conv, usage)
    fig, ax = results_figure(
        @sprintf("ConvD at %.0f %% wind: day-ahead flows, expected cost %.0f \$", 100PENETRATION, conv.total),
        "Line width is the day-ahead flow in MW; the five 138 / 230 kV links are labelled with it. Red: the share of\n" *
        "scenarios in which a line binds in real time (above 5%), a red line is at its limit already day-ahead, the red\n" *
        "disc is expected load shed. Dashed: the lines halved to 200 MW. Grey notes: scheduled generation and wind.")
    for (n, shed) in enumerate(usage.shed_expected)
        shed > 1e-3 && scatter!(ax, [Point2f(XY[n]...)]; markersize = 16 + 12sqrt(shed), color = C_SHED)
    end
    for (l, line) in enumerate(sys.lines)
        a, b = segment(line)
        at_limit = usage.binding[l]
        lines!(ax, [a, b]; linewidth = flow_width(usage.flow[l]), color = at_limit ? ACCENT : GRAY3)
        is_halved(line) && lines!(ax, [a, b]; linestyle = :dash, linewidth = 0.8, color = INK)
        parts = String[]
        is_transformer(line) && push!(parts, @sprintf("%.0f MW", abs(usage.flow[l])))
        at_limit && push!(parts, "at its limit")
        p = usage.binding_prob[l]
        p > 0.05 && push!(parts, @sprintf("binds in %.0f%% of scenarios", 100p))
        isempty(parts) || line_label!(ax, line, join(parts, "\n"); color = at_limit || p > 0.05 ? ACCENT : C_TEXT)
    end
    used = Dict{Int, Int}()
    gen = bus_generation(sys, conv)
    for n in 1:sys.nnodes
        gen[n] > 0.5 && bus_note!(ax, used, n, @sprintf("gen %.0f MW", gen[n]))
    end
    for (j, farm) in enumerate(sys.wind)
        bus_note!(ax, used, farm.node, @sprintf("wind %.0f MW", usage.pw[j]); color = ACCENT)
    end
    for (n, shed) in enumerate(usage.shed_expected)
        shed > 1e-3 && bus_note!(ax, used, n, @sprintf("%.1f MWh expected load shed", shed); color = ACCENT)
    end
    draw_buses!(ax, sys)
    return fig
end

"What ImpD changes: change in flow as line width and colour, change in schedule per bus, binding probabilities."
function figure_impd(sys::System, conv, imp, conv_usage, impd_usage)
    fig, ax = results_figure(
        @sprintf("What ImpD changes: expected cost %.0f \$ against ConvD's %.0f \$", imp.total, conv.total),
        "Line width is the change in day-ahead flow, ImpD minus ConvD: red where ImpD loads the line more, blue\n" *
        "where less, the largest changes labelled in MW; hairlines change by under 2 MW. Notes: change in scheduled\n" *
        "generation and wind above 5 MW. Red: the share of scenarios in which a line binds in real time under ImpD (above\n" *
        "5%), with ConvD's share in brackets.")
    Δflow = abs.(impd_usage.flow) .- abs.(conv_usage.flow)
    labelled = Set(sortperm(abs.(Δflow); rev = true)[1:min(6, end)])
    for (l, line) in enumerate(sys.lines)
        a, b = segment(line)
        Δ = Δflow[l]
        if abs(Δ) < 2
            lines!(ax, [a, b]; linewidth = 0.4, color = GRAY2)
        else
            lines!(ax, [a, b]; linewidth = flow_width(Δ), color = Δ > 0 ? C_MORE : C_LESS)
        end
        is_halved(line) && lines!(ax, [a, b]; linestyle = :dash, linewidth = 0.8, color = INK)
        pi, pc = impd_usage.binding_prob[l], conv_usage.binding_prob[l]
        binds = max(pi, pc) > 0.05
        parts = String[]
        (l in labelled && abs(Δ) >= 5) && push!(parts, @sprintf("%+.0f MW", Δ))
        binds && push!(parts, @sprintf("binds in %.0f%% of scenarios (ConvD %.0f%%)", 100pi, 100pc))
        isempty(parts) || line_label!(ax, line, join(parts, "\n"); color = binds ? ACCENT : (Δ > 0 ? C_MORE : C_LESS))
    end
    used = Dict{Int, Int}()
    Δgen = bus_generation(sys, imp) .- bus_generation(sys, conv)
    for n in 1:sys.nnodes
        abs(Δgen[n]) > 5 && bus_note!(ax, used, n, @sprintf("gen %+.0f MW", Δgen[n]); color = Δgen[n] > 0 ? C_MORE : C_LESS)
    end
    for (j, farm) in enumerate(sys.wind)
        Δ = impd_usage.pw[j] - conv_usage.pw[j]
        abs(Δ) > 5 && bus_note!(ax, used, farm.node, @sprintf("wind %+.0f MW", Δ); color = Δ > 0 ? C_MORE : C_LESS)
    end
    for n in 1:sys.nnodes
        si, sc = impd_usage.shed_expected[n], conv_usage.shed_expected[n]
        max(si, sc) > 1e-3 && bus_note!(ax, used, n, @sprintf("load shed %.1f MWh (ConvD %.1f)", si, sc); color = ACCENT)
    end
    draw_buses!(ax, sys)
    return fig
end

# ------------------------------------------------------------------ main

sys = load_case(CASE, PENETRATION)
conv = convd(sys)
imp = impd(sys)
conv_usage = line_usage(sys, forecast(sys))
impd_usage = line_usage(sys, imp.pmax)

# The system alone. It depends only on the case (the halved lines of Fig. 3 are dashed).
fig = Figure(size = (640, 760), fontsize = 10)
ax = Axis(fig[1, 1]; title = "The 24-bus system", titlesize = 13, aspect = DataAspect())
hidedecorations!(ax); hidespines!(ax)
limits!(ax, LIMITS...)
panel_system!(ax, sys)
system_caption!(fig[2, 1])
rowgap!(fig.layout, 1, 2)
# the diagram marks the lines halved in the congested case, so other cases get their own file
system_stem = CASE.congested ? "network_system" : "network_system_$(CASE.file)"
save(figure_path(system_stem * ".pdf"), fig)
save(figure_path(system_stem * ".png"), fig; px_per_unit = 2)
println("wrote $system_stem (.pdf, .png)")

stem = @sprintf("network_%s_%02d", CASE.file, round(Int, 100PENETRATION))
for (suffix, fig) in (("_convd", figure_convd(sys, conv, conv_usage)),
                      ("_impd", figure_impd(sys, conv, imp, conv_usage, impd_usage)))
    save(figure_path(stem * suffix * ".pdf"), fig)
    save(figure_path(stem * suffix * ".png"), fig; px_per_unit = 2)
    println("wrote ", stem, suffix, " (.pdf, .png)")
end
