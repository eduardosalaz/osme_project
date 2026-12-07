#=
The two-bus example of Section 3.1 drawn as a one-line diagram, two figures.

twobus_system: Fig. 1 of the paper with the data of Table 1 on it. The two buses are
vertical bars joined by the 100 MW line, as in the paper. G circles are the units with
their capacity and offers (black G1, the only flexible unit, with its balancing offers and
limits; grey the inflexible G2 and G3), the wind farm is red with its two scenarios, the
loads are arrows leaving the bars.

twobus_dispatch: Tables 2 and 3 as small multiples, one column per design (ConvD, StochD,
ImpD) and one row per stage: the day-ahead schedule, then real time in the high and in the
low wind scenario. Line width is the flow and the triangle its direction. In the real-time
rows the day-ahead number of every unit is kept and the balancing action is written beside
it in red: G1's regulation, the wind spilled and the load shed. Every cell carries its
cost, so the expected costs of Table 3 can be read column by column.

Style after Tufte (src/tufte.jl).

Run: julia --project=. scripts/plot_twobus.jl   (writes figures/twobus_system and
                                                   figures/twobus_dispatch, .png/.pdf)
=#

using CairoMakie
include(joinpath(@__DIR__, "..", "src", "replication.jl"))
include(joinpath(@__DIR__, "..", "src", "tufte.jl"))
tufte_theme!()

# Geometry of one cell, in data units: bus 1 at x = 0, bus 2 at x = LINE_LEN, items on the
# outer side of each bar on a horizontal stub.
const LINE_LEN = 4.0
const BAR_HALF = 1.75
const STUB = 0.7
const Y_CELL = (g1 = 1.45, g2 = 0.7, wind = -0.3, load = -1.2)     # unit heights in a real-time cell
const Y_WIDE = (g1 = 1.5, g2 = 0.45, wind = -0.6, load = -1.5)     # in the day-ahead cell (three-line labels)
const LIMITS = (-4.7, LINE_LEN + 3.8, -2.5, 2.2)       # one dispatch cell
const LIMITS_SYSTEM = (-6.4, LINE_LEN + 4.2, -2.0, 2.2) # room for the unit data on both sides
const PX_PER_MW = 6 / 100                  # line width 6 px at the 100 MW rating

const C_FLEX = INK
const C_INFLEX = GRAY2
const C_WIND = ACCENT
const C_TEXT = GRAY3

# ------------------------------------------------------------------ drawing primitives

"Bus bar with its number above and, if given, its price beside its top on the inner side (towards the line)."
function bar!(ax, x, label; price = "", inner = 1)
    lines!(ax, [x, x], [-BAR_HALF, BAR_HALF]; linewidth = 3.5, color = INK)
    text!(ax, x, BAR_HALF + 0.08; text = label, fontsize = 9, color = C_TEXT, align = (:center, :bottom))
    isempty(price) || text!(ax, x + inner * 0.12, BAR_HALF - 0.02; text = price, fontsize = 8.5, color = INK,
                            align = (inner > 0 ? :left : :right, :top))
end

"G circle on a stub leaving bus x towards side (-1 left, +1 right); returns the circle centre."
function unit!(ax, x, y, side, color; wind = false)
    cx = x + side * STUB
    lines!(ax, [x, cx - side * 0.17], [y, y]; linewidth = 1.0, color = INK)
    scatter!(ax, [cx], [y]; marker = :circle, markersize = 17, color, strokecolor = INK, strokewidth = 0.9)
    text!(ax, cx, y; text = "G", fontsize = 8, align = (:center, :center), font = :bold,
          color = color == C_INFLEX ? INK : PAPER)
    if wind                                             # rotor above the circle
        hub = Point2f(cx, y + 0.45)
        lines!(ax, Point2f[(cx, y + 0.17), hub]; linewidth = 1.0, color = INK)
        for angle in (90, 210, 330)
            lines!(ax, Point2f[hub, hub + 0.19 * Point2f(cosd(angle), sind(angle))]; linewidth = 1.5, color = INK)
        end
    end
    return cx
end

"Load arrow leaving bus x towards side."
function load!(ax, x, y, side, mw)
    len = 0.35 + 0.004mw
    lines!(ax, [x, x + side * len], [y, y]; linewidth = 1.1, color = INK)
    scatter!(ax, [x + side * len], [y]; marker = side < 0 ? :ltriangle : :rtriangle, markersize = 7, color = INK)
    return x + side * len
end

"The line between the buses, width from the flow, a triangle for the direction, label above."
function line!(ax, flow, label; color = GRAY3)
    lines!(ax, [0.0, LINE_LEN], [0.0, 0.0]; linewidth = 0.6 + PX_PER_MW * abs(flow), color)
    abs(flow) > 0.5 && scatter!(ax, [LINE_LEN / 2], [0.0]; marker = flow > 0 ? :rtriangle : :ltriangle,
                                markersize = 9, color)
    text!(ax, LINE_LEN / 2, 0.14; text = label, fontsize = 8.5, color, align = (:center, :bottom))
end

"Text beside an item, on its outer side: one black line and an optional red line below it."
function note!(ax, x, y, side, main; extra = "", extra_color = ACCENT, main_color = INK)
    align = (side < 0 ? :right : :left, isempty(extra) ? :center : :bottom)
    text!(ax, x + side * 0.22, isempty(extra) ? y : y + 0.02; text = main, fontsize = 8.5, color = main_color, align)
    isempty(extra) || text!(ax, x + side * 0.22, y - 0.04; text = extra, fontsize = 8.5, color = extra_color,
                            align = (side < 0 ? :right : :left, :top))
end

function cell_axis(pos; title = "", limits = LIMITS)
    ax = Axis(pos; title, titlesize = 10.5, titlegap = 4, aspect = DataAspect())
    hidedecorations!(ax); hidespines!(ax)
    limits!(ax, limits...)
    return ax
end

# ------------------------------------------------------------------ the system (Fig. 1 + Table 1)

function figure_system(sys::System)
    fig = Figure(size = (760, 360), fontsize = 10)
    y_g1, y_g2, y_wind, y_load = 1.45, 0.5, -0.45, -1.4      # wider spacing than the cells: the labels are two lines
    ax = cell_axis(fig[1, 1]; title = "The two-bus system of Section 3.1", limits = LIMITS_SYSTEM)
    g1, g2, g3 = sys.blocks
    farm = sys.wind[1]
    bar!(ax, 0.0, "bus 1"); bar!(ax, LINE_LEN, "bus 2")
    line!(ax, 0.0, @sprintf("%.0f MW line", sys.lines[1].cap))
    x = unit!(ax, 0.0, y_g1, -1, C_FLEX)
    note!(ax, x, y_g1, -1, @sprintf("G1  %.0f MW at %.0f \$/MWh", g1.size, g1.price);
          extra = @sprintf("flexible: sells up to %.0f MW more at %.0f \$/MWh,
buys back up to %.0f MW at %.0f \$/MWh",
                           sys.Rup[1], g1.up, sys.Rdn[1], g1.dn), extra_color = C_TEXT)
    x = unit!(ax, 0.0, y_g2, -1, C_INFLEX)
    note!(ax, x, y_g2, -1, @sprintf("G2  %.0f MW at %.0f \$/MWh", g2.size, g2.price); extra = "inflexible", extra_color = C_TEXT)
    x = unit!(ax, 0.0, y_wind, -1, C_WIND; wind = true)
    note!(ax, x, y_wind, -1, @sprintf("WP  %.0f MW at 0 \$/MWh", farm.cap);
          extra = @sprintf("high %.0f MW with p = %.1f, low %.0f MW with p = %.1f,
forecast %.0f MW",
                           sys.W[1, 1], sys.prob[1], sys.W[1, 2], sys.prob[2], forecast(sys)[1]))
    x = load!(ax, 0.0, y_load, -1, sys.demand[1])
    note!(ax, x, y_load, -1, @sprintf("L1  %.0f MW", sys.demand[1]))
    x = unit!(ax, LINE_LEN, y_g2, 1, C_INFLEX)
    note!(ax, x, y_g2, 1, @sprintf("G3  %.0f MW at %.0f \$/MWh", g3.size, g3.price); extra = "inflexible", extra_color = C_TEXT)
    x = load!(ax, LINE_LEN, y_load, 1, sys.demand[2])
    note!(ax, x, y_load, 1, @sprintf("L2  %.0f MW", sys.demand[2]))
    Label(fig[2, 1], "Fig. 1 and Table 1 of the paper. Black G: the only unit that can be re-dispatched in real time, with " *
                     "its balancing offers\nand limits. Grey G: units that cannot. Red: the wind farm and its two scenarios. " *
                     @sprintf("Load shed costs %.0f \$/MWh.", sys.voll);
          fontsize = 8, color = C_TEXT, justification = :left, tellwidth = false, tellheight = true, halign = :left)
    rowgap!(fig.layout, 1, 2)
    return fig
end

# ------------------------------------------------------------------ the dispatches (Tables 2 and 3)

"Real-time actions of one scenario for a day-ahead dispatch: flow, net regulation per unit, spill, shed, costs."
function balance_scenario(sys::System, dispatch::AbstractVector{<:Real}, scen::Int)
    model = new_model()
    balancing = add_balancing!(model, sys, dispatch, scen)
    @objective(model, Min, balancing.reg + balancing.lost)
    optimize!(model); assert_optimal(model)
    net_per_block = value.(balancing.rup) .- value.(balancing.rdn)
    netreg = zeros(ngen(sys))
    for (k, block) in enumerate(sys.blocks)
        netreg[block.gen] += net_per_block[k]
    end
    return (; flow = value(balancing.f[1]), netreg, spill = value.(balancing.spill), shed = value.(balancing.shed),
            reg = value(balancing.reg), lost = value(balancing.lost))
end

signed(x) = abs(x) < 0.05 ? "" : @sprintf("%+.0f", x)

"""
One cell: the schedule g, pw, flow and the prices λ per bus, with the optional real-time
actions of a scenario on top. Every unit is labelled with what it is paid: day-ahead its
schedule at the day-ahead price of its bus, with its offer in brackets; in real time its
regulation at the balancing price, with its balancing offer in brackets. The wind farm's
deviation from its schedule, net of spillage, is settled at the balancing price and the
load shed is refunded at it.
"""
function cell!(ax, sys::System, g, pw, flow, λ; wind_cap = nothing, rt = nothing, scen = 0)
    symbol = rt === nothing ? "λD" : "λB"
    ys = rt === nothing ? Y_WIDE : Y_CELL          # three-line labels in the day-ahead row need more room
    bar!(ax, 0.0, "bus 1"; price = @sprintf("%s %.0f", symbol, λ[1]))
    bar!(ax, LINE_LEN, "bus 2"; price = @sprintf("%s %.0f", symbol, λ[2]), inner = -1)
    line!(ax, flow, @sprintf("%.0f MW", abs(flow)); color = abs(abs(flow) - sys.lines[1].cap) < 1e-3 ? ACCENT : GRAY3)
    # Day-ahead: quantity at the bus price, offer in brackets. Real time: the regulation at
    # the balancing price, balancing offer in brackets (sale offer up, repurchase offer down).
    dayahead(q, node, offer) = q < 0.05 ? @sprintf("not cleared, offer %.0f > %.0f", offer, λ[node]) :
                               @sprintf("paid %.0f, offer %.0f", λ[node], offer)
    # Balancing offers of a unit on a second line: sale and repurchase price if it can regulate, else inflexible.
    function balancing_offers(unit)
        block = sys.blocks[findfirst(block -> block.gen == unit, sys.blocks)]
        flexible = sys.Rup[unit] > 0 || sys.Rdn[unit] > 0
        return flexible ? @sprintf("\nbalancing offers %.0f up, %.0f down", block.up, block.dn) : "\ninflexible"
    end
    function regulation(unit, node)
        rt === nothing && return ""
        r = rt.netreg[unit]
        abs(r) < 0.05 && return ""
        block = sys.blocks[findfirst(block -> block.gen == unit, sys.blocks)]
        return @sprintf("%+.0f MW at %.0f, offer %.0f", r, λ[node], r > 0 ? block.up : block.dn)
    end
    units = ((1, 1, ys.g1, -1, C_FLEX), (2, 1, ys.g2, -1, C_INFLEX), (3, 2, ys.g2, 1, C_INFLEX))
    for (unit, node, y, side, color) in units
        bus_x = node == 1 ? 0.0 : LINE_LEN
        x = unit!(ax, bus_x, y, side, color)
        if rt === nothing
            note!(ax, x, y, side, @sprintf("G%d  %.0f MW", unit, g[unit]);
                  extra = dayahead(g[unit], node, sys.blocks[unit].price) * balancing_offers(unit), extra_color = C_TEXT)
        else
            note!(ax, x, y, side, @sprintf("G%d  %.0f", unit, g[unit]); extra = regulation(unit, node))
        end
    end
    x = unit!(ax, 0.0, ys.wind, -1, C_WIND; wind = true)
    if rt === nothing
        extra = dayahead(pw[1], 1, 0) * (wind_cap === nothing ? "" : @sprintf(", cap %.0f of %.0f", wind_cap, sys.wind[1].cap))
        note!(ax, x, ys.wind, -1, @sprintf("WP  %.0f MW", pw[1]); extra, extra_color = wind_cap === nothing ? C_TEXT : ACCENT)
    else
        actual = sys.W[1, scen]
        deviation = actual - pw[1] - rt.spill[1]
        extra = @sprintf("%.0f available", actual)
        rt.spill[1] > 0.05 && (extra *= @sprintf(", spill %.0f", rt.spill[1]))
        abs(deviation) > 0.05 && (extra *= @sprintf(", %+.0f MW at %.0f", deviation, λ[1]))
        note!(ax, x, ys.wind, -1, @sprintf("WP  %.0f", pw[1]); extra)
    end
    for (node, side) in ((1, -1), (2, 1))
        bus_x = node == 1 ? 0.0 : LINE_LEN
        x = load!(ax, bus_x, ys.load, side, sys.demand[node])
        shed = rt === nothing ? 0.0 : rt.shed[node]
        note!(ax, x, ys.load, side, @sprintf("L%d  %.0f", node, sys.demand[node]);
              extra = shed < 0.05 ? "" : @sprintf("shed %.0f, refunded at %.0f", shed, λ[node]))
    end
end

function figure_dispatch(sys::System, designs)
    fig = Figure(size = (1300, 680), fontsize = 10)
    rows = ("Day-ahead schedule, MW",
            @sprintf("Real time, high wind: %.0f MW, p = %.1f", sys.W[1, 1], sys.prob[1]),
            @sprintf("Real time, low wind: %.0f MW, p = %.1f", sys.W[1, 2], sys.prob[2]))
    for (r, label) in enumerate(rows)
        Label(fig[r, 1], label; fontsize = 10, color = INK, rotation = π / 2, tellheight = false)
    end
    for (c, (name, result)) in enumerate(designs)
        # Day-ahead flow from bus 1 to bus 2 is bus 1's surplus (a single line, no losses).
        flow = result.g[1] + result.g[2] + result.pw[1] - sys.demand[1]
        expected_λB = result.λB * sys.prob                     # per bus
        title = @sprintf("%s: expected cost %.0f \$\nday-ahead %.0f, balancing %.0f, load shed %.0f\nday-ahead price %.0f \$/MWh, expected balancing price %.0f",
                         name, result.total, result.dacost, result.reg, result.lost, result.λD[1], expected_λB[1])
        ax = cell_axis(fig[1, c + 1]; title)
        cell!(ax, sys, result.g, result.pw, flow, result.λD; wind_cap = name == "ImpD" ? result.pmax[1] : nothing)
        text!(ax, LINE_LEN / 2, -2.15; text = @sprintf("day-ahead cost %.0f \$", result.dacost),
              fontsize = 8.5, color = C_TEXT, align = (:center, :center))
        for scen in 1:nscen(sys)
            rt = balance_scenario(sys, result.p, scen)
            ax = cell_axis(fig[scen + 1, c + 1])
            cell!(ax, sys, result.g, result.pw, rt.flow, result.λB[:, scen]; rt, scen)
            parts = String[]
            abs(rt.reg) > 0.05 && push!(parts, @sprintf("regulation %+.0f \$", rt.reg))
            rt.lost > 0.05 && push!(parts, @sprintf("load shed %.0f \$", rt.lost))
            isempty(parts) && push!(parts, "no balancing needed")
            text!(ax, LINE_LEN / 2, -2.15; text = join(parts, ", "), fontsize = 8.5,
                  color = parts[1] == "no balancing needed" ? C_TEXT : ACCENT, align = (:center, :center))
        end
    end
    Label(fig[4, 2:4],
          "One column per design, one row per stage (Tables 2 and 3 of the paper). Line width is the flow in MW and the triangle its direction, red at the " *
          "100 MW limit.\nBlack numbers are the day-ahead schedule, with what each cleared unit is paid (the day-ahead price of its bus), its offer and its balancing offers; red, " *
          "the real-time actions of that scenario\nand what they are settled at, in \$/MWh: G1's regulation at the balancing price, with its balancing offer, " *
          "the wind farm's deviation from its schedule net of spillage, the load shed refunded.\nImpD clears the wind farm with a cap below its forecast (red, day-ahead row); StochD clears it against " *
          "both scenarios at once. A negative regulation cost\nis G1 buying back its day-ahead energy below its offer. " *
          "λD and λB are the day-ahead and the balancing price at each bus, in \$/MWh (Table 4). StochD's day-ahead price equals its expected balancing price " *
          "by construction;\nConvD's and ImpD's do not. The balancing LPs of StochD and ImpD are degenerate, so their balancing prices are one valid choice " *
          "among many: the paper\nreports 25.67 / 36.50 for StochD and 0 / 75 for ImpD (high / low). ConvD's are unique, set by spillage and load shedding.";
          fontsize = 8, color = C_TEXT, justification = :left, tellwidth = false, tellheight = true, halign = :left)
    colgap!(fig.layout, 6); rowgap!(fig.layout, 4)
    return fig
end

# ------------------------------------------------------------------ main

sys = twobus_system()
designs = [("ConvD", convd(sys)), ("StochD", stochd(sys)), ("ImpD", impd(sys))]

for (stem, fig) in (("twobus_system", figure_system(sys)), ("twobus_dispatch", figure_dispatch(sys, designs)))
    save(figure_path(stem * ".pdf"), fig)
    save(figure_path(stem * ".png"), fig; px_per_unit = 2)
    println("wrote ", stem, " (.pdf, .png)")
end
