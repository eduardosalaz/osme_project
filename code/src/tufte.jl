#=
Figure style shared by every plotting script, after Tufte (the tufte skill: show the data,
erase non-data ink, range frames, no legends, direct labels, grey for context and one red
accent on the focal value). Palette from the skill's presets/html-svg.md.

Include after CairoMakie is loaded; call tufte_theme!() once before drawing.
=#

const INK = colorant"#1a1a1a"      # data, text
const PAPER = colorant"#fafaf7"    # background
const RULE = colorant"#d8d4cc"     # dividers
const MUTED = colorant"#8a857c"    # captions
const ACCENT = colorant"#b3261e"   # the one focal colour
const GRAY1 = colorant"#efece4"    # faintest
const GRAY2 = colorant"#c8c2b5"    # light element
const GRAY3 = colorant"#6b665d"    # secondary text, context data

"Font scale of the current theme: 1 for the report, larger for slide versions of a figure."
const FONT_SCALE = Ref(1.0)

"Set the Makie theme: paper background, no grid, spines trimmed to the ticks (range frame).
`scale` multiplies every font size (slide versions of the figures)."
function tufte_theme!(; scale::Real = 1.0)
    FONT_SCALE[] = scale
    s = scale
    set_theme!(Theme(
        backgroundcolor = PAPER, fontsize = 13s, textcolor = INK,
        Axis = (backgroundcolor = PAPER, xgridvisible = false, ygridvisible = false,
                topspinevisible = false, rightspinevisible = false, spinewidth = 0.6,
                leftspinecolor = GRAY3, bottomspinecolor = GRAY3, xtrimspine = true, ytrimspine = true,
                xtickcolor = GRAY3, ytickcolor = GRAY3, xticksize = 3, yticksize = 3, xtickwidth = 0.6, ytickwidth = 0.6,
                xticklabelcolor = GRAY3, yticklabelcolor = GRAY3, xticklabelsize = 12s, yticklabelsize = 12s,
                xlabelsize = 14s, ylabelsize = 14s, xlabelcolor = GRAY3, ylabelcolor = GRAY3,
                titlesize = 15s, titlefont = :regular, titlealign = :left, titlecolor = INK, titlegap = 10),
        Label = (color = INK,),
        Colorbar = (ticklabelcolor = GRAY3, labelcolor = GRAY3, tickcolor = GRAY3, spinewidth = 0,
                    ticklabelsize = 12s, labelsize = 14s),
    ))
end

"Small grey annotation."
note(ax, x, y, s; kw...) = text!(ax, x, y; text = s, fontsize = 12FONT_SCALE[], color = GRAY3, kw...)

"Integer string of a number."
fmt(x) = string(round(Int, x))
