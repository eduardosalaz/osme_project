#=
Folders of the project, the three 24-bus cases of Morales et al. (2014), Section 3.2,
and small helpers shared by the sweep scripts. No solver is needed to include this file,
so the plotting scripts can use it on its own.
=#

using Printf

const ROOT = dirname(@__DIR__)                      # the code/ folder
const DATA_DIR = joinpath(ROOT, "data")             # 24-bus data and base scenario files
const SCEN_DIR = joinpath(DATA_DIR, "scenarios")    # scenario files per seed
const RESULTS_DIR = joinpath(ROOT, "results")       # CSV outputs, script logs and Gurobi logs
const FIG_DIR = joinpath(ROOT, "figures")           # figures (not tracked)

results_path(name::AbstractString) = (mkpath(RESULTS_DIR); joinpath(RESULTS_DIR, name))
figure_path(name::AbstractString) = (mkpath(FIG_DIR); joinpath(FIG_DIR, name))

"""
The three 24-bus cases. Fields: label (key used in the CSV outputs), title (figure
title), file (figure file stem), rho (wind correlation), congested (halved northern
lines, Fig. 3), pens (penetration grid), quick_pen (the one point run in quick mode),
paper_break (the paper's breaking point, %).
"""
const CASES = (
    (label = "Fig2a rho=0.35", title = "Fig. 2a: ρ = 0.35", file = "fig2a",
     rho = 0.35, congested = false, pens = 0.20:0.025:0.45, quick_pen = 0.38, paper_break = 38),
    (label = "Fig2b rho=0.75", title = "Fig. 2b: ρ = 0.75", file = "fig2b",
     rho = 0.75, congested = false, pens = 0.20:0.025:0.45, quick_pen = 0.38, paper_break = 33),
    (label = "Fig3 rho=0.75 congested", title = "Fig. 3: ρ = 0.75, limited access to the north", file = "fig3",
     rho = 0.75, congested = true, pens = 0.10:0.025:0.40, quick_pen = 0.30, paper_break = 22),
)

"Base scenario file (seed 2014) of a case, as produced by scripts/make_scenarios.jl."
scen_file(case::NamedTuple) = joinpath(DATA_DIR, @sprintf("wind_scenarios_rho%02d.csv", round(Int, 100case.rho)))

"Penetration grid of a case: the full one, or every other point in quick mode."
pens_of(case::NamedTuple; quick::Bool = false) = quick ? case.pens[1:2:end] : case.pens

"First penetration where ConvD exceeds StochD by `rel` (linear interpolation), in %."
function rel_break(pens::AbstractVector{<:Real}, conv_cost::AbstractVector{<:Real},
                   stoch_cost::AbstractVector{<:Real}; rel::Real = 0.05)
    excess = (conv_cost .- stoch_cost) ./ stoch_cost
    i = findfirst(>=(rel), excess)
    (i === nothing) && return NaN
    i == 1 && return 100pens[1]
    t = (rel - excess[i-1]) / (excess[i] - excess[i-1])
    return 100 * (pens[i-1] + t * (pens[i] - pens[i-1]))
end

"Read a CSV with a header row into a vector of Dicts (no CSV.jl dependency)."
function read_csv(path::AbstractString)
    lines = filter(!isempty, strip.(readlines(path)))
    header = String.(split(lines[1], ","))
    return [Dict{String,String}(zip(header, String.(split(line, ",")))) for line in lines[2:end]]
end
num(x::AbstractString) = parse(Float64, x)
int(x::AbstractString) = parse(Int, x)
