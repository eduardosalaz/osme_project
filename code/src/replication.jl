#=
ConvD, StochD and ImpD from Morales, Zugno, Pineda, Pinson, "Electricity market clearing
with improved scheduling of stochastic production", EJOR 235 (2014), in JuMP + Gurobi.

Include this file from a script:  include(joinpath(@__DIR__, "..", "src", "replication.jl"))

One formulation serves both the two-bus example and the 24-bus case:
  - DC network, single period, inelastic demand.
  - Conventional units offer price/quantity blocks. Balancing is per block: upward
    regulation from undispatched capacity at block price `up`, downward regulation of
    dispatched energy repurchased at block price `dn`, plus unit-level limits R+ and R-.
  - Wind farms at zero marginal cost; scenarios give realized output in MW.
  - Real-time balancing per scenario with spillage, load shedding at VOLL and
    real-time flow limits (the paper's problem (2)).

Files
  cases.jl        folders, the three 24-bus cases, sweep helpers (no solver needed)
  system.jl       data structures and the shared Gurobi environment
  formulation.jl  the building blocks: network, day-ahead clearing, balancing
  dispatch.jl     clearing and balancing_eval LPs; the ConvD and StochD models
  impd.jl         the ImpD bilevel model as a single-level MILP, and a brute-force check
  settlement.jl   energy-only settlement: profits per participant and scenario
  data.jl         loader for the 24-bus case (CSV files in data/)
  ties.jl         optimistic vs pessimistic tie-breaking of the day-ahead clearing
  scenarios.jl    wind scenario generation (not included here: heavy dependencies;
                  include it explicitly when needed)

Models (sys is a System, see system.jl for the naming used in the code)
  convd(sys)   day-ahead clears wind up to its expected production, then balancing
  stochd(sys)  two-stage stochastic dispatch (the efficiency benchmark)
  impd(sys)    bilevel: choose the wind cap p_W^max so that the conventional clearing
             minimizes expected total cost; lower level replaced by KKT + SOS1
  impd_grid    brute-force check of impd over a grid of caps (no KKT involved)

Prices
  ConvD/ImpD: day-ahead price is the dual of the clearing LP; balancing prices are
  duals of problem (2) solved after the day-ahead dispatch is fixed (Section 2.4).
  StochD: both prices come from the duals of the stochastic program (3), mapped to the
  paper's form of (3e); see stochd. Balancing prices are often degenerate (e.g. a unit
  exactly at its R+ limit), so a solver may return a different but equally valid value
  than the paper.
=#

using JuMP, Gurobi, Printf

include("cases.jl")
include("system.jl")
include("formulation.jl")
include("dispatch.jl")
include("impd.jl")
include("settlement.jl")
include("data.jl")
include("ties.jl")

# One Gurobi log per script run, results/gurobi_<script>.txt (see gurobi_log! in system.jl).
# Nothing is logged when these files are included from the REPL.
isempty(PROGRAM_FILE) || gurobi_log!(results_path("gurobi_" * splitext(basename(PROGRAM_FILE))[1] * ".txt"))
