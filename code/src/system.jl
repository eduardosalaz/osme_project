#=
Data structures for a power system (two-bus or 24-bus) and the shared Gurobi environment.

Naming used throughout src/ and scripts/:
  sys        a System
  model      a JuMP Model
  clearing   the named tuple returned by add_clearing! or clear_dayahead (day-ahead clearing)
  balancing  the named tuple returned by add_balancing! for one scenario
  scen       a scenario index; n_scen, n_gen, n_blocks, n_wind, n_nodes, n_lines are counts
  k, j, n, l, g  indices of blocks, wind farms, nodes, lines and generators, as in the paper
Result fields keep the paper's symbols (p, pw, pmax, λD, λB, ...) so the scripts and
the docstrings can be read against the equations.
=#

struct Line
    from::Int
    to::Int
    b::Float64      # susceptance: flow = b * (theta_from - theta_to), in MW
    cap::Float64    # MW
end

struct Block
    gen::Int
    node::Int
    size::Float64
    price::Float64  # day-ahead offer, $/MWh
    up::Float64     # balancing sale price, $/MWh
    dn::Float64     # balancing repurchase price, $/MWh
    cost::Float64   # true marginal production cost, $/MWh (offer before tie-breaking)
end
Block(gen::Int, node::Int, size::Real, price::Real, up::Real, dn::Real) =
    Block(gen, node, size, price, up, dn, price)

struct Wind
    node::Int
    cap::Float64    # installed capacity, MW
    price::Float64  # day-ahead offer, $/MWh (0 in the paper; tiny values break ties)
end
Wind(node::Int, cap::Real) = Wind(node, cap, 0.0)

Base.@kwdef struct System
    nnodes::Int
    ref::Int = 1
    lines::Vector{Line}
    blocks::Vector{Block}
    Rup::Vector{Float64}       # per generator
    Rdn::Vector{Float64}
    demand::Vector{Float64}    # per node, MW
    wind::Vector{Wind}
    W::Matrix{Float64}         # realized wind (farm, scenario), MW
    prob::Vector{Float64}
    voll::Float64
end

nscen(sys::System) = length(sys.prob)
ngen(sys::System) = length(sys.Rup)
forecast(sys::System) = sys.W * sys.prob
"Block indices of every generator, as a vector of index vectors."
gen_blocks(sys::System) = [findall(block -> block.gen == g, sys.blocks) for g in 1:ngen(sys)]
"Output of every generator for a per-block dispatch."
gen_output(sys::System, dispatch::AbstractVector) =
    [sum(dispatch[k] for k in block_ids; init = 0.0) for block_ids in gen_blocks(sys)]
block_sizes(sys::System) = [block.size for block in sys.blocks]
wind_caps(sys::System) = [farm.cap for farm in sys.wind]

# ------------------------------------------------------------------ solver

function assert_optimal(model::Model)
    status = termination_status(model)
    status == OPTIMAL || error("solver returned $status")
end

# One Gurobi environment for the whole session: every evaluate() builds 100 small LPs,
# and creating a new environment per model would re-check the license and print the
# banner each time.
const GRB_ENV = Ref{Gurobi.Env}()
function grb_env()
    isassigned(GRB_ENV) || (GRB_ENV[] = Gurobi.Env(; output_flag = 0))
    return GRB_ENV[]
end

# Gurobi log of the running script, one text file per run (replication.jl sets it to
# results/gurobi_<script>.txt). Only the models worth reading are logged, the ImpD MILP
# and the StochD LP: the hundreds of small balancing LPs behind every balancing_eval are not,
# or the file would be unreadable. log_note() writes a marker line before a solve so it
# can be matched to its point.
const GRB_LOG = Ref("")
function gurobi_log!(path::AbstractString)
    GRB_LOG[] = path
    isempty(path) && return
    mkpath(dirname(path))
    open(path, "w") do io
        println(io, "# Gurobi log of ", basename(path), ", started ", Libc.strftime("%Y-%m-%d %H:%M:%S", time()))
    end
end
log_note(msg::AbstractString) = isempty(GRB_LOG[]) || open(io -> println(io, "\n# ", msg), GRB_LOG[], "a")

function new_model(; silent::Bool = true, log::Bool = false)
    model = Model(() -> Gurobi.Optimizer(grb_env()))
    # The shared environment is created with OutputFlag = 0, so output has to be
    # switched on per model when wanted.
    if log && !isempty(GRB_LOG[])
        set_attribute(model, "LogFile", GRB_LOG[])
        set_attribute(model, "LogToConsole", silent ? 0 : 1)
        set_attribute(model, "OutputFlag", 1)
    else
        silent ? set_silent(model) : set_attribute(model, "OutputFlag", 1)
    end
    # Dual simplex for every LP and for the MILP relaxations. Gurobi's default for the
    # larger LPs (StochD, the optimistic inner problem) is the concurrent optimizer, which
    # races primal simplex, dual simplex and barrier and keeps whichever finishes first.
    # The balancing LPs are degenerate, so the duals (prices, hence profits) returned that
    # way change from run to run; costs do not. One fixed method makes runs reproducible.
    set_attribute(model, "Method", 1)
    return model
end
