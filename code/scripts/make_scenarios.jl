#=
Wind scenarios for the Morales, Zugno, Pineda, Pinson (EJOR 2014) case study: 10,000
correlated Beta samples per correlation level, reduced to 100 scenarios (see
src/scenarios.jl for the procedure). Writes data/wind_scenarios_rho35.csv and
data/wind_scenarios_rho75.csv, the base scenario files of every other script.

Setup:  ] add Distributions FastGaussQuadrature Roots
Run:    julia -t auto make_scenarios.jl                      (paper setup)
        julia -t auto make_scenarios.jl --n 1000 --keep 10 --rho 0.35   (quick test)
Options: --seed 2014 --n 10000 --keep 100 --rho 0.35 0.75
=#

include(joinpath(@__DIR__, "..", "src", "cases.jl"))
include(joinpath(@__DIR__, "..", "src", "scenarios.jl"))
using Statistics

function main(; seed::Int = 2014, n::Int = 10_000, keep::Int = 100, rhos::Vector{Float64} = [0.35, 0.75])
    @printf("Beta means: w5 %.4f, w7 %.4f  (threads: %d)\n",
            mean(MARG[1]), mean(MARG[2]), Threads.nthreads())
    for rho in rhos
        rng = Xoshiro(seed)
        rho_normal = normal_space_rho(rho, MARG)
        wind5, wind7 = sample_wind(rho_normal, MARG, n, rng)
        prob = fill(1.0 / n, n)
        seconds = @elapsed selected, reduced_prob = fast_forward_selection(wind5, wind7, prob, keep)
        wind5_reduced, wind7_reduced = wind5[selected], wind7[selected]

        out = joinpath(DATA_DIR, @sprintf("wind_scenarios_rho%02d.csv", round(Int, 100rho)))
        write_scenarios(out, selected, reduced_prob, wind5, wind7)

        @printf("\nrho=%.2f: normal-space rho'=%.4f -> %s (reduction %.1f s)\n", rho, rho_normal, out, seconds)
        @printf("  full sample  mean [%.4f %.4f]  corr %.4f\n", mean(wind5), mean(wind7), cor(wind5, wind7))
        @printf("  reduced      mean [%.4f %.4f]  corr %.4f  prob sum %.6f  min/max prob %.4f/%.4f\n",
                sum(reduced_prob .* wind5_reduced), sum(reduced_prob .* wind7_reduced),
                wcorr(wind5_reduced, wind7_reduced, reduced_prob), sum(reduced_prob),
                minimum(reduced_prob), maximum(reduced_prob))
    end
end

"Parse --seed, --n, --keep and --rho from the command line into keyword arguments."
function parse_args(args::Vector{String})
    kw = Dict{Symbol,Any}()
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg == "--seed"
            kw[:seed] = parse(Int, args[i+1]); i += 2
        elseif arg == "--n"
            kw[:n] = parse(Int, args[i+1]); i += 2
        elseif arg == "--keep"
            kw[:keep] = parse(Int, args[i+1]); i += 2
        elseif arg == "--rho"
            rhos = Float64[]; i += 1
            while i <= length(args) && !startswith(args[i], "--")
                push!(rhos, parse(Float64, args[i])); i += 1
            end
            kw[:rhos] = rhos
        else
            error("unknown argument $arg")
        end
    end
    return kw
end

main(; parse_args(ARGS)...)
