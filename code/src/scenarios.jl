#=
Wind scenarios for the Morales, Zugno, Pineda, Pinson (EJOR 2014) case study.

Procedure (Section 3.2 of the paper, following Morales, Conejo, Perez-Ruiz 2011):
  1. Per-unit output of the farms at buses 5 and 7 follows Beta(0.71, 0.08) and
     Beta(3.78, 1.62) (means about 0.9 and 0.7).
  2. Target correlation rho is given in the original (Beta) space. The equivalent
     correlation rho' in the normal space is found by solving the Liu and
     Der Kiureghian (1986) integral with Gauss-Hermite quadrature.
  3. N standard normal pairs are correlated with the Cholesky factor of
     [1 rho'; rho' 1] and mapped to the Beta marginals through Phi and the
     inverse Beta CDF.
  4. The sample is reduced with fast forward selection (Heitsch and Romisch 2003),
     Euclidean distance, and the probability of each removed sample is moved to
     its closest selected scenario.

Library part; the command-line driver is scripts/make_scenarios.jl. Include this file
after src/replication.jl (or src/cases.jl) when scenario generation is needed; it is not
included by default because Distributions and FastGaussQuadrature are slow to load.
=#

using Distributions, FastGaussQuadrature, Roots
using LinearAlgebra, Random, Statistics, DelimitedFiles, Printf

const MARG = (Beta(0.71, 0.08), Beta(3.78, 1.62))   # bus 5, bus 7
const EPS = 1e-15  # clip for the inverse CDF at extreme quadrature nodes

"Correlation in Beta space implied by correlation `rho_normal` in normal space (2D Gauss-Hermite)."
function corr_in_beta_space(rho_normal::Real, marginals, nodes::AbstractVector{<:Real},
                            weights::AbstractVector{<:Real})
    mean1, mean2 = mean(marginals[1]), mean(marginals[2])
    std1, std2 = std(marginals[1]), std(marginals[2])
    acc::Float64 = 0.0
    for i in eachindex(nodes), j in eachindex(nodes)
        # gausshermite integrates against exp(-x^2): Z = sqrt(2) x, weight w / sqrt(pi)
        z1 = sqrt(2) * nodes[i]
        z2 = sqrt(2) * nodes[j]
        u1 = z1
        u2 = rho_normal * z1 + sqrt(1 - rho_normal^2) * z2
        x1 = quantile(marginals[1], clamp(cdf(Normal(), u1), EPS, 1 - EPS))
        x2 = quantile(marginals[2], clamp(cdf(Normal(), u2), EPS, 1 - EPS))
        acc += weights[i] * weights[j] / pi * (x1 - mean1) * (x2 - mean2)
    end
    return acc / (std1 * std2)
end

"Correlation in normal space that gives correlation `rho` after mapping to the Beta marginals."
function normal_space_rho(rho::Real, marginals; order::Int = 80)
    nodes, weights = gausshermite(order)
    residual(r) = corr_in_beta_space(r, marginals, nodes, weights) - rho
    at_max = residual(0.999)
    at_max < 0 && error(@sprintf("rho=%.3f not attainable with these marginals (max about %.3f)", rho, at_max + rho))
    return find_zero(residual, (-0.999, 0.999), Roots.Brent(); xatol = 1e-10)
end

"Draw n correlated pairs; returns per-unit outputs for buses 5 and 7."
function sample_wind(rho_normal::Real, marginals, n::Int, rng::AbstractRNG)
    z1 = randn(rng, n)
    z2 = rho_normal .* z1 .+ sqrt(1 - rho_normal^2) .* randn(rng, n)
    wind5 = quantile.(marginals[1], clamp.(cdf.(Normal(), z1), EPS, 1 - EPS))
    wind7 = quantile.(marginals[2], clamp.(cdf.(Normal(), z2), EPS, 1 - EPS))
    return wind5, wind7
end

"""
Fast forward selection of `keep` scenarios from the sample (x, y) with probabilities
`prob`. `dist_to_selected[k]` is the distance from sample k to the closest selected
scenario so far, so the N x N distance matrix is never stored. Returns the selected
indices and their redistributed probabilities.
"""
function fast_forward_selection(x::AbstractVector{<:Real}, y::AbstractVector{<:Real},
                                prob::AbstractVector{<:Real}, keep::Int)
    n = length(x)
    dist_to_selected = fill(Inf, n)
    is_selected = falses(n)
    selected = Int[]
    score = Vector{Float64}(undef, n)
    for _ in 1:keep
        Threads.@threads for u in 1:n
            if is_selected[u]
                score[u] = Inf
                continue
            end
            xu, yu = x[u], y[u]
            acc = 0.0
            @inbounds for k in 1:n
                acc += prob[k] * min(hypot(x[k] - xu, y[k] - yu), dist_to_selected[k])
            end
            score[u] = acc
        end
        u = argmin(score)
        push!(selected, u)
        is_selected[u] = true
        @inbounds for k in 1:n
            dist_to_selected[k] = min(dist_to_selected[k], hypot(x[k] - x[u], y[k] - y[u]))
        end
    end
    # Redistribute: each sample's probability goes to its closest selected scenario.
    reduced_prob = zeros(keep)
    for k in 1:n
        best, owner = Inf, 0
        for (j, u) in enumerate(selected)
            dist = hypot(x[k] - x[u], y[k] - y[u])
            if dist < best
                best, owner = dist, j
            end
        end
        reduced_prob[owner] += prob[k]
    end
    return selected, reduced_prob
end

"Weighted correlation of x and y under weights w."
function wcorr(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, w::AbstractVector{<:Real})
    mean_x, mean_y = sum(w .* x), sum(w .* y)
    cov_xy = sum(w .* (x .- mean_x) .* (y .- mean_y))
    return cov_xy / sqrt(sum(w .* (x .- mean_x) .^ 2) * sum(w .* (y .- mean_y) .^ 2))
end

"""
Scenario file for (rho, seed) in `dir`, written on first use with the procedure above
(n samples reduced to `keep`). Seed 2014 reproduces the base files in data/.
"""
function scenario_file(rho::Real, seed::Int; dir::AbstractString = SCEN_DIR, n::Int = 10_000,
                       keep::Int = 100, verbose::Bool = true)
    mkpath(dir)
    path = joinpath(dir, @sprintf("wind_rho%02d_seed%d.csv", round(Int, 100rho), seed))
    isfile(path) && return path
    rho_normal = normal_space_rho(rho, MARG)
    wind5, wind7 = sample_wind(rho_normal, MARG, n, Xoshiro(seed))
    selected, reduced_prob = fast_forward_selection(wind5, wind7, fill(1.0 / n, n), keep)
    write_scenarios(path, selected, reduced_prob, wind5, wind7)
    verbose && @printf("  scenarios rho=%.2f seed=%d: sample corr %.3f, reduced corr %.3f -> %s\n",
                       rho, seed, cor(wind5, wind7), wcorr(wind5[selected], wind7[selected], reduced_prob), path)
    return path
end

function write_scenarios(path::AbstractString, selected::AbstractVector{Int},
                         reduced_prob::AbstractVector{<:Real},
                         wind5::AbstractVector{<:Real}, wind7::AbstractVector{<:Real})
    open(path, "w") do io
        println(io, "scenario,prob,w5_pu,w7_pu")
        writedlm(io, hcat(1:length(selected), reduced_prob, wind5[selected], wind7[selected]), ',')
    end
end
