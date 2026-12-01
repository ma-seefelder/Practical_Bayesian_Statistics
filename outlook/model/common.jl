# Shared helpers of the chapter-9 models: sampling, convergence checks, summaries and densities on grids.
# Included by halflife.jl and levels.jl; no model is defined here.

using Turing, Random, Statistics, LinearAlgebra, JSON

const N_CHAINS = 4
const N_DRAWS = 2500      # kept draws per chain
const N_ADAPT = 1000      # warm-up (adaptation) iterations per chain
const TARGET_ACCEPT = 0.95

const HERE = @__DIR__
const DATA = normpath(joinpath(HERE, "..", "data"))

"""Sample `model` with NUTS, `N_CHAINS` chains in parallel threads (reproducible with `seed`)."""
function run_nuts(model, seed; target_accept=TARGET_ACCEPT)
    Random.seed!(seed)
    sample(Xoshiro(seed), model, NUTS(N_ADAPT, target_accept), MCMCThreads(), N_DRAWS, N_CHAINS; progress=false)
end

"""Draws of one scalar parameter as a matrix (draw x chain). `vn` is a VarName such as @varname(a[1])."""
draws(ch, vn) = Matrix{Float64}(parent(ch[vn]))

"""Classic split R-hat (Gelman et al. 2013) of a draw x chain matrix."""
function split_rhat(x::AbstractMatrix)
    n = size(x, 1) ÷ 2
    parts = hcat(x[1:n, :], x[n+1:2n, :])
    W = mean(var(parts; dims=1))
    B = n * var(vec(mean(parts; dims=1)))
    sqrt(((n - 1) / n * W + B / n) / W)
end

"""Effective sample size (Geyer's initial positive sequence over all chains)."""
function ess(x::AbstractMatrix)
    n, m = size(x)
    xc = x .- mean(x; dims=1)
    v = sum(abs2, xc) / (n * m)
    acf(lag) = sum(xc[1:n-lag, :] .* xc[1+lag:n, :]) / (m * (n - lag)) / v
    s = 0.0
    lag = 1
    while lag + 1 < n
        pair = acf(lag) + acf(lag + 1)
        pair <= 0 && break
        s += pair
        lag += 2
    end
    m * n / (1 + 2s)
end

"""Convergence table; `pars` is a vector of (name, draw x chain matrix)."""
function diagnostics(ch, pars)
    rows = [(par=nm, rhat=split_rhat(x), ess=ess(x)) for (nm, x) in pars]
    div = Int(sum(Matrix(parent(ch[:numerical_error]))))
    Dict("parameters" => [Dict("name" => r.par, "rhat" => r3(r.rhat), "ess" => round(Int, r.ess)) for r in rows],
         "max_rhat" => r3(maximum(r.rhat for r in rows)), "min_ess" => round(Int, minimum(r.ess for r in rows)),
         "divergences" => div, "draws" => N_CHAINS * N_DRAWS)
end

r3(x) = round(x; digits=3)
sig(x) = round(x; sigdigits=5)

"""Median and equal-tailed 95 % interval."""
summ(x) = Dict("median" => sig(median(x)), "lo" => sig(quantile(x, 0.025)), "hi" => sig(quantile(x, 0.975)))

"""Gaussian kernel density of draws `x` on `grid` (Silverman's bandwidth)."""
function kde(x::AbstractVector, grid::AbstractVector)
    n = length(x)
    h = 0.9 * min(std(x), (quantile(x, 0.75) - quantile(x, 0.25)) / 1.34) * n^(-1 / 5)
    c = 1 / (n * h * sqrt(2π))
    [sig(c * sum(exp(-0.5 * ((g - xi) / h)^2) for xi in x)) for g in grid]
end

lingrid(lo, hi, n) = collect(range(lo, hi; length=n))

load(name) = JSON.parsefile(joinpath(DATA, name))

function save(name, obj)
    path = joinpath(DATA, name)
    tmp = path * ".tmp"
    open(tmp, "w") do io
        write(io, JSON.json(obj; pretty=true))
    end
    Base.Filesystem.rename(tmp, path)   # replace in one step: the slides read this file, never half-written
    println("wrote ", path)
end

software() = Dict("julia" => string(VERSION), "Turing" => string(pkgversion(Turing)),
                  "sampler" => "NUTS, $N_CHAINS chains x $N_DRAWS draws after $N_ADAPT warm-up iterations; target acceptance $TARGET_ACCEPT unless stated per run")
