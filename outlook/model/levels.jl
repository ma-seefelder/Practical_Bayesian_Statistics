# Steady-state levels: does HAP40 follow HTT, and is there a genotype effect beyond that? One hierarchical model over
# three tissues (fibroblasts, lymphoblastoid cell lines, mouse striatum).
#
#   julia --project=. -t 4 levels.jl            (run inside outlook/model; Julia 1.13, Turing 0.48)
#
# Reads  ../data/hap40_htt_levels.json
# Writes ../data/levels_results.json
#
# Model (log scale, every value a share of the mean of the controls of its tissue t):
#   ln(HAP40) = a_t + b_t * x + d_t * HD + eps,   eps ~ N(0, sigma_t),   x = ln(HTT) centred within the tissue
#   b_t ~ N(b, tau_b)   coupling (log-log slope within genotype; 1 = proportional, 0 = none)
#   d_t ~ N(d, tau_d)   genotype effect on HAP40 at the same HTT level (ln ratio HD / control)
#   b and d are the effects over all tissues (partial pooling; tau_b, tau_d the spread between tissues).
# Priors: a_t ~ N(0, 1.5); b, d ~ N(0, 1.5); sigma_t ~ HalfNormal(1); tau_b, tau_d ~ HalfNormal(0.5).
# Evidence for a genotype effect: Savage-Dickey Bayes factor for d = 0 at four prior widths of d.

include("common.jl")

const LEV = load("hap40_htt_levels.json")

@model function levels(x, y, hd, tis, T, pr)
    a  ~ filldist(Normal(0, 1.5), T)                       # control level per tissue
    b  ~ Normal(0, pr.b_sd)                                # coupling over all tissues
    d  ~ Normal(0, pr.d_sd)                                # genotype effect over all tissues
    τb ~ truncated(Normal(0, pr.τ_scale); lower=0)
    τd ~ truncated(Normal(0, pr.τ_scale); lower=0)
    zb ~ filldist(Normal(), T)
    zd ~ filldist(Normal(), T)
    σ  ~ filldist(truncated(Normal(0, 1); lower=0), T)
    bt = b .+ τb .* zb                                     # coupling per tissue
    dt = d .+ τd .* zd                                     # genotype effect per tissue
    y ~ MvNormal(a[tis] .+ bt[tis] .* x .+ dt[tis] .* hd, Diagonal(σ[tis] .^ 2))
end

const PRIOR = (b_sd=1.5, d_sd=1.5, τ_scale=0.5)
const GRID_B = lingrid(-0.6, 1.8, 241)
const GRID_D = lingrid(-1.6, 1.0, 261)

function data()
    x, y, hd, tis = Float64[], Float64[], Float64[], Int[]
    for (t, tissue) in enumerate(LEV["tissues"])
        s = tissue["samples"]
        lx = [log(Float64(r["htt"])) for r in s]
        append!(x, lx .- mean(lx))
        append!(y, [log(Float64(r["hap40"])) for r in s])
        append!(hd, [Float64(r["hd"]) for r in s])
        append!(tis, fill(t, length(s)))
    end
    x, y, hd, tis
end

"""Posterior density of d at 0 from the draws (kernel density, evaluated on a fine grid around 0)."""
dens_at_0(d) = kde(d, [0.0])[1]

function fit(seed; pr=PRIOR)
    x, y, hd, tis = data()
    T = length(LEV["tissues"])
    ch = run_nuts(levels(x, y, hd, tis, T, pr), seed; target_accept=0.99)   # three tissues: funnel-shaped posterior of τ
    b, d = draws(ch, @varname(b)), draws(ch, @varname(d))
    τb, τd = draws(ch, @varname(τb)), draws(ch, @varname(τd))
    bt = [b .+ τb .* draws(ch, @varname(zb[t])) for t in 1:T]
    dt = [d .+ τd .* draws(ch, @varname(zd[t])) for t in 1:T]
    ch, b, d, bt, dt, τb, τd
end

effect(v, grid) = merge(summ(v), Dict("p_gt_0" => r3(mean(v .> 0)), "p_lt_0" => r3(mean(v .< 0)), "density" => kde(v, grid)))

t0 = time()
ch, b, d, bt, dt, τb, τd = fit(2201)
T = length(LEV["tissues"])
pars = vcat([("b", b), ("d", d), ("τb", τb), ("τd", τd)], [("b $(t)", bt[t]) for t in 1:T], [("d $(t)", dt[t]) for t in 1:T])
res = Dict{String,Any}(
    "generated_by" => "outlook/model/levels.jl", "software" => software(),
    "model" => "ln(HAP40) = a_t + b_t x + d_t HD + ε; b_t ~ N(b, τb), d_t ~ N(d, τd); x = ln(HTT) centred per tissue; shares of the control mean",
    "priors" => "a_t ~ N(0, 1.5); b, d ~ N(0, 1.5); σ_t ~ HalfNormal(1); τb, τd ~ HalfNormal(0.5)",
    "grid" => Dict("coupling" => sig.(GRID_B), "genotype" => sig.(GRID_D)),
    "tissues" => [Dict("id" => tis["id"], "label" => tis["label"], "n" => length(tis["samples"]),
                       "n_hd" => sum(Int(r["hd"]) for r in tis["samples"]),
                       "coupling" => effect(vec(bt[t]), GRID_B), "genotype" => effect(vec(dt[t]), GRID_D),
                       "genotype_ratio" => summ(exp.(vec(dt[t]))))
                  for (t, tis) in enumerate(LEV["tissues"])],
    "pooled" => Dict("coupling" => effect(vec(b), GRID_B), "genotype" => effect(vec(d), GRID_D),
                     "genotype_ratio" => summ(exp.(vec(d))), "tau_coupling" => summ(vec(τb)), "tau_genotype" => summ(vec(τd))),
    "diagnostics" => diagnostics(ch, pars),
    "target_accept" => 0.99,
)
println("coupling ", res["pooled"]["coupling"]["median"], " [", res["pooled"]["coupling"]["lo"], ", ", res["pooled"]["coupling"]["hi"], "] P>0 ",
        res["pooled"]["coupling"]["p_gt_0"], "; genotype P<0 ", res["pooled"]["genotype"]["p_lt_0"], "  R̂ ", res["diagnostics"]["max_rhat"],
        " div ", res["diagnostics"]["divergences"])

# Savage-Dickey: BF10 for a genotype effect over all tissues (d != 0) = prior density of d at 0 / posterior density at 0
bfs = Dict[]
for (j, w) in enumerate((0.25, 0.5, 1.0, 1.5))
    dd = w == PRIOR.d_sd ? vec(d) : vec(fit(2210 + j; pr=merge(PRIOR, (d_sd=w,)))[3])
    bf10 = pdf(Normal(0, w), 0.0) / dens_at_0(dd)
    push!(bfs, Dict("d_prior_sd" => w, "bf10" => sig(bf10), "p_lt_0" => r3(mean(dd .< 0))))
    println("genotype prior sd $w: BF10 = ", round(bf10; digits=2))
end
res["genotype_bf"] = bfs
res["runtime_s"] = round(time() - t0; digits=1)
save("levels_results.json", res)
