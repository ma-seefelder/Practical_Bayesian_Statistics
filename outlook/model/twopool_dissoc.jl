# Two pools with dissociation: how much does "a pool of free HAP40" rest on the assumption that the complex does not
# dissociate?
#
#   julia --project=. -t 4 twopool_dissoc.jl         main analysis -> ../data/dissoc_results.json
#   julia --project=. -t 4 twopool_dissoc.jl grid    prior-median grid -> ../data/dissoc_grid.json
#   (run inside outlook/model; Julia 1.13, Turing 0.48; the two calls are independent and can run in parallel)
#
# Model after cycloheximide (no synthesis); bound HAP40 leaves the complex with k_off, free HAP40 is degraded with k_f,
# the complex with k_c; rebinding of free HAP40 is neglected:
#   dF/dt = -k_f F + k_off C,   dC/dt = -(k_c + k_off) C,   F(0) = phi, C(0) = 1 - phi
#   f(t) = F + C = phi exp(-k_f t) + (1 - phi) exp(-l t) [1 + k_off (1 - exp(-(k_f - l) t)) / (k_f - l)],  l = k_c + k_off
# k_off -> 0 gives the static two-pool model of twopool.jl; fast dissociation (k_off >> k_c) makes bound HAP40 behave
# like free HAP40, i.e. a one-pool curve. Priors as in twopool.jl, plus the half-life of dissociation T1/2,off = ln 2 / k_off:
#   (a) "dissociation very unlikely" (the author: the complex is very large and extremely stable):
#       T1/2,off ~ LogNormal(ln 1000 h, 1.5): median about 6 weeks, more than ten times the complex turnover (~80 h);
#       95 % between about 50 h and 19 000 h; P(T1/2,off < 10 h) = 0.001
#   (b) weakly informative: T1/2,off ~ LogNormal(ln 10 h, 3): 95 % between about 2 min and 5 months
#   grid: T1/2,off ~ LogNormal(ln m, 1) for prior medians m from 1 h to 1000 h
# Puromycin is not included here (it would lengthen the runs and adds little information about phi, see twopool.jl).
# Extra run `two_lines_b_kf_cell`: prior (b) and k_f per line and condition, i.e. both identifying assumptions relaxed.
# Variant (c) `two_lines_c`: prior (b), but dissociation acts at endogenous HTT only (k_off = 0 at excess HTT, as if released
# HAP40 were recaptured by excess free HTT): then nothing in the excess-HTT condition bounds k_off. Assumptions of (a), (b):
# k_off equal in both conditions and no rebinding.
# Sampling: target acceptance 0.95, raised to 0.99 and 0.999 while divergent transitions occur, then up to two other seeds.
# In variant (c) and in (b) with k_f per line and condition, the posterior has a ridge between phi and k_off; divergent
# transitions persist (also at 0.9999 and max tree depth 12), so these runs are kept with a note and read as "not determined".

include("twopool.jl")   # data tables, static two-pool model, PSIS-LOO and helpers; its runs do not start

"""(1 - exp(-x t)) / x, stable for x -> 0 and for negative x (always >= 0)."""
gfun(x, t) = abs(x * t) < 1e-8 ? t * (1 - x * t / 2) : -expm1(-x * t) / x

"""ln f(t) of the dissociation model."""
lf_dissoc(φ, kf, kc, koff, t) = (λ = kc + koff; logaddexp2(log(φ) - kf * t, log1p(-φ) - λ * t + log1p(koff * gfun(kf - λ, t))))

@model function twopool_dissoc(t, ly, blk, cell, blk_cell, n_cell, pr, pd, kfg=ones(Int, length(blk_cell)), n_kf=1,
                                koff_on=ones(length(blk_cell)))
    B = length(blk_cell)
    t12c ~ LogNormal(log(pr.c_med), pr.c_sd)                           # half-life of the complex [h] (HTT literature)
    t12f ~ filldist(truncated(LogNormal(log(pr.f_med), pr.f_sd); upper=t12c), n_kf)   # half-life of free HAP40 [h]
    t12off ~ LogNormal(log(pd.med), pd.sd)                              # half-life of dissociation of the complex [h]
    φ ~ filldist(Beta(1, 1), n_cell)                                    # share of free HAP40 at t = 0
    σ ~ filldist(truncated(Normal(0, 1); lower=0), n_cell)
    τ ~ truncated(Normal(0, pr.τ_scale); lower=0)                       # between-blot SD of ln k_f
    z ~ filldist(Normal(), B)
    α ~ filldist(Normal(0, 10), B)
    kc, koff = LN2 / t12c, LN2 / t12off
    kf = (LN2 ./ t12f[kfg]) .* exp.(τ .* z)
    # koff_on[b] = 0: no net dissociation in that blot (variant: released HAP40 is recaptured by excess free HTT)
    μ = [α[blk[i]] + lf_dissoc(φ[blk_cell[blk[i]]], kf[blk[i]], kc, koff * koff_on[blk[i]], t[i]) for i in eachindex(t)]
    ly ~ MvNormal(μ, Diagonal(σ[cell] .^ 2))
end

const PRIOR_OFF_A = (med=1000.0, sd=1.5, text="T½,off ~ LogNormal(ln 1000 h, 1.5): dissociation very unlikely")
const PRIOR_OFF_B = (med=10.0, sd=3.0, text="T½,off ~ LogNormal(ln 10 h, 3): weakly informative")
const GRID_LN_OFF = lingrid(log(0.01), log(1e6), 300)   # ln T½,off [h]
const GRID_MEDIANS = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]

ranks(x) = invperm(sortperm(x))
spearman(x, y) = cor(ranks(x), ranks(y))

"""Like run_until_no_divergence (twopool.jl), then up to `extra_seeds` further runs with other seeds at target acceptance 0.999."""
function run_dissoc(m, seed, extra_seeds)
    ch, ta = run_until_no_divergence(m, seed)
    used = seed
    for j in 1:extra_seeds
        sum(Matrix(parent(ch[:numerical_error]))) == 0 && break
        used = seed + 1000j
        ch, ta = run_nuts(m, used; target_accept=0.999), 0.999
    end
    ch, ta, used
end

const RIDGE_NOTE = "ridge between φ and k_off (fast dissociation makes φ irrelevant at endogenous HTT): divergent transitions " *
                   "persist at target acceptance 0.999 and 0.9999 (max tree depth 12); read the intervals as 'not determined'"

function fit_dissoc(ids, seed; rows, pd, pr=PRIOR_TP, kf_by=:shared, koff_by=:shared, extra_seeds=2, note="", label="")
    ix = index_tables(rows)
    nc, B = length(ix.cells), length(ix.blocks)
    t, ly = [r.t for r in rows], log.([r.f for r in rows])
    kfg = kf_by == :shared ? ones(Int, B) : ix.blk_cell          # :cell = one k_f per line and condition
    nkf = maximum(kfg)
    koff_on = [koff_by == :endog && b[2] != 1 ? 0.0 : 1.0 for b in ix.blocks]   # :endog = dissociation at endogenous HTT only
    ch, ta, used_seed = run_dissoc(twopool_dissoc(t, ly, ix.blk, ix.cell, ix.blk_cell, nc, pr, pd, kfg, nkf, koff_on), seed, extra_seeds)
    φ = reduce(hcat, [col(ch, @varname(φ[j])) for j in 1:nc])
    σ = reduce(hcat, [col(ch, @varname(σ[j])) for j in 1:nc])
    z = reduce(hcat, [col(ch, @varname(z[b])) for b in 1:B])
    α = reduce(hcat, [col(ch, @varname(α[b])) for b in 1:B])
    t12f = reduce(hcat, [col(ch, @varname(t12f[g])) for g in 1:nkf])
    t12c, t12off, τ = col(ch, @varname(t12c)), col(ch, @varname(t12off)), col(ch, @varname(τ))
    kf0, kc, koff = LN2 ./ t12f, LN2 ./ t12c, LN2 ./ t12off
    S = length(t12c)
    ll = Matrix{Float64}(undef, S, length(t))
    for (i, r) in enumerate(rows)
        b, c = ix.blk[i], ix.cell[i]
        kf = kf0[:, kfg[b]] .* exp.(τ .* z[:, b])
        μ = α[:, b] .+ lf_dissoc.(φ[:, c], kf, kc, koff .* koff_on[b], r.t)
        ll[:, i] = logpdf.(Normal.(μ, σ[:, c]), ly[i])
    end
    cells = Dict[]
    for (j, (l, c)) in enumerate(ix.cells)
        b1 = findfirst(==(j), ix.blk_cell)
        g, on = kfg[b1], koff_on[b1]
        F = [exp(lf_dissoc(φ[s, j], kf0[s, g], kc[s], koff[s] * on, tt)) for s in 1:S, tt in GRID_T]   # typical blot (z = 0)
        push!(cells, Dict("series" => ids[l], "condition" => c == 1 ? "uninduced" : "induced",
                          "phi" => merge(summ(φ[:, j]), Dict("density" => share_density(φ[:, j]),
                                                             "lower_95" => sig(quantile(φ[:, j], 0.05)),
                                                             "p_gt_half" => r3(mean(φ[:, j] .> 0.5)))),
                          "cor_logit_phi_ln_t12off" => Dict("pearson" => r3(cor(logit.(φ[:, j]), log.(t12off))),
                                                            "spearman" => r3(spearman(φ[:, j], t12off))),
                          "curve" => band(F)))
    end
    pars = Tuple{String,Matrix{Float64}}[("T½ complex", draws(ch, @varname(t12c))),
                                         ("T½ dissociation", draws(ch, @varname(t12off))), ("τ", draws(ch, @varname(τ)))]
    append!(pars, [("T½ free, group $g", draws(ch, @varname(t12f[g]))) for g in 1:nkf])
    append!(pars, [("φ " * string(ix.cells[j]), draws(ch, @varname(φ[j]))) for j in 1:nc])
    append!(pars, [("σ " * string(ix.cells[j]), draws(ch, @varname(σ[j]))) for j in 1:nc])
    out = Dict("label" => label, "series" => ids, "n_lanes" => length(rows), "n_blots" => B, "target_accept" => ta,
               "prior_dissociation" => pd.text, "cells" => cells, "kf_by" => string(kf_by), "koff_by" => string(koff_by),
               "seed" => used_seed, "sampling_note" => note,
               "t12_free" => t12_block(t12f[:, 1]), "t12_complex" => t12_block(t12c),
               "t12_free_by_group" => [summ(t12f[:, g]) for g in 1:nkf],
               "t12_dissociation" => merge(summ(t12off), Dict("density_ln" => kde(log.(t12off), GRID_LN_OFF),
                                                              "p_lt_10h" => r3(mean(t12off .< 10)), "p_lt_t12c" => r3(mean(t12off .< t12c)))),
               "tau" => summ(τ), "diagnostics" => diagnostics(ch, pars))
    out, φ, ll
end

prior_off_block(pd; n=40_000, rng=Xoshiro(2300)) = (x = rand(rng, LogNormal(log(pd.med), pd.sd), n);
    merge(summ(x), Dict("text" => pd.text, "median_h" => pd.med, "sd_ln" => pd.sd, "density_ln" => kde(log.(x), GRID_LN_OFF),
                        "p_lt_10h" => r3(mean(x .< 10)))))

function report_d(k, r, t0)
    println(k, ": φ ", join([string(c["series"], " ", c["condition"], " ", c["phi"]["median"], " [", c["phi"]["lo"], ", ", c["phi"]["hi"],
                                    "] P>½ ", c["phi"]["p_gt_half"], " r ", c["cor_logit_phi_ln_t12off"]["spearman"]) for c in r["cells"]], "; "),
            "  T½ off ", r["t12_dissociation"]["median"], " [", r["t12_dissociation"]["lo"], ", ", r["t12_dissociation"]["hi"], "]",
            "  T½ free ", r["t12_free"]["median"], "  R̂ ", r["diagnostics"]["max_rhat"], " ESS ", r["diagnostics"]["min_ess"],
            " div ", r["diagnostics"]["divergences"], " ta ", r["target_accept"], "  ", round(time() - t0; digits=1), " s")
    flush(stdout)
end

# ---------------------------------------------------------------------------------------------------------------
# runs
# ---------------------------------------------------------------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    t0 = time()
    rows1 = vcat(lane_table([MAIN]), pilot_table())
    rows2 = vcat(lane_table([MAIN, SECOND]), pilot_table())
    if "grid" in ARGS
        grid = Dict[]
        for (j, m) in enumerate(GRID_MEDIANS)
            pd = (med=m, sd=1.0, text="T½,off ~ LogNormal(ln $m h, 1)")
            r, φ, _ = fit_dissoc([MAIN, SECOND], 2320 + j; rows=rows2, pd=pd, label="grid, prior median $m h")
            push!(grid, Dict("prior_median_h" => m, "prior_sd_ln" => 1.0,
                             "phi" => [Dict("series" => c["series"], "condition" => c["condition"],
                                            (k => c["phi"][k] for k in ("median", "lo", "hi", "lower_95", "p_gt_half"))...) for c in r["cells"]],
                             "t12_dissociation" => Dict(k => r["t12_dissociation"][k] for k in ("median", "lo", "hi")),
                             "diagnostics" => Dict(k => r["diagnostics"][k] for k in ("max_rhat", "min_ess", "divergences")),
                             "target_accept" => r["target_accept"]))
            report_d("grid $m h", r, t0)
        end
        save("dissoc_grid.json", Dict("generated_by" => "outlook/model/twopool_dissoc.jl grid", "software" => software(),
                                      "note" => "both lines, all CHX chases; T½,off ~ LogNormal(ln m, 1) for each prior median m; other priors as in twopool.jl",
                                      "grid" => grid, "runtime_s" => round(time() - t0; digits=1)))
    else
        res = Dict{String,Any}("generated_by" => "outlook/model/twopool_dissoc.jl", "software" => software(),
                               "model" => "f(t) = φ e^(-k_f t) + (1 - φ) e^(-λ t) [1 + k_off (1 - e^(-(k_f - λ) t)) / (k_f - λ)], λ = k_c + k_off; rebinding neglected",
                               "grid" => Dict("ln_t12_off_h" => sig.(GRID_LN_OFF), "phi" => GRID_PHI, "t_h" => GRID_T),
                               "prior" => Dict("a" => prior_off_block(PRIOR_OFF_A), "b" => prior_off_block(PRIOR_OFF_B; rng=Xoshiro(2301))))
        # both lines (as the forest plot of the static model)
        for (key, pd, seed) in (("a", PRIOR_OFF_A, 2301), ("b", PRIOR_OFF_B, 2302))
            r, _, _ = fit_dissoc([MAIN, SECOND], seed; rows=rows2, pd=pd, label="dissociation, both lines, prior ($key)")
            res["two_lines_" * key] = r
            report_d("two lines ($key)", r, t0)
        end
        r, _, _ = fit_dissoc([MAIN, SECOND], 2305; rows=rows2, pd=PRIOR_OFF_B, kf_by=:cell, extra_seeds=0, note=RIDGE_NOTE,
                             label="dissociation, both lines, prior (b), k_f per line and condition")
        res["two_lines_b_kf_cell"] = r
        report_d("two lines (b), k_f per line and condition", r, t0)
        r, _, _ = fit_dissoc([MAIN, SECOND], 2306; rows=rows2, pd=PRIOR_OFF_B, koff_by=:endog, extra_seeds=0, note=RIDGE_NOTE,
                             label="dissociation at endogenous HTT only (rebinding at excess HTT), both lines, prior (b)")
        res["two_lines_c"] = r
        report_d("two lines (c) dissociation at endogenous HTT only", r, t0)
        # model comparison on B1.21HAP40 (where the one-pool model exists): one pool, static two pools, dissociation (a), (b)
        _, ch1 = fit_log([MAIN], 2121; rows=rows1, hier=true, ta=0.999)
        ll1, _ = onepool_parts(ch1, rows1)
        _, _, ll2, _ = fit_twopool([MAIN], 2201; rows=rows1, label="static two pools (as twopool.jl main)")
        lla = Dict{String,Matrix{Float64}}()
        for (key, pd, seed, kb) in (("a", PRIOR_OFF_A, 2303, :shared), ("b", PRIOR_OFF_B, 2304, :shared), ("c", PRIOR_OFF_B, 2307, :endog))
            r, _, ll = fit_dissoc([MAIN], seed; rows=rows1, pd=pd, koff_by=kb, extra_seeds=kb == :endog ? 0 : 2,
                                  note=kb == :endog ? RIDGE_NOTE : "", label="dissociation, B1.21HAP40, variant ($key)")
            res["main_" * key] = r
            lla[key] = ll
            report_d("B1.21HAP40 ($key)", r, t0)
        end
        e = Dict("onepool" => psis_loo(ll1), "twopool" => psis_loo(ll2), "dissoc_a" => psis_loo(lla["a"]), "dissoc_b" => psis_loo(lla["b"]),
                 "dissoc_c" => psis_loo(lla["c"]))
        res["loo"] = Dict("models" => Dict(k => loo_block(v...) for (k, v) in e),
                          "minus_twopool" => Dict(k => compare(e[k][1], e["twopool"][1]) for k in ("onepool", "dissoc_a", "dissoc_b", "dissoc_c")),
                          "note" => "PSIS-LOO over the 79 lanes of B1.21HAP40; difference to the static two-pool model (positive: better)")
        println("LOO vs static two pools: ", res["loo"]["minus_twopool"])
        flush(stdout)
        res["runtime_s"] = round(time() - t0; digits=1)
        save("dissoc_results.json", res)
    end
end
