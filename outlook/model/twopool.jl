# From half-lives to mechanism: is there a pool of free (apo-)HAP40?
#
#   julia --project=. -t 4 twopool.jl           (run inside outlook/model; Julia 1.13, Turing 0.48)
#
# Reads  ../data/hap40_chx_lanes.json, ../data/hap40_chx_pilots.json, ../data/hap40_puro.json
# Writes ../data/twopool_results.json          (summaries, densities, curves, model comparison; read by outlook/plots.typ)
#
# Static two-pool model (no dissociation during the chase, as the HTT-HAP40 complex is very stable):
#   f(t) = phi_c exp(-k_f t) + (1 - phi_c) exp(-k_c t)
#   phi_c  share of free HAP40 at t = 0 in condition c (endogenous / overexpressed HTT), Beta(1, 1)
#   k_f    decay rate of free HAP40, shared by conditions and lines; T1/2,free ~ LogNormal(ln 1 h, 1.5), truncated below T1/2,complex
#   k_c    decay rate of the HTT-HAP40 complex (= HTT turnover), shared; T1/2,complex ~ LogNormal(ln 80 h, 0.6):
#          pulse-chase of endogenous HTT in HEK293 cells, 65 +- 5 h and 73 +- 4 h (controls) and 103 +- 18 h with HAP40
#          overexpressed (Xu et al. 2022, PLoS Genet 18:e1010302, doi:10.1371/journal.pgen.1010302); the prior covers
#          about 25-260 h (95 %), i.e. a factor of about 3 around the reported values for other cells and methods
# Observation model as in halflife.jl: ln y = alpha_blot + ln f(t) + eps, eps ~ N(0, sigma_c), free start level per blot
# (experiment x condition), between-blot variation of ln k_f (SD tau ~ HalfNormal(0.5)).
# Variant `re_phi`: the share phi varies between blots instead (logit phi_blot = logit phi_c + tau z).
# Variants `kf_by = :line / :cell`: free HAP40 decays at its own rate per line, or per line and condition (identifying
# assumption of the main model: one k_f for both lines and conditions).
# Both lines: own phi per line and condition (B1.21HAP40: HAP40 overexpressed; B1.21: endogenous HAP40), shared k_f, k_c.
# Puromycin (B1.21, section `puromycin`): cycloheximide is taken as a complete translation block (controls of the author);
# under puromycin a share s ~ Beta(1, 1) of synthesis remains, each pool relaxes to s times its start value,
# f_puro(t) = s + (1 - s) f(t), with phi, k_f, k_c shared with the cycloheximide lanes (an approximation).
# NUTS with target acceptance 0.95, raised to 0.99 (0.999) where divergent transitions occur.
# Compared with the one-pool model of halflife.jl (section with_pilots.experiments; same data, same draws) by
# posterior-predictive curves and PSIS-LOO (implemented below, Vehtari et al. 2017/2024; no extra package).

include("halflife.jl")   # data tables, the one-pool model (fit_log, pilot_table) and helpers; its runs do not start

const LN2 = log(2)
const PURO = load("hap40_puro.json")

"""Puromycin lanes of B1.21 as rows of `lane_table` (experiment ids PURO-...)."""
puro_table(line) = [(line=line, cond=c["id"] == "uninduced" ? 1 : 2, exp=String(p["exp"]), t=Float64(p["t"]), f=Float64(p["f"]))
                    for c in PURO["conditions"] for p in c["lanes"]]
logaddexp2(a, b) = max(a, b) + log1p(exp(-abs(a - b)))
logsumexp(v) = (m = maximum(v); m + log(sum(exp.(v .- m))))
logit(p) = log(p / (1 - p))
logistic(x) = 1 / (1 + exp(-x))

# ---------------------------------------------------------------------------------------------------------------
# model
# ---------------------------------------------------------------------------------------------------------------
@model function twopool(t, ly, blk, cell, blk_cell, n_cell, pr, re_phi, blk_puro=falses(length(blk_cell)), sig_cell=cell,
                         n_sig=n_cell, kfg=ones(Int, length(blk_cell)), n_kf=1)
    B = length(blk_cell)
    t12c ~ LogNormal(log(pr.c_med), pr.c_sd)                           # half-life of the complex [h] (HTT literature)
    t12f ~ filldist(truncated(LogNormal(log(pr.f_med), pr.f_sd); upper=t12c), n_kf)   # half-life of free HAP40 [h] per group
    φ ~ filldist(Beta(1, 1), n_cell)                                    # share of free HAP40 at t = 0, per line and condition
    σ ~ filldist(truncated(Normal(0, 1); lower=0), n_sig)               # residual SD (log scale) per line and condition
    τ ~ truncated(Normal(0, pr.τ_scale); lower=0)                       # between-blot SD (ln k_f, or logit φ in re_phi)
    z ~ filldist(Normal(), B)
    α ~ filldist(Normal(0, 10), B)                                      # start level of every blot
    if any(blk_puro)
        s ~ Beta(1, 1)                  # remaining translation under puromycin (cycloheximide: complete block, s = 0)
        sv = s
    else
        sv = 0.0
    end
    kc = LN2 / t12c
    if re_phi
        kf = LN2 ./ t12f[kfg]
        φb = logistic.(logit.(φ[blk_cell]) .+ τ .* z)
    else
        kf = (LN2 ./ t12f[kfg]) .* exp.(τ .* z)
        φb = φ[blk_cell]
    end
    # each pool relaxes to s times its start value: f_puro(t) = s + (1 - s) f(t)
    lf(i) = logaddexp2(log(φb[blk[i]]) - kf[blk[i]] * t[i], log1p(-φb[blk[i]]) - kc * t[i])
    μ = [α[blk[i]] + (blk_puro[blk[i]] ? logaddexp2(log(sv), log1p(-sv) + lf(i)) : lf(i)) for i in eachindex(t)]
    ly ~ MvNormal(μ, Diagonal(σ[sig_cell] .^ 2))
end

# T½,free: wide and not tuned to these data (unassembled complex subunits are degraded within hours, McShane et al. 2016);
# the earlier, narrower prior (median 0.5 h, close to the one-pool estimate of the same data) is kept as a sensitivity run
const PRIOR_TP = (c_med=80.0, c_sd=0.6, f_med=1.0, f_sd=1.5, τ_scale=0.5)
const PRIOR_TP_NARROW_F = merge(PRIOR_TP, (f_med=0.5, f_sd=1.0))
const PRIOR_SOURCE = "T½,complex ~ LogNormal(ln 80 h, 0.6): HTT pulse-chase in HEK293 cells, 65 ± 5 h and 73 ± 4 h (controls), " *
                     "103 ± 18 h with HAP40 overexpressed, extrapolated (Xu et al. 2022, PLoS Genet 18:e1010302, doi:10.1371/journal.pgen.1010302); " *
                     "T½,free ~ LogNormal(ln 1 h, 1.5), truncated below T½,complex (95 % about 3 min to 19 h; unassembled subunits of " *
                     "complexes are degraded within hours: McShane et al. 2016, Cell 167:803, doi:10.1016/j.cell.2016.09.015); " *
                     "φ ~ Beta(1, 1); σ ~ HalfNormal(1); τ ~ HalfNormal(0.5); α ~ N(0, 10)"

const GRID_T = collect(0.0:0.05:8.0)                    # time after CHX [h] for the curves
const GRID_PHI = collect(0.0025:0.005:0.9975)           # share of free HAP40
const T_DATA_MAX = 3.0                                  # last time point with data

"""Index tables shared by both models (built exactly as in fit_log)."""
function index_tables(rows)
    cells = sort(unique((r.line, r.cond) for r in rows))
    blocks = sort(unique((r.line, r.cond, r.exp) for r in rows))
    (cells=cells, blocks=blocks,
     cell=[findfirst(==((r.line, r.cond)), cells) for r in rows],
     blk=[findfirst(==((r.line, r.cond, r.exp)), blocks) for r in rows],
     blk_cell=[findfirst(==((b[1], b[2])), cells) for b in blocks])
end

col(ch, vn) = vec(draws(ch, vn))

"""Density of a share in (0, 1): kernel density of logit(draws), transformed back (no leakage beyond 0 and 1)."""
share_density(x) = kde(logit.(clamp.(x, 1e-9, 1 - 1e-9)), logit.(GRID_PHI)) ./ (GRID_PHI .* (1 .- GRID_PHI))

"""Median and 95 % band of curves (draw x time)."""
band(F) = Dict("median" => sig.(vec(mapslices(median, F; dims=1))),
               "lo" => sig.(vec(mapslices(x -> quantile(x, 0.025), F; dims=1))),
               "hi" => sig.(vec(mapslices(x -> quantile(x, 0.975), F; dims=1))))

"""Mean normalized signal of every experiment at its last time point, per line and condition (a rough, model-free
check of the minimum share of free HAP40: without dissociation, f(t) >= (1 - phi) exp(-k_c t), i.e. phi >~ 1 - f)."""
function remaining_last(rows, l, c)
    out = Dict[]
    for e in sort(unique(r.exp for r in rows if (r.line, r.cond) == (l, c)))
        rs = [r for r in rows if (r.line, r.cond, r.exp) == (l, c, e)]
        tl = maximum(r.t for r in rs)
        push!(out, Dict("exp" => e, "t" => tl, "mean_f" => sig(mean(r.f for r in rs if r.t == tl))))
    end
    out
end

"""NUTS with target acceptance 0.95; raised to 0.99 and 0.999 while divergent transitions occur."""
function run_until_no_divergence(m, seed)
    local ch, ta
    for outer ta in (0.95, 0.99, 0.999)
        ch = run_nuts(m, seed; target_accept=ta)
        sum(Matrix(parent(ch[:numerical_error]))) == 0 && break
    end
    ch, ta
end

ispuro(e) = startswith(e, "PURO")

"""Static two-pool fit. `kf_by`: :shared (one k_f for all lines and conditions), :line (one per line) or :cell (one per
line and condition). Puromycin lanes (experiment ids PURO-...) share φ and k_f with the cycloheximide lanes."""
function fit_twopool(ids, seed; rows, pr=PRIOR_TP, re_phi=false, kf_by=:shared, label="")
    ix = index_tables(rows)
    nc, B = length(ix.cells), length(ix.blocks)
    t, ly = [r.t for r in rows], log.([r.f for r in rows])
    blk_puro = [ispuro(b[3]) for b in ix.blocks]
    has_puro = any(blk_puro)
    sig_cells = sort(unique((r.line, r.cond, ispuro(r.exp)) for r in rows))   # = cells when there are no puromycin lanes
    sig_cell = [findfirst(==((r.line, r.cond, ispuro(r.exp))), sig_cells) for r in rows]
    kf_groups = kf_by == :shared ? [:all] : kf_by == :line ? sort(unique(first.(ix.cells))) : ix.cells
    kfg = [kf_by == :shared ? 1 : findfirst(==(kf_by == :line ? b[1] : (b[1], b[2])), kf_groups) for b in ix.blocks]
    nkf = length(kf_groups)
    m = twopool(t, ly, ix.blk, ix.cell, ix.blk_cell, nc, pr, re_phi, blk_puro, sig_cell, length(sig_cells), kfg, nkf)
    ch, ta = run_until_no_divergence(m, seed)
    φ = reduce(hcat, [col(ch, @varname(φ[j])) for j in 1:nc])
    σ = reduce(hcat, [col(ch, @varname(σ[j])) for j in 1:length(sig_cells)])
    sp = has_puro ? col(ch, @varname(s)) : zeros(length(φ[:, 1]))
    z = reduce(hcat, [col(ch, @varname(z[b])) for b in 1:B])
    α = reduce(hcat, [col(ch, @varname(α[b])) for b in 1:B])
    t12f = reduce(hcat, [col(ch, @varname(t12f[g])) for g in 1:nkf])       # draw x k_f group
    t12c, τ = col(ch, @varname(t12c)), col(ch, @varname(τ))
    kf0, kc = LN2 ./ t12f, LN2 ./ t12c
    S = length(t12c)
    # pointwise log-likelihood (draw x lane) for PSIS-LOO
    ll = Matrix{Float64}(undef, S, length(t))
    for (i, r) in enumerate(rows)
        b, c = ix.blk[i], ix.cell[i]
        φb = re_phi ? logistic.(logit.(φ[:, ix.blk_cell[b]]) .+ τ .* z[:, b]) : φ[:, c]
        kf = re_phi ? kf0[:, kfg[b]] : kf0[:, kfg[b]] .* exp.(τ .* z[:, b])
        lf = logaddexp2.(log.(φb) .- kf .* r.t, log1p.(-φb) .- kc .* r.t)
        μ = α[:, b] .+ (blk_puro[b] ? logaddexp2.(log.(sp), log1p.(-sp) .+ lf) : lf)
        ll[:, i] = logpdf.(Normal.(μ, σ[:, sig_cell[i]]), ly[i])
    end
    cells = Dict[]
    for (j, (l, c)) in enumerate(ix.cells)
        g = kfg[findfirst(==(j), ix.blk_cell)]
        F = [φ[s, j] * exp(-kf0[s, g] * tt) + (1 - φ[s, j]) * exp(-kc[s] * tt) for s in 1:S, tt in GRID_T]   # typical blot (z = 0)
        push!(cells, Dict("series" => ids[l], "condition" => c == 1 ? "uninduced" : "induced",
                          "phi" => merge(summ(φ[:, j]), Dict("density" => share_density(φ[:, j]),
                                                             "lower_95" => sig(quantile(φ[:, j], 0.05)), "p_gt_half" => r3(mean(φ[:, j] .> 0.5)))),
                          "remaining_last" => remaining_last([r for r in rows if !ispuro(r.exp)], l, c),
                          "sigma" => summ(σ[:, findfirst(==((l, c, false)), sig_cells)]), "curve" => band(F)))
        if has_puro && any(r -> (r.line, r.cond) == (l, c) && ispuro(r.exp), rows)
            cells[end]["puro_curve"] = band(sp .+ (1 .- sp) .* F)
            cells[end]["sigma_puro"] = summ(σ[:, findfirst(==((l, c, true)), sig_cells)])
        end
    end
    pars = Tuple{String,Matrix{Float64}}[("T½ complex", draws(ch, @varname(t12c))), ("τ", draws(ch, @varname(τ)))]
    append!(pars, [("T½ free " * string(kf_groups[g]), draws(ch, @varname(t12f[g]))) for g in 1:nkf])
    append!(pars, [("φ " * string(ix.cells[j]), draws(ch, @varname(φ[j]))) for j in 1:nc])
    append!(pars, [("σ " * string(sig_cells[j]), draws(ch, @varname(σ[j]))) for j in 1:length(sig_cells)])
    has_puro && push!(pars, ("s (puromycin)", draws(ch, @varname(s))))
    out = Dict("label" => label, "series" => ids, "n_lanes" => length(rows), "n_blots" => B,
               "random_effect" => re_phi ? "logit φ per blot" : "ln k_f per blot", "target_accept" => ta, "kf_by" => string(kf_by),
               "priors" => Dict(string(k) => v for (k, v) in pairs(pr)), "cells" => cells,
               "t12_free" => t12_block(t12f[:, 1]), "t12_complex" => t12_block(t12c), "tau" => summ(τ),
               "t12_free_by_group" => [Dict("group" => string(kf_groups[g]), (k => v for (k, v) in summ(t12f[:, g]))...) for g in 1:nkf],
               "diagnostics" => diagnostics(ch, pars))
    if has_puro
        out["s_puromycin"] = merge(summ(sp), Dict("density" => share_density(sp), "p_lt_0_05" => r3(mean(sp .< 0.05)),
                                                  "p_lt_0_1" => r3(mean(sp .< 0.1))))
    end
    out, φ, ll, ix
end

"""The one-pool model of halflife.jl on the same lanes: pointwise log-likelihood and curves of a typical blot."""
function onepool_parts(ch, rows)
    ix = index_tables(rows)
    B = length(ix.blocks)
    a, δ = col(ch, @varname(a[1])), col(ch, @varname(δ[1]))
    τ = reduce(hcat, [col(ch, @varname(τ[c])) for c in 1:2])
    σ = reduce(hcat, [col(ch, @varname(σ[j])) for j in 1:length(ix.cells)])
    z = reduce(hcat, [col(ch, @varname(z[b])) for b in 1:B])
    α = reduce(hcat, [col(ch, @varname(α[b])) for b in 1:B])
    k0 = (a, a .- δ)                                    # ln k per condition (line 1 only)
    ll = Matrix{Float64}(undef, length(a), length(rows))
    for (i, r) in enumerate(rows)
        b, c = ix.blk[i], ix.cell[i]
        k = exp.(k0[r.cond]) .+ τ[:, r.cond] .* z[:, b]
        ll[:, i] = logpdf.(Normal.(α[:, b] .- k .* r.t, σ[:, c]), log(r.f))
    end
    curves = [band([exp(-exp(k0[c][s]) * tt) for s in eachindex(a), tt in GRID_T]) for c in 1:2]
    ll, curves
end

# ---------------------------------------------------------------------------------------------------------------
# PSIS-LOO (Vehtari, Gelman & Gabry 2017, Stat Comput 27:1413; Vehtari et al. 2024, JMLR 25:1), as in the R package loo
# ---------------------------------------------------------------------------------------------------------------
"""Generalized Pareto fit of exceedances x (sorted ascending) after Zhang & Stephens (2009), with loo's prior on k."""
function gpdfit(x)
    N = length(x)
    M = 30 + floor(Int, sqrt(N))
    xstar = x[max(1, floor(Int, N / 4 + 0.5))]
    θ = [1 / x[N] + (1 - sqrt(M / (j - 0.5))) / 3 / xstar for j in 1:M]
    lθ = [(k = mean(log1p.(-a .* x)); N * (log(-a / k) - k - 1)) for a in θ]
    w = exp.(lθ .- logsumexp(lθ))
    θhat = sum(θ .* w)
    k = mean(log1p.(-θhat .* x))
    σ = -k / θhat
    (N * k + 10 * 0.5) / (N + 10), σ
end
qgpd(p, k, σ) = σ * expm1(-k * log1p(-p)) / k

"""Pointwise PSIS-LOO elpd and Pareto k of a draw x observation log-likelihood matrix."""
function psis_loo(ll)
    S, N = size(ll)
    M = ceil(Int, min(0.2S, 3sqrt(S)))
    elpd, khat = zeros(N), zeros(N)
    for i in 1:N
        lw = -ll[:, i]
        lw .-= maximum(lw)
        ord = sortperm(lw)
        cutoff = lw[ord[S-M]]
        tail = ord[S-M+1:S]
        k, σ = gpdfit(exp.(lw[tail]) .- exp(cutoff))
        if isfinite(k)
            lw[tail] = log.(qgpd.(((1:M) .- 0.5) ./ M, k, σ) .+ exp(cutoff))
        end
        lw .= min.(lw, 0.0)
        elpd[i] = logsumexp(lw .+ ll[:, i]) - logsumexp(lw)
        khat[i] = k
    end
    elpd, khat
end

"""WAIC, as a cross-check of PSIS-LOO."""
waic_pointwise(ll) = [logsumexp(ll[:, i]) - log(size(ll, 1)) - var(ll[:, i]) for i in axes(ll, 2)]

loo_block(elpd, khat) = Dict("elpd_loo" => sig(sum(elpd)), "se" => sig(sqrt(length(elpd) * var(elpd))),
                             "max_pareto_k" => r3(maximum(khat)), "n_k_gt_0_7" => count(>(0.7), khat))

function compare(e1, e2)   # elpd difference e1 - e2 and its standard error
    d = e1 .- e2
    Dict("elpd_diff" => sig(sum(d)), "se" => sig(sqrt(length(d) * var(d))))
end

# ---------------------------------------------------------------------------------------------------------------
# runs
# ---------------------------------------------------------------------------------------------------------------
if abspath(PROGRAM_FILE) == @__FILE__
    t0 = time()
    rows = vcat(lane_table([MAIN]), pilot_table())
    res = Dict{String,Any}("generated_by" => "outlook/model/twopool.jl", "software" => software(), "prior_source" => PRIOR_SOURCE,
                           "grid" => Dict("ln_t12_h" => sig.(GRID_LN_T12), "phi" => GRID_PHI, "t_h" => GRID_T),
                           "t_data_max" => T_DATA_MAX,
                           "sec_note" => "SEC (unpublished, information of the author): free HAP40 detectable in B1.21HAP40 + doxycycline " *
                                         "(HAP40 overexpressed, HTT induced), i.e. phi > 0 there; at endogenous levels SEC detects neither " *
                                         "complex nor free HAP40 and says nothing about phi.")
    function report(k, r)
        println(k, ": φ ", join([string(c["series"], " ", c["condition"], " ", c["phi"]["median"], " [", c["phi"]["lo"], ", ",
                                        c["phi"]["hi"], "] ≥", c["phi"]["lower_95"]) for c in r["cells"]], "; "),
                "  T½ free ", r["t12_free"]["median"], " [", r["t12_free"]["lo"], ", ", r["t12_free"]["hi"], "] complex ",
                r["t12_complex"]["median"], "  τ ", r["tau"]["median"], "  R̂ ", r["diagnostics"]["max_rhat"], " ESS ",
                r["diagnostics"]["min_ess"], " div ", r["diagnostics"]["divergences"], " ta ", r["target_accept"], "  ",
                round(time() - t0; digits=1), " s")
        flush(stdout)
    end

    # prior draws of the two half-lives (for prior vs. posterior)
    let rng = Xoshiro(2200), n = 40_000
        tc = rand(rng, LogNormal(log(PRIOR_TP.c_med), PRIOR_TP.c_sd), n)
        tf = [rand(rng, truncated(LogNormal(log(PRIOR_TP.f_med), PRIOR_TP.f_sd); upper=c)) for c in tc]
        res["prior"] = Dict("t12_free" => t12_block(tf), "t12_complex" => t12_block(tc))
    end

    # main model: B1.21HAP40, all four experiments, random effect on ln k_f
    main, φ, ll2, _ = fit_twopool([MAIN], 2201; rows=rows, label="two pools, B1.21HAP40, all four experiments")
    pe, po = φ[:, 1], φ[:, 2]
    main["phi_contrast"] = Dict("p_endog_gt_overexpr" => r3(mean(pe .> po)), "difference" => summ(pe .- po),
                                "ratio" => summ(pe ./ po))
    res["main"] = main
    report("main", main)

    # the one-pool model of halflife.jl on the same lanes (same seed and settings as with_pilots.experiments)
    _, ch1 = fit_log([MAIN], 2121; rows=rows, hier=true, ta=0.999)
    ll1, curves1 = onepool_parts(ch1, rows)
    e1, k1 = psis_loo(ll1)
    e2, k2 = psis_loo(ll2)
    res["onepool"] = Dict("note" => "hierarchical one-pool model of halflife.jl (section with_pilots.experiments, identical draws)",
                          "curves" => [Dict("condition" => c == 1 ? "uninduced" : "induced", "curve" => curves1[c]) for c in 1:2])
    res["loo"] = Dict("onepool" => loo_block(e1, k1), "twopool" => loo_block(e2, k2),
                      "twopool_minus_onepool" => compare(e2, e1),
                      "waic_twopool_minus_onepool" => compare(waic_pointwise(ll2), waic_pointwise(ll1)),
                      "note" => "PSIS-LOO over lanes (implemented in twopool.jl after the R package loo); positive difference favours the two-pool model")
    println("LOO: two-pool - one-pool = ", res["loo"]["twopool_minus_onepool"], "; max k ", res["loo"]["twopool"]["max_pareto_k"],
            " / ", res["loo"]["onepool"]["max_pareto_k"], "; WAIC diff ", res["loo"]["waic_twopool_minus_onepool"])
    flush(stdout)

    # variant: the share of free HAP40 varies between blots (induction, HTT/HAP40 ratio) instead of k_f
    vphi, φv, llv, _ = fit_twopool([MAIN], 2205; rows=rows, re_phi=true, label="two pools, φ varies between blots")
    vphi["phi_contrast"] = Dict("p_endog_gt_overexpr" => r3(mean(φv[:, 1] .> φv[:, 2])), "difference" => summ(φv[:, 1] .- φv[:, 2]))
    ev, kv = psis_loo(llv)
    vphi["loo"] = loo_block(ev, kv)
    vphi["loo_minus_main"] = compare(ev, e2)
    res["variant_re_phi"] = vphi
    report("variant φ per blot", vphi)

    # variant: free HAP40 decays at its own rate in each condition (k_f no longer shared)
    vkf, φk, llk, _ = fit_twopool([MAIN], 2207; rows=rows, kf_by=:cell, label="two pools, k_f per condition")
    vkf["phi_contrast"] = Dict("p_endog_gt_overexpr" => r3(mean(φk[:, 1] .> φk[:, 2])))
    ek, kk = psis_loo(llk)
    vkf["loo"] = loo_block(ek, kk)
    vkf["loo_minus_main"] = compare(ek, e2)
    res["variant_kf_cell"] = vkf
    report("variant k_f per condition", vkf)

    # sensitivity: prior on the complex half-life halved and doubled; the earlier, narrower prior on the free half-life
    sens = Dict[]
    variants = (("half", "T½,complex prior median 40 h", merge(PRIOR_TP, (c_med=PRIOR_TP.c_med / 2,))),
                ("double", "T½,complex prior median 160 h", merge(PRIOR_TP, (c_med=PRIOR_TP.c_med * 2,))),
                ("free_narrow", "T½,free ~ LogNormal(ln 0.5 h, 1) (close to the one-pool estimate)", PRIOR_TP_NARROW_F))
    for (j, (key, text, pr)) in enumerate(variants)
        r, φs, _, _ = fit_twopool([MAIN], 2201 + j; rows=rows, pr=pr, label=text)
        push!(sens, Dict("key" => key, "prior" => text, "c_med" => pr.c_med,
                         "phi" => [Dict(k => c["phi"][k] for k in ("median", "lo", "hi", "lower_95")) for c in r["cells"]],
                         "p_endog_gt_overexpr" => r3(mean(φs[:, 1] .> φs[:, 2])),
                         "t12_free" => Dict(k => r["t12_free"][k] for k in ("median", "lo", "hi")),
                         "t12_complex" => Dict(k => r["t12_complex"][k] for k in ("median", "lo", "hi")),
                         "diagnostics" => Dict(k => r["diagnostics"][k] for k in ("max_rhat", "min_ess", "divergences"))))
        report("sens $key", r)
    end
    res["sensitivity"] = sens

    # both cell lines: own shares per line, shared rates
    rows2 = vcat(lane_table([MAIN, SECOND]), pilot_table())
    two, φ2, _, _ = fit_twopool([MAIN, SECOND], 2204; rows=rows2, label="two pools, both lines (own φ, shared k_f and k_c)")
    two["phi_contrast"] = Dict("p_endog_main_gt_second" => r3(mean(φ2[:, 1] .> φ2[:, 3])),
                               "p_endog_gt_overexpr_main" => r3(mean(φ2[:, 1] .> φ2[:, 2])),
                               "p_endog_gt_overexpr_second" => r3(mean(φ2[:, 3] .> φ2[:, 4])))
    res["two_lines"] = two
    report("two lines", two)
    for (key, by, seed) in (("two_lines_kf_line", :line, 2208), ("two_lines_kf_cell", :cell, 2209))
        r, _, _, _ = fit_twopool([MAIN, SECOND], seed; rows=rows2, kf_by=by,
                                 label="two pools, both lines, k_f per " * (by == :line ? "line" : "line and condition"))
        res[key] = r
        report(key, r)
    end

    # puromycin chases of B1.21 added: remaining translation s ~ Beta(1, 1); φ, k_f, k_c shared with the cycloheximide lanes
    rows3 = vcat(rows2, puro_table(2))
    wp, φ3, _, _ = fit_twopool([MAIN, SECOND], 2206; rows=rows3,
                               label="two pools, both lines, with the puromycin chases of B1.21 (remaining translation s)")
    wp["phi_contrast"] = Dict("p_endog_gt_overexpr_second" => r3(mean(φ3[:, 3] .> φ3[:, 4])))
    compact(r) = Dict("phi" => [Dict("series" => c["series"], "condition" => c["condition"],
                                     (k => c["phi"][k] for k in ("median", "lo", "hi", "lower_95"))...) for c in r["cells"]],
                      "t12_free" => Dict(k => r["t12_free"][k] for k in ("median", "lo", "hi")),
                      "t12_complex" => Dict(k => r["t12_complex"][k] for k in ("median", "lo", "hi")),
                      "diagnostics" => Dict(k => r["diagnostics"][k] for k in ("max_rhat", "min_ess", "divergences")))
    res["puromycin"] = Dict("without_puromycin" => merge(compact(two), Dict("see" => "two_lines", "n_lanes" => two["n_lanes"])),
                            "with_puromycin" => wp,
                            "assumption" => "cycloheximide blocks translation completely (controls of the author); under puromycin " *
                                            "a share s of synthesis remains and each pool relaxes to s times its start value: " *
                                            "f(t) = φ[s + (1 - s) exp(-k_f t)] + (1 - φ)[s + (1 - s) exp(-k_c t)]; φ, k_f, k_c shared " *
                                            "with the cycloheximide lanes of B1.21; own residual SD for the puromycin lanes")
    report("with puromycin", wp)
    println("s (puromycin) ", wp["s_puromycin"]["median"], " [", wp["s_puromycin"]["lo"], ", ", wp["s_puromycin"]["hi"], "] P(s<0.05) ",
            wp["s_puromycin"]["p_lt_0_05"])
    flush(stdout)

    res["runtime_s"] = round(time() - t0; digits=1)
    save("twopool_results.json", res)
end
