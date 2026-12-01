# Half-life of HAP40 with HTT at its endogenous level or overexpressed (cycloheximide chase, 0 h and 2 h).
#
#   julia --project=. -t 4 halflife.jl          (run inside outlook/model; Julia 1.13, Turing 0.48)
#
# Reads  ../data/hap40_chx_lanes.json, ../data/hap40_chx_pilots.json (section with_pilots only)
# Writes ../data/halflife_results.json         (summaries, convergence, densities on grids; read by outlook/plots.typ)
#
# The quantity of interest is the ratio rho = T1/2(HTT overexpressed) / T1/2(endogenous HTT), with P(rho > 1) and P(rho > 2)
# computed directly from the posterior draws.
#
# Models
#   simple      the model of the slides: every lane is one observation, one half-life per condition, linear scale,
#               literature prior T1/2 ~ LogNormal(2.33, 0.88) [h]                                   (series B1.21HAP40)
#   lanes       decay on the log scale, ln f = alpha_blot - k t + eps; every lane an independent replicate
#   experiments as `lanes`, but the rate varies between experiments (blots): k_blot = k + tau z, z ~ N(0, 1);
#               the experiment, not the lane, is the unit of replication (hierarchical model)
#   pooled      both cell lines (B1.21HAP40, B1.21) in one hierarchical model: one rho, own baseline rate per line,
#               between-experiment SD tau shared by the lines
#   sensitivity the pooled model under seven other priors
#   with_pilots `experiments` and `pooled` again, with the two pilot experiments of B1.21HAP40 added (0 / 3 h and
#               0 / 1 / 1.5 / 2 h; ../data/hap40_chx_pilots.json). The model needs no common time grid: every blot has
#               its own start level and rate. halflife_pilots.jl adds this section to an existing results file without
#               re-running the other models; a full run of this script writes it as well.
# Priors of the log-scale models (as in the original analysis): ln k(endogenous) ~ N(ln 0.5, 1.5), ln rho ~ N(0, 1.5),
# sigma ~ HalfNormal(1) per line and condition, tau ~ HalfNormal(0.5) per condition, start level alpha ~ N(0, 10) (nearly flat).

include("common.jl")

const LANES = load("hap40_chx_lanes.json")
series(id) = only(s for s in LANES["series"] if s["id"] == id)
const MAIN = "b121hap40_chx"   # published series (Huang et al. 2021), used throughout
const SECOND = "b121_chx"      # unpublished series, enters with the pooled model

"""Lanes of the given series: line index, condition (1 = endogenous HTT, 2 = HTT overexpressed), experiment, time, signal."""
function lane_table(ids)
    rows = NamedTuple{(:line, :cond, :exp, :t, :f),Tuple{Int,Int,String,Float64,Float64}}[]
    for (l, id) in enumerate(ids), c in series(id)["conditions"]
        cond = c["id"] == "uninduced" ? 1 : 2
        for p in c["lanes"]
            push!(rows, (line=l, cond=cond, exp=String(p["exp"]), t=Float64(p["t"]), f=Float64(p["f"])))
        end
    end
    rows
end

# ---------------------------------------------------------------------------------------------------------------
# the simple model (code shown on the slide)
# ---------------------------------------------------------------------------------------------------------------
@model function halflife_simple(t, y, cond, t12_prior=LogNormal(2.33, 0.88))
    γ0  ~ filldist(Normal(1, 0.05), 2)          # initial level γ(t = 0) per condition
    t12 ~ filldist(t12_prior, 2)                # half-life [h] per condition (slide: LogNormal(2.33, 0.88))
    σ   ~ filldist(Exponential(0.3), 2)         # residual SD; Julia: scale 0.3 (= mean)
    β = log(1 / 2) ./ t12                       # decay rate [1/h]
    for i in eachindex(y)
        c = cond[i]
        y[i] ~ Normal(γ0[c] * exp(β[c] * t[i]), σ[c])
    end
end

# ---------------------------------------------------------------------------------------------------------------
# the log-scale models: lanes independent (hier = false) or experiment as unit (hier = true), one or two cell lines
# ---------------------------------------------------------------------------------------------------------------
@model function halflife_log(t, ly, blk, cell, blk_cell, cell_line, cell_cond, n_lines, one_ratio, hier, pr)
    B, C = length(blk_cell), length(cell_line)
    a ~ filldist(Normal(pr.a_mu, pr.a_sd), n_lines)                 # ln k at endogenous HTT, per line
    δ ~ filldist(Normal(0, pr.δ_sd), one_ratio ? 1 : n_lines)       # ln rho
    σ ~ filldist(truncated(Normal(0, pr.σ_scale); lower=0), C)      # residual SD per line and condition
    α ~ filldist(Normal(0, 10), B)                                  # start level of every blot and condition
    lnk = [a[cell_line[g]] - (cell_cond[g] == 2 ? δ[one_ratio ? 1 : cell_line[g]] : 0.0) for g in 1:C]
    k = exp.(lnk[blk_cell])
    if hier
        τ ~ filldist(truncated(Normal(0, pr.τ_scale); lower=0), 2)  # between-experiment SD of the rate, per condition
        z ~ filldist(Normal(), B)
        k = k .+ τ[cell_cond[blk_cell]] .* z
    end
    ly ~ MvNormal(α[blk] .- k[blk] .* t, Diagonal(σ[cell] .^ 2))
end

const PRIOR_DEFAULT = (a_mu=log(0.5), a_sd=1.5, δ_sd=1.5, σ_scale=1.0, τ_scale=0.5)

const GRID_LN_T12 = lingrid(log(0.1), log(300.0), 260)   # ln half-life [h]
const GRID_LN_RHO = lingrid(log(0.1), log(300.0), 260)   # ln rho

function rho_block(lnrho)
    merge(summ(exp.(lnrho)), Dict("p_gt_1" => r3(mean(lnrho .> 0)), "p_gt_2" => r3(mean(lnrho .> log(2))),
                                  "p_gt_1_exact" => mean(lnrho .> 0), "density_ln" => kde(lnrho, GRID_LN_RHO)))
end

t12_block(t12) = merge(summ(t12), Dict("density_ln" => kde(log.(t12), GRID_LN_T12)))

function fit_simple(seed; t12_prior=LogNormal(2.33, 0.88), prior_text="T½ ~ LogNormal(2.33, 0.88) [h]")
    rows = lane_table([MAIN])
    ch = run_nuts(halflife_simple([r.t for r in rows], [r.f for r in rows], [r.cond for r in rows], t12_prior), seed)
    t1, t2 = draws(ch, @varname(t12[1])), draws(ch, @varname(t12[2]))
    ρ = t2 ./ t1
    lnρ = vec(log.(ρ))
    P = mean(lnρ .> 0)
    pars = [("T½ endogenous", t1), ("T½ overexpressed", t2), ("γ0 endogenous", draws(ch, @varname(γ0[1]))),
            ("γ0 overexpressed", draws(ch, @varname(γ0[2]))), ("σ endogenous", draws(ch, @varname(σ[1]))),
            ("σ overexpressed", draws(ch, @varname(σ[2]))), ("ρ", ρ)]
    Dict("label" => "simple model: lanes independent, linear scale, literature prior on T½",
         "series" => [MAIN], "n_lanes" => length(rows),
         "priors" => "γ0 ~ N(1, 0.05); $prior_text; σ ~ Exponential(scale 0.3); per condition",
         "t12_endogenous" => t12_block(vec(t1)), "t12_overexpressed" => t12_block(vec(t2)),
         "gamma0_endogenous" => summ(vec(draws(ch, @varname(γ0[1])))), "gamma0_overexpressed" => summ(vec(draws(ch, @varname(γ0[2])))),
         "sigma_endogenous" => summ(vec(draws(ch, @varname(σ[1])))), "sigma_overexpressed" => summ(vec(draws(ch, @varname(σ[2])))),
         "rho" => rho_block(lnρ), "bf_directional" => sig(P / (1 - P)),
         "diagnostics" => diagnostics(ch, pars))
end

function fit_log(ids, seed; rows=lane_table(ids), one_ratio=true, hier=true, pr=PRIOR_DEFAULT, label="",
                 ta=hier ? 0.99 : TARGET_ACCEPT)   # hierarchical fits: smaller steps against divergent transitions (funnel of τ)
    nl = length(ids)
    cells = sort(unique((r.line, r.cond) for r in rows))
    blocks = sort(unique((r.line, r.cond, r.exp) for r in rows))
    cell = [findfirst(==((r.line, r.cond)), cells) for r in rows]
    blk = [findfirst(==((r.line, r.cond, r.exp)), blocks) for r in rows]
    blk_cell = [findfirst(==((b[1], b[2])), cells) for b in blocks]
    m = halflife_log([r.t for r in rows], log.([r.f for r in rows]), blk, cell, blk_cell,
                     first.(cells), last.(cells), nl, one_ratio, hier, pr)
    ch = run_nuts(m, seed; target_accept=ta)
    lines = Dict[]
    pars = Tuple{String,Matrix{Float64}}[]
    for l in 1:nl
        a = draws(ch, @varname(a[l]))
        d = draws(ch, one_ratio ? @varname(δ[1]) : @varname(δ[l]))
        push!(pars, ("ln k endogenous, line $l", a))
        (one_ratio && l > 1) || push!(pars, ("ln ρ" * (one_ratio ? "" : ", line $l"), d))
        push!(lines, Dict("series" => ids[l], "t12_endogenous" => t12_block(vec(log(2) ./ exp.(a))),
                          "t12_overexpressed" => t12_block(vec(log(2) ./ exp.(a .- d))), "rho" => rho_block(vec(d))))
    end
    if hier
        append!(pars, [("τ endogenous", draws(ch, @varname(τ[1]))), ("τ overexpressed", draws(ch, @varname(τ[2])))])
    end
    out = Dict("label" => label, "series" => ids, "n_lanes" => length(rows),
               "n_experiments" => length(unique((r.line, r.exp) for r in rows)),
               "unit_of_replication" => hier ? "experiment (blot)" : "lane",
               "one_ratio" => one_ratio, "target_accept" => ta, "priors" => Dict(string(k) => v for (k, v) in pairs(pr)),
               "lines" => lines, "diagnostics" => diagnostics(ch, pars))
    one_ratio && (out["rho"] = rho_block(vec(draws(ch, @varname(δ[1])))))
    if hier
        out["tau_endogenous"] = summ(vec(draws(ch, @varname(τ[1]))))
        out["tau_overexpressed"] = summ(vec(draws(ch, @varname(τ[2]))))
    end
    out, ch
end

# ---------------------------------------------------------------------------------------------------------------
# the two pilot experiments of B1.21HAP40 (other time grids), added to the hierarchical models
# ---------------------------------------------------------------------------------------------------------------
const PILOTS = load("hap40_chx_pilots.json")

"""Lanes of the pilot experiments, as rows of `lane_table` (line 1 = B1.21HAP40)."""
pilot_table() = [(line=1, cond=c["id"] == "uninduced" ? 1 : 2, exp=String(p["exp"]), t=Float64(p["t"]), f=Float64(p["f"]))
                 for c in PILOTS["conditions"] for p in c["lanes"]]

"""Posterior of the decay rate k_blot [1/h] of every experiment and condition of line 1 (blocks indexed as in `fit_log`)."""
function blot_rates(ch, rows)
    blocks = sort(unique((r.line, r.cond, r.exp) for r in rows))
    a, δ = vec(draws(ch, @varname(a[1]))), vec(draws(ch, @varname(δ[1])))
    out = Dict[]
    for (b, (l, c, e)) in enumerate(blocks)
        l == 1 || continue
        k = exp.(c == 2 ? a .- δ : a) .+ vec(draws(ch, @varname(τ[c]))) .* vec(draws(ch, @varname(z[b])))
        push!(out, merge(summ(k), Dict("exp" => e, "condition" => c == 1 ? "uninduced" : "induced",
                                       "times_h" => sort(unique(r.t for r in rows if (r.line, r.cond, r.exp) == (l, c, e))))))
    end
    out
end

"""Section `with_pilots`: the hierarchical fits `experiments` and `pooled` with the two pilot experiments added."""
function fit_with_pilots()
    t0 = time()
    pil = pilot_table()
    rows = vcat(lane_table([MAIN]), pil)
    # target acceptance 0.999: with the default 0.99 this fit left one divergent transition
    exps, ch = fit_log([MAIN], 2121; rows=rows, hier=true, ta=0.999,
                       label="B1.21HAP40, all four experiments (pilots 1 and 2, experiments 3 and 4), experiment as unit (hierarchical)")
    exps["rate_per_experiment"] = blot_rates(ch, rows)
    pooled, _ = fit_log([MAIN, SECOND], 2122; rows=vcat(lane_table([MAIN, SECOND]), pil), one_ratio=true, hier=true,
                        label="both lines with the pilots of B1.21HAP40, one ρ, experiment as unit")
    for (k, r) in (("experiments", exps), ("pooled", pooled))
        ρ = r["rho"]
        println("with pilots, ", k, ": ρ ", ρ["median"], " [", ρ["lo"], ", ", ρ["hi"], "] P>1 ", ρ["p_gt_1"], " P>2 ", ρ["p_gt_2"],
                "  max R̂ ", r["diagnostics"]["max_rhat"], " min ESS ", r["diagnostics"]["min_ess"],
                " div ", r["diagnostics"]["divergences"], "  ", round(time() - t0; digits=1), " s")
    end
    Dict("description" => "The hierarchical fits `experiments` (B1.21HAP40) and `pooled` (both lines), each with the two pilot " *
                          "experiments of B1.21HAP40 added (experiment 1: 0 / 3 h, experiment 2: 0 / 1 / 1.5 / 2 h); same model, " *
                          "priors and sampler settings. Compare with the sections `experiments` and `pooled` (experiments 3 and 4 only).",
         "experiments" => exps, "pooled" => pooled, "n_pilot_lanes" => length(pil),
         "n_pilot_lanes_excluded" => length(PILOTS["excluded"]), "seeds" => Dict("experiments" => 2121, "pooled" => 2122),
         "software" => software(), "runtime_s" => round(time() - t0; digits=1))
end

# ---------------------------------------------------------------------------------------------------------------
# runs
# ---------------------------------------------------------------------------------------------------------------
# the runs start only when this file is the main script (halflife_pilots.jl includes it for the models)
if abspath(PROGRAM_FILE) == @__FILE__
    t0 = time()
    res = Dict{String,Any}("generated_by" => "outlook/model/halflife.jl", "software" => software(),
                           "grid" => Dict("ln_t12_h" => sig.(GRID_LN_T12), "ln_rho" => sig.(GRID_LN_RHO)))

    res["simple"] = fit_simple(2101)
    # the same model with a vague prior on T½ (median 1 h, 95 % between 0.02 and 50 h): how much does the literature prior move T½?
    res["simple_vague"] = fit_simple(2100; t12_prior=LogNormal(0, 2), prior_text="T½ ~ LogNormal(0, 2) [h] (vague)")
    for k in ("simple", "simple_vague")
        r = res[k]
        println(k, ": T½ ", r["t12_endogenous"]["median"], " / ", r["t12_overexpressed"]["median"], " h; ρ ", r["rho"]["median"],
                " P>1 ", r["rho"]["p_gt_1"], " P>2 ", r["rho"]["p_gt_2"], "  R̂ ", r["diagnostics"]["max_rhat"],
                " div ", r["diagnostics"]["divergences"], "  ", round(time() - t0; digits=1), " s")
    end

    res["lanes"], _ = fit_log([MAIN], 2102; hier=false, label="B1.21HAP40, every lane a replicate (τ = 0)")
    res["experiments"], ch_main = fit_log([MAIN], 2103; hier=true, label="B1.21HAP40, experiment as unit (hierarchical)")
    res["second_line"], ch_second = fit_log([SECOND], 2104; hier=true, label="B1.21, experiment as unit (hierarchical)")
    res["pooled"], _ = fit_log([MAIN, SECOND], 2105; one_ratio=true, hier=true, label="both lines, one ρ, experiment as unit")
    for k in ("lanes", "experiments", "second_line", "pooled")
        r = res[k]
        ρ = haskey(r, "rho") ? r["rho"] : r["lines"][1]["rho"]
        println(k, ": ρ ", ρ["median"], " [", ρ["lo"], ", ", ρ["hi"], "] P>1 ", ρ["p_gt_1"], " P>2 ", ρ["p_gt_2"],
                "  max R̂ ", r["diagnostics"]["max_rhat"], " min ESS ", r["diagnostics"]["min_ess"], " div ", r["diagnostics"]["divergences"],
                "  ", round(time() - t0; digits=1), " s")
    end

    # do the two lines differ? the single-line fits are independent posteriors, so their draws can be paired at random
    let d1 = vec(draws(ch_main, @varname(δ[1]))), d2 = shuffle(Xoshiro(7), vec(draws(ch_second, @varname(δ[1]))))
        res["lines_differ"] = Dict("p_rho_main_gt_second" => r3(mean(d1 .> d2)), "ratio_of_rhos" => summ(exp.(d1 .- d2)),
                                   "note" => "independent single-line fits (experiment as unit), draws paired at random")
        println("lines differ: P(ρ B1.21HAP40 > ρ B1.21) = ", res["lines_differ"]["p_rho_main_gt_second"])
    end

    # sensitivity of the pooled model to the priors
    variants = [
        ("default", "as above", PRIOR_DEFAULT),
        ("tau_narrow", "τ ~ HalfNormal(0.25)", merge(PRIOR_DEFAULT, (τ_scale=0.25,))),
        ("tau_wide", "τ ~ HalfNormal(1)", merge(PRIOR_DEFAULT, (τ_scale=1.0,))),
        ("base_narrow", "ln k ~ N(ln 0.5, 0.75)", merge(PRIOR_DEFAULT, (a_sd=0.75,))),
        ("base_wide", "ln k ~ N(ln 0.5, 3)", merge(PRIOR_DEFAULT, (a_sd=3.0,))),
        ("base_literature", "T½ ~ LogNormal(2.33, 0.88) (literature prior)", merge(PRIOR_DEFAULT, (a_mu=log(log(2)) - 2.33, a_sd=0.88))),
        ("ratio_narrow", "ln ρ ~ N(0, 0.75)", merge(PRIOR_DEFAULT, (δ_sd=0.75,))),
        ("ratio_wide", "ln ρ ~ N(0, 3)", merge(PRIOR_DEFAULT, (δ_sd=3.0,))),
    ]
    sens = Dict[]
    for (j, (key, text, pr)) in enumerate(variants)
        r = key == "default" ? res["pooled"] : first(fit_log([MAIN, SECOND], 2110 + j; pr=pr, label=text))
        ρ = r["rho"]
        push!(sens, Dict("key" => key, "prior" => text, "rho" => Dict(k => ρ[k] for k in ("median", "lo", "hi", "p_gt_1", "p_gt_2")),
                         "max_rhat" => r["diagnostics"]["max_rhat"], "min_ess" => r["diagnostics"]["min_ess"],
                         "divergences" => r["diagnostics"]["divergences"]))
        println("sens ", key, ": ρ ", ρ["median"], " [", ρ["lo"], ", ", ρ["hi"], "] P>1 ", ρ["p_gt_1"], " P>2 ", ρ["p_gt_2"],
                " R̂ ", r["diagnostics"]["max_rhat"], " div ", r["diagnostics"]["divergences"], "  ", round(time() - t0; digits=1), " s")
    end
    res["sensitivity"] = sens
    res["with_pilots"] = fit_with_pilots()
    res["runtime_s"] = round(time() - t0; digits=1)
    save("halflife_results.json", res)
end
