# Adds the section `with_pilots` to ../data/halflife_results.json without re-running the other models of halflife.jl,
# so their draws, and every number on the other slides, stay as they are.
#
#   julia --project=. -t 4 halflife_pilots.jl    (run inside outlook/model, after halflife.jl; Julia 1.13, Turing 0.48)
#
# Reads  ../data/hap40_chx_lanes.json, ../data/hap40_chx_pilots.json (written by outlook/scripts/prepare_pilots.py)
#        and ../data/halflife_results.json
# Writes ../data/halflife_results.json         (all other sections unchanged; `with_pilots` added or replaced)
#
# Models, priors and sampler settings: see halflife.jl (fit_with_pilots); a full run of halflife.jl writes the same section.

include("halflife.jl")   # models and helpers only: its runs start only when it is the main script

res = load("halflife_results.json")
res["with_pilots"] = fit_with_pilots()
save("halflife_results.json", res)
