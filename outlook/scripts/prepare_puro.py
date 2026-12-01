"""Prepare the puromycin chases of series B1.21 (chapter 10, Outlook) from the original densitometry sheets.

Writes outlook/data/hap40_puro.json (one entry per Western blot lane).

  experiments A, B, C (sheet of 2020-02-06): 0 / 1 / 2 h after puromycin, 2 lanes per time point and condition
  experiment F (sheet of 2020-06-19):        0 / 1 / 2 h after puromycin, 4 lanes per time point and condition

B1.21 cells (endogenous HAP40, anti-HAP40), with and without doxycycline (HTT induction), 5 µg/ml puromycin. The HAP40
omics repository left these chases out because puromycin did not block translation there (HAP40 barely fell at endogenous
HTT); outlook/model/twopool.jl models them with a parameter for the remaining translation. The second quantification of
experiment F in combined.xlsx is not used.

The values are recomputed from the two signal columns as for the cycloheximide chases: HAP40 signal / tubulin signal,
divided by the mean of the 0 h lanes of the same experiment and induction state. The sheets' own normalised column (same
rule in both sheets) is used only to check the parsing.

Usage (Python >= 3.9, standard library only):

  python prepare_puro.py --raw <folder B1.21_puromycin> [--out ../data]

  folder: data/raw/hap40_stability/B1.21_puromycin/ of the HAP40 omics repository (read only).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import statistics
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.dont_write_bytecode = True
from prepare_pilots import read_first_sheet, num  # noqa: E402  (same .xlsx reader)

SHEET_AC = "20200206_Results Experiments A-C.xlsx"
SHEET_F = "20200619_Results Experiment.xlsx"
# Excel rows of each experiment; columns: A lane, B time [h], C doxycycline, D HAP40 signal, E tubulin signal,
# F HAP40 / tubulin, G normalised to the mean of the 0 h lanes of the same experiment and condition
EXPERIMENTS = [
    dict(id="PURO-A", file=SHEET_AC, rows=range(5, 17), header=4, date="2020-02-06", per_time=2,
         note="Blot image of 2020-02-06."),
    dict(id="PURO-B", file=SHEET_AC, rows=range(20, 32), header=19, date="2020-02-06", per_time=2,
         note="Uninduced and induced lanes quantified on different images (2020-02-06 and 2020-02-04)."),
    dict(id="PURO-C", file=SHEET_AC, rows=range(35, 47), header=34, date="2020-02-06", per_time=2,
         note="Blot image of 2020-02-04. The sheet's summary table averages the wrong cells for the 2 h uninduced value "
              "of this experiment (G30:G31, experiment B induced, instead of G39:G40); the lane values are unaffected."),
    dict(id="PURO-F", file=SHEET_F, rows=range(5, 29), header=4, date="2020-06-19", per_time=4,
         note="The sheet labels it 'Experiment A'; experiment F after the file and the repository README. A second "
              "quantification (combined.xlsx) is not used."),
]
CONDITIONS = (("uninduced", "endogenous HTT"), ("induced", "HTT overexpressed"))
TIMES = [0.0, 1.0, 2.0]


def read_experiment(raw: Path, exp: dict, cache: dict) -> tuple[list[dict], float]:
    if exp["file"] not in cache:
        cache[exp["file"]] = read_first_sheet(raw / exp["file"])
    cells = cache[exp["file"]]
    h = exp["header"]
    assert str(cells.get(f"D{h}", "")) == "HAP40 signal" and str(cells.get(f"E{h}", "")) == "TUB signal", exp["id"]
    lanes = []
    for row in exp["rows"]:
        g = lambda col: cells.get(f"{col}{row}")  # noqa: E731
        lanes.append(dict(exp=exp["id"], lane=int(g("A")), t=float(g("B")),
                          condition={"-": "uninduced", "+": "induced"}[str(g("C")).strip()],
                          hap40=num(g("D")), loading=num(g("E")), sheet_ratio=num(g("F")), sheet_norm=num(g("G"))))
    assert all(l["hap40"] is not None and l["loading"] is not None for l in lanes), exp["id"]
    worst = 0.0
    for cond, _ in CONDITIONS:
        group = [l for l in lanes if l["condition"] == cond]
        ref = statistics.mean(l["hap40"] / l["loading"] for l in group if l["t"] == 0.0)
        for l in group:
            ratio = l["hap40"] / l["loading"]
            l["f"] = ratio / ref
            worst = max(worst, abs(ratio - l["sheet_ratio"]), abs(l["f"] - l["sheet_norm"]))
    if worst > 1e-9:
        raise SystemExit(f"{exp['id']}: recomputed values disagree with the sheet (max {worst:.1e}); check the row map")
    for cond, _ in CONDITIONS:
        for t in TIMES:
            n = sum(1 for l in lanes if l["condition"] == cond and l["t"] == t)
            assert n == exp["per_time"], (exp["id"], cond, t, n)
    print(f"  {exp['id']}: {len(lanes)} lanes; max |recomputed - sheet| = {worst:.1e}")
    return lanes, worst


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "data")
    a = ap.parse_args()
    cache, lanes, checks = {}, [], []
    for exp in EXPERIMENTS:
        ls, w = read_experiment(a.raw, exp, cache)
        lanes += ls
        checks.append(w)
    for exp in EXPERIMENTS:
        for cond, _ in CONDITIONS:
            f0 = [l["f"] for l in lanes if l["exp"] == exp["id"] and l["condition"] == cond and l["t"] == 0.0]
            assert math.isclose(statistics.mean(f0), 1.0, rel_tol=1e-12)
    doc = {
        "description": "Puromycin chases of HAP40 in B1.21 cells (endogenous HAP40), with HTT at its endogenous level "
                       "(uninduced) or overexpressed (induced); one entry per Western blot lane.",
        "series": "b121_puro",
        "cell_line": "B1.21",
        "hap40": "endogenous HAP40",
        "detection": "anti-HAP40",
        "inhibitor": "puromycin",
        "dose": "5 µg/ml",
        "times_h": TIMES,
        "source": "unpublished; ImageJ densitometry sheets 20200206_Results Experiments A-C.xlsx and "
                  "20200619_Results Experiment.xlsx (HAP40 omics repository, data/raw/hap40_stability/B1.21_puromycin)",
        "caveat": "Left out of the HAP40 omics analysis: HAP40 barely fell at endogenous HTT, so puromycin probably did not "
                  "block translation completely (translation block was verified with controls for cycloheximide only).",
        "normalisation": "HAP40 signal / tubulin signal, divided by the mean of the 0 h lanes of the same experiment and "
                         "induction state (as in hap40_chx_lanes.json).",
        "check": f"Every value recomputed from the signal columns; agrees with the sheets' own columns to {max(checks):.0e}.",
        "fields": {"exp": "experiment (one Western blot)", "lane": "lane number in the sheet", "t": "time after puromycin [h]",
                   "f": "normalised HAP40 signal", "hap40": "HAP40 band intensity", "loading": "tubulin band intensity"},
        "experiments": [{"id": e["id"], "date": e["date"], "lanes_per_time_point": e["per_time"], "loading_control": "tubulin",
                         "note": e["note"]} for e in EXPERIMENTS],
        "conditions": [{"id": cid, "label": label,
                        "lanes": [{"exp": l["exp"], "lane": l["lane"], "t": l["t"], "f": l["f"], "hap40": l["hap40"],
                                   "loading": l["loading"]} for l in lanes if l["condition"] == cid]}
                       for cid, label in CONDITIONS],
    }
    a.out.mkdir(parents=True, exist_ok=True)
    path = a.out / "hap40_puro.json"
    fd, tmp = tempfile.mkstemp(dir=a.out, suffix=".tmp")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    os.replace(tmp, path)
    print("wrote", path)


if __name__ == "__main__":
    main()
