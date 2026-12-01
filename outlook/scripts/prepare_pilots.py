"""Prepare the two pilot chases of series B1.21HAP40 (chapter 10, Outlook) from the original densitometry sheets.

Writes outlook/data/hap40_chx_pilots.json (one entry per Western blot lane; hap40_chx_lanes.json stays unchanged).

  experiment 1 (2020-02-27): 0 / 3 h after cycloheximide, 3 lanes per time point and condition
  experiment 2 (2020-03-04): 0 / 1 / 1.5 / 2 h after cycloheximide, 3 lanes per time point and condition

Both are separate blots of B1.21HAP40 cells (HAP40-TwinStrep, anti-Strep) with and without doxycycline (HTT induction),
under the conditions of experiments 3 and 4. Huang et al. (2021) left them out because their estimator (median per time
point, pooled over experiments) needs one common time grid; the hierarchical model of outlook/model/halflife_pilots.jl
does not.

The values are recomputed from the two signal columns as for the other experiments (HAP40 omics repository,
scripts/hap40_stability/hap40_stability.py): HAP40 signal / tubulin signal, divided by the MEAN of the 0 h lanes of the
same experiment and induction state. The sheets' own normalised column is used only to check the parsing, each under the
rule that sheet itself used (experiment 1: median of the 0 h lanes, experiment 2: mean). Lanes without a HAP40 signal
are listed as excluded, with the sheet's own remark.

Usage (Python >= 3.9, standard library only; the .xlsx files are read as zipped XML):

  python prepare_pilots.py --raw <folder B1.21HAP40_cycloheximide> [--out ../data]

  folder: data/raw/hap40_stability/B1.21HAP40_cycloheximide/ of the HAP40 omics repository (read only).
"""
from __future__ import annotations

import argparse
import json
import math
import os
import statistics
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
      "rel": "http://schemas.openxmlformats.org/package/2006/relationships"}

# where each lane lives in its sheet (Excel rows; columns as in the sheets: A lane, B time [h], C doxycycline,
# D HAP40 signal (anti-Strep), E tubulin signal, F HAP40 / tubulin, G normalised to the 0 h lanes)
EXPERIMENTS = [
    dict(id="B121HAP40-1", date="2020-02-27", file="20200227_Experiment_1.xlsx", rows=range(6, 18), sheet_rule="median",
         times_h=[0.0, 3.0], expected={("uninduced", 0.0): 3, ("uninduced", 3.0): 3, ("induced", 0.0): 3, ("induced", 3.0): 2},
         note="Pilot time course 0 / 3 h. Lane 12 (3 h, induced) is excluded in the sheet ('excluded due to tubulin'). "
              "The sheet normalises to the median of the 0 h lanes; here the mean is used, as for all other experiments."),
    dict(id="B121HAP40-2", date="2020-03-04", file="20200304_Experiment_2.xlsx", rows=range(6, 30), sheet_rule="mean",
         times_h=[0.0, 1.0, 1.5, 2.0],
         expected={("uninduced", 0.0): 3, ("uninduced", 1.0): 3, ("uninduced", 1.5): 2, ("uninduced", 2.0): 0,
                   ("induced", 0.0): 3, ("induced", 1.0): 3, ("induced", 1.5): 3, ("induced", 2.0): 3},
         note="Pilot time course 0 / 1 / 1.5 / 2 h. At endogenous HTT, lane 9 (1.5 h) and lanes 10-12 (2 h) carry no HAP40 "
              "signal ('NA' in the sheet; tubulin was measured), most likely because no band was left to quantify. They are "
              "left out; were they below detection, the decay at endogenous HTT would be even faster than modelled."),
]
CONDITIONS = (("uninduced", "endogenous HTT"), ("induced", "HTT overexpressed"))


# ---- reading .xlsx with the standard library -----------------------------------------------------------------
def read_first_sheet(path: Path) -> dict[str, object]:
    """Cached cell values of the first worksheet as {"B6": value}; numbers as float, text as str."""
    with zipfile.ZipFile(path) as z:
        shared = []
        if "xl/sharedStrings.xml" in z.namelist():
            for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS):
                shared.append("".join(t.text or "" for t in si.iter(f"{{{NS['m']}}}t")))
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rid = wb.find("m:sheets/m:sheet", NS).get(f"{{{NS['r']}}}id")
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target = next(r.get("Target") for r in rels.findall("rel:Relationship", NS) if r.get("Id") == rid)
        sheet = ET.fromstring(z.read("xl/" + target.lstrip("/").removeprefix("xl/")))
    cells = {}
    for c in sheet.iter(f"{{{NS['m']}}}c"):
        t, v = c.get("t"), c.find("m:v", NS)
        if t == "inlineStr":
            cells[c.get("r")] = "".join(x.text or "" for x in c.iter(f"{{{NS['m']}}}t"))
        elif v is None:
            continue
        elif t == "s":
            cells[c.get("r")] = shared[int(v.text)]
        elif t in ("str", "e"):
            cells[c.get("r")] = v.text
        elif t == "b":
            cells[c.get("r")] = v.text == "1"
        else:
            cells[c.get("r")] = float(v.text)
    return cells


def num(v):
    return v if isinstance(v, float) else None


# ---- lanes, normalisation and the check against the sheet -------------------------------------------------------
def read_experiment(raw: Path, exp: dict) -> tuple[list[dict], list[dict], float]:
    cells = read_first_sheet(raw / exp["file"])
    assert str(cells.get("D5", "")).startswith("HAP40 signal") and str(cells.get("E5", "")).startswith("TUB"), exp["file"]
    lanes, excluded = [], []
    for row in exp["rows"]:
        g = lambda col: cells.get(f"{col}{row}")  # noqa: E731
        cond = {"-": "uninduced", "+": "induced"}[str(g("C")).strip()]
        lane, t, hap40, loading = int(g("A")), float(g("B")), num(g("D")), num(g("E"))
        if hap40 is None or loading is None:
            remark = str(g("D")) if hap40 is None else str(g("E"))
            excluded.append(dict(exp=exp["id"], lane=lane, t=t, condition=cond,
                                 reason=f"excluded in the sheet ('{remark}')" if "exclu" in remark else f"no HAP40 signal recorded ('{remark}' in the sheet)"))
            continue
        lanes.append(dict(exp=exp["id"], lane=lane, t=t, condition=cond, hap40=hap40, loading=loading,
                          sheet_ratio=num(g("F")), sheet_norm=num(g("G"))))

    worst = 0.0
    for cond, _ in CONDITIONS:
        group = [l for l in lanes if l["condition"] == cond]
        r0 = [l["hap40"] / l["loading"] for l in group if l["t"] == 0.0]
        ref = statistics.mean(r0)
        ref_sheet = statistics.median(r0) if exp["sheet_rule"] == "median" else ref
        for l in group:
            ratio = l["hap40"] / l["loading"]
            l["f"] = ratio / ref
            worst = max(worst, abs(ratio - l["sheet_ratio"]), abs(ratio / ref_sheet - l["sheet_norm"]))
    if worst > 1e-9:
        raise SystemExit(f"{exp['id']}: recomputed values disagree with the sheet (max {worst:.1e}); check the row/column map")
    counts = {k: sum(1 for l in lanes if (l["condition"], l["t"]) == k) for k in exp["expected"]}
    assert counts == exp["expected"], (exp["id"], counts)
    assert sorted({l["t"] for l in lanes} | {x["t"] for x in excluded}) == exp["times_h"], exp["id"]
    print(f"  {exp['id']}: {len(lanes)} lanes, {len(excluded)} excluded; max |recomputed - sheet| = {worst:.1e}")
    return lanes, excluded, worst


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "data")
    a = ap.parse_args()

    all_lanes, all_excl, checks = [], [], []
    for exp in EXPERIMENTS:
        lanes, excl, worst = read_experiment(a.raw, exp)
        all_lanes += lanes
        all_excl += excl
        checks.append(worst)
    # the 0 h lanes have mean 1 within each experiment and condition (normalisation as for experiments 3 and 4)
    for exp in EXPERIMENTS:
        for cond, _ in CONDITIONS:
            f0 = [l["f"] for l in all_lanes if l["exp"] == exp["id"] and l["condition"] == cond and l["t"] == 0.0]
            assert math.isclose(statistics.mean(f0), 1.0, rel_tol=1e-12)

    doc = {
        "description": "Pilot cycloheximide chases of HAP40 in B1.21HAP40 cells (experiments 1 and 2 of the series), with HTT "
                       "at its endogenous level (uninduced) or overexpressed (induced); one entry per Western blot lane. "
                       "Experiments 3 and 4 of the same series are in hap40_chx_lanes.json.",
        "series": "b121hap40_chx",
        "cell_line": "B1.21HAP40",
        "hap40": "HAP40-TwinStrep, stable",
        "detection": "anti-Strep",
        "inhibitor": "cycloheximide",
        "conditions_note": "Same cycloheximide dose and HTT induction as experiments 3 and 4 (information of the author; the "
                           "sheets record neither).",
        "source": "unpublished pilot experiments of the series published in Huang et al. (2021) Neurobiol. Dis. 158:105476 "
                  "(left out there); ImageJ densitometry sheets 20200227_Experiment_1.xlsx and 20200304_Experiment_2.xlsx",
        "normalisation": "HAP40 signal / tubulin signal, divided by the mean of the 0 h lanes of the same experiment and "
                         "induction state (as in hap40_chx_lanes.json).",
        "check": "Every value recomputed from the signal columns; HAP40 / tubulin and the normalised value agree with the "
                 "sheets' own columns (each under the sheet's rule: experiment 1 median, experiment 2 mean of the 0 h lanes) "
                 f"to {max(checks):.0e}.",
        "fields": {"exp": "experiment (one Western blot)", "lane": "lane number in the sheet", "t": "time after CHX [h]",
                   "f": "normalised HAP40 signal", "hap40": "HAP40 band intensity", "loading": "tubulin band intensity"},
        "experiments": [{"id": e["id"], "date": e["date"], "times_h": e["times_h"], "loading_control": "tubulin",
                         "note": e["note"]} for e in EXPERIMENTS],
        "conditions": [{"id": cid, "label": label,
                        "lanes": [{"exp": l["exp"], "lane": l["lane"], "t": l["t"], "f": l["f"], "hap40": l["hap40"],
                                   "loading": l["loading"]} for l in all_lanes if l["condition"] == cid]}
                       for cid, label in CONDITIONS],
        "excluded": all_excl,
    }
    a.out.mkdir(parents=True, exist_ok=True)
    path = a.out / "hap40_chx_pilots.json"
    # atomic write: the slides read this file, so never leave it half-written
    fd, tmp = tempfile.mkstemp(dir=a.out, suffix=".tmp")
    with os.fdopen(fd, "w", encoding="utf-8") as fh:
        fh.write(json.dumps(doc, indent=1, ensure_ascii=False) + "\n")
    os.replace(tmp, path)
    print("wrote", path)


if __name__ == "__main__":
    main()
