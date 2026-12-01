"""Prepare the data of chapter 9 (Outlook) from the original analysis files.

Writes two trimmed JSON files to outlook/data/ (no file paths, no repository metadata):

  hap40_chx_lanes.json   cycloheximide (CHX) chases of HAP40, one entry per Western blot lane
                         (series B1.21HAP40, published in Huang et al. 2021, Fig. 2C-E; series B1.21, unpublished)
  hap40_htt_levels.json  steady-state levels of HAP40 and HTT in fibroblasts, lymphoblastoid cell lines (LCL)
                         and mouse striatum, as shares of the mean of the controls of each tissue

Usage (Python >= 3.9, standard library only):

  python prepare_data.py --stability <hap40_stability.json> --levels <folder with h21_fibroblasts.json,
                         h21_lymphoblasts.json, h21_mouse.json> [--out ../data]

  hap40_stability.json: lane table of the HAP40 stability analysis (HAP40 omics repository, chdi_talk/data).
  h21_*.json: data objects of the level analysis (sample values only are used).
"""
from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

SERIES = ("b121hap40_chx", "b121_chx")  # stable HAP40 line first: the series of the simple example
CITATION_B121HAP40 = "Huang et al. (2021) Neurobiol. Dis. 158:105476, Fig. 2C-E (doi:10.1016/j.nbd.2021.105476)"


def lanes(stability: dict) -> dict:
    out = []
    for sid in SERIES:
        s = next(x for x in stability["series"] if x["id"] == sid)
        conds = []
        for c in s["conditions"]:
            pts = [{"exp": p["exp"], "t": float(p["t"]), "f": float(p["f"]), "hap40": p["hap40"], "loading": p["loading"]} for p in c["points"]]
            # check the normalisation: f = (HAP40 / loading) / mean of the 0 h lanes of the same experiment and condition
            for e in {p["exp"] for p in pts}:
                r0 = [p["hap40"] / p["loading"] for p in pts if p["exp"] == e and p["t"] == 0.0]
                m0 = sum(r0) / len(r0)
                for p in pts:
                    if p["exp"] == e:
                        assert math.isclose(p["hap40"] / p["loading"] / m0, p["f"], rel_tol=1e-6), (sid, c["id"], e)
            conds.append({"id": c["id"], "label": c["label"], "lanes": pts})
        out.append({
            "id": sid,
            "cell_line": s["cell_line"],
            "hap40": s["hap40"],
            "detection": s["detection"],
            "inhibitor": s["inhibitor"],
            "dose": s["dose"].replace("ug", "µg"),
            "times_h": [0.0, float(s["endpoint_h"])],
            "source": CITATION_B121HAP40 if sid == "b121hap40_chx" else "unpublished (released for this workshop by the author)",
            "experiments": [{"id": e["id"], "date": e["date"], "loading_control": e["loading_control"], "note": e["note"]} for e in s["experiments"]],
            "conditions": conds,
        })
    return {
        "description": "Cycloheximide chases of HAP40 with HTT at its endogenous level (uninduced) or overexpressed (induced); one entry per Western blot lane.",
        "normalisation": stability["method"]["normalisation"],
        "fields": {"exp": "experiment (one Western blot)", "t": "time after CHX [h]", "f": "normalised HAP40 signal",
                   "hap40": "HAP40 band intensity", "loading": "loading-control band intensity"},
        "not_included": "Puromycin chases (did not block translation) and pilot time courses on other time grids.",
        "series": out,
    }


def levels(folder: Path) -> dict:
    def load(name):
        return json.loads((folder / name).read_text(encoding="utf-8"))["values"]

    fib = load("h21_fibroblasts.json")["samples"]
    lcl = load("h21_lymphoblasts.json")["lines"]
    mou = load("h21_mouse.json")["points"]

    def shares(rows, xk, yk, is_ctrl, group):
        ctrl = [r for r in rows if is_ctrl(r)]
        mx = sum(r[xk] for r in ctrl) / len(ctrl)
        my = sum(r[yk] for r in ctrl) / len(ctrl)
        return [{"htt": r[xk] / mx, "hap40": r[yk] / my, "hd": 0 if is_ctrl(r) else 1, "group": group(r)} for r in rows]

    tissues = [
        {"id": "fibroblasts", "label": "Fibroblasts", "species": "human", "source": "Huang et al. (2021); Western blot, signal / tubulin",
         "samples": shares(fib, "htt_norm", "hap40_norm", lambda r: r["group"] == "control", lambda r: "control" if r["group"] == "control" else "HD")},
        {"id": "lcl", "label": "Lymphoblastoid cell lines", "species": "human", "source": "Huang et al. (2021); Western blot, normalised signal",
         "samples": shares(lcl, "htt", "hap40", lambda r: r["polyq"] == "Q17", lambda r: r["polyq"])},
        {"id": "mouse", "label": "Mouse striatum (10 months)", "species": "mouse", "source": "Langfelder et al. (2016) Nat. Neurosci. 19:623-633, HD proteome data (relative expression)",
         "samples": shares(mou, "htt_rel", "hap40_rel", lambda r: r["group"] == "control", lambda r: f"{r['group']} {r['polyq']}")},
    ]
    return {
        "description": "Steady-state HAP40 and HTT levels; every value is a share of the mean of the controls of its own tissue. hd = 0: control (fibroblasts: healthy donors; LCL: Q17; mouse: Q20), hd = 1: HD patients / HD knock-in mice.",
        "tissues": tissues,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stability", required=True, type=Path)
    ap.add_argument("--levels", required=True, type=Path)
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent.parent / "data")
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    st = json.loads(a.stability.read_text(encoding="utf-8"))
    for name, obj in (("hap40_chx_lanes.json", lanes(st)), ("hap40_htt_levels.json", levels(a.levels))):
        (a.out / name).write_text(json.dumps(obj, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        print("wrote", a.out / name)


if __name__ == "__main__":
    main()
