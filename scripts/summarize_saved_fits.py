"""Rebuild the clinical tables from the audited fit records in data/results."""
import csv
from collections import defaultdict
from math import isfinite
from pathlib import Path
from statistics import mean, stdev

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data/results"
OUT = ROOT / "output"
(OUT / "tables").mkdir(parents=True, exist_ok=True)


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def number(value):
    return float(value) if value not in ("", "NA") else float("nan")


def valid(row, metric):
    return row[f"{metric.lower()}_usable"] == "TRUE" and isfinite(number(row[metric]))


candidates = [row for row in read(DATA / "sce2_candidates.csv") if row["scenario"] == "SCE2" and row["method"] != "LCMM"]
assert len(candidates) == 180
for row in read(DATA / "sce3_candidates.csv"):
    candidates.append({
        **row, "scenario": "SCE3", "k": row["G"], "occupied_k": row["occupied_G"],
        "ari_usable": row["usable"], "chi_usable": row["usable"], "fit_status": row["status"],
    })
assert len(candidates) == 964
known = read(DATA / "sce3_known_count.csv")
assert len(known) == 245
by_case = defaultdict(dict)
for row in candidates:
    key = tuple(row[field] for field in ("scenario", "source", "method", "seed"))
    k = int(row["k"])
    assert k not in by_case[key]
    by_case[key][k] = row
assert all(set(grid) == {2, 3, 4, 5} and len({r["input_md5"] for r in grid.values()}) == 1
           for grid in by_case.values())
for row in known:
    key = ("SCE3", row["source"], row["method"], row["seed"])
    if row["method"] == "BMM":
        by_case[key][2] = {**row, "k": "2", "ari_usable": row["usable"], "fit_status": row["status"]}
    else:
        candidate = by_case[key][2]
        assert candidate["input_md5"] == row["input_md5"]
        assert candidate["ari_usable"] == row["usable"]
        if row["usable"] == "TRUE":
            assert abs(number(candidate["ARI"]) - number(row["ARI"])) < 1e-10

case_rows = []
for (scenario, source, method, seed), grid in sorted(by_case.items()):
    supplied = grid[2]
    eligible = len(grid) == 4 and all(valid(row, "ARI") and valid(row, "CHI") for row in grid.values())
    selected = min(grid.values(), key=lambda row: (-number(row["CHI"]), int(row["k"]))) if eligible else {}
    case_rows.append(dict(
        scenario=scenario, source=source, method=method, seed=seed,
        supplied_status=supplied["fit_status"], supplied_ari=supplied["ARI"] if valid(supplied, "ARI") else "",
        search_attempted=len(grid) == 4, search_eligible=eligible,
        selected_requested_k=selected.get("k", ""), selected_occupied_k=selected.get("occupied_k", ""),
        selected_ari=selected.get("ARI", ""), selected_chi=selected.get("CHI", ""),
        input_md5=supplied["input_md5"],
    ))

with (OUT / "clinical_selection_by_replicate.csv").open("w", newline="") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(case_rows[0]))
    writer.writeheader()
    writer.writerows(case_rows)


def summarize(values):
    if not values:
        return "--"
    sd = f"{stdev(values):.3f}" if len(values) > 1 else "--"
    return f"{mean(values):.3f} ({sd})"


order = ["CC", "MICE_CS", "MICE_L", "LME_S", "LME_F"]
methods = ["GBMT", "flexmix", "KML3D", "LCMM", "BMM"]
selected_groups = defaultdict(list)
for row in case_rows:
    selected_groups[row["scenario"], row["source"], row["method"]].append(row)
for scenario in ("SCE2", "SCE3"):
    lines = [r"\begin{tabular}{llcccccc}", r"\toprule",
             r"& & \multicolumn{2}{c}{Fixed at $K=2$} & \multicolumn{4}{c}{CHI selection}\\",
             r"\cmidrule(lr){3-4}\cmidrule(lr){5-8}",
             r"Source & Method & Usable & ARI (SD) & Eligible & Req. $2$ & Occ. $2$ & ARI (SD)\\", r"\midrule"]
    for source in order:
        for method in methods:
            rows = selected_groups[scenario, source, method]
            if not rows:
                continue
            assert len(rows) == (3 if scenario == "SCE2" else 9 if source == "MICE_CS" else 10)
            supplied = [number(r["supplied_ari"]) for r in rows if r["supplied_ari"]]
            selected = [r for r in rows if r["search_eligible"]]
            attempts = sum(r["search_attempted"] for r in rows)
            requested = sum(r["selected_requested_k"] == "2" for r in selected)
            occupied = sum(r["selected_occupied_k"] == "2" for r in selected)
            fields = [source.replace("_", "-"), "mixAK" if method == "BMM" else method,
                      f"{len(supplied)}/{len(rows)}", summarize(supplied),
                      f"{len(selected)}/{attempts}" if attempts else "--",
                      f"{requested}/{len(selected)}" if selected else "--",
                      f"{occupied}/{len(selected)}" if selected else "--",
                      summarize([number(r["selected_ari"]) for r in selected])]
            lines.append(" & ".join(fields) + r"\\")
        lines.append(r"\addlinespace")
    lines.extend([r"\bottomrule", r"\end{tabular}"])
    (OUT / "tables" / f"{scenario.lower()}_summary.tex").write_text("\n".join(lines) + "\n")

assert sum(r["search_eligible"] for r in case_rows if r["scenario"] == "SCE2") == 45
assert sum(r["search_eligible"] for r in case_rows if r["scenario"] == "SCE3" and r["method"] == "LCMM") == 14
