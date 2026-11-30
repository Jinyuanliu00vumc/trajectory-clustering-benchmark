"""Recreate the numerical rows of manuscript Table 2 from the recorded timings."""
from collections import defaultdict
from pathlib import Path
from statistics import median
import csv

root = Path(__file__).resolve().parents[1]

def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

cases = read(root / "output/clinical_selection_by_replicate.csv")
timings = defaultdict(list)
for row in read(root / "data/results/sce2_timings.csv"):
    timings[row["method"], row["source"], row["seed"]].append(row)

medians = {}
for method in ("GBMT", "flexmix", "KML3D"):
    elapsed = []
    for (observed_method, _, _), rows in timings.items():
        if method != observed_method:
            continue
        assert len({r["input_md5"] for r in rows}) == 1
        if method == "KML3D":
            assert len(rows) == 1 and rows[0]["scope"] == "joint search"
        else:
            assert {r["k"] for r in rows} == {"2", "3", "4", "5"} and len(rows) == 4
        elapsed.append(sum(float(r["seconds"]) for r in rows))
    assert len(elapsed) == 15
    medians[method] = median(elapsed)
assert [round(medians[m], n) for m, n in [("GBMT", 1), ("flexmix", 2), ("KML3D", 2)]] == [179.7, .94, .50]

with (root / "output/tables/feasibility.csv").open("w", newline="") as stream:
    out = csv.writer(stream)
    out.writerow(["method", "SCE3_usable_known_count", "SCE3_eligible_searches", "SCE2_median_search_seconds"])
    for method in ("GBMT", "flexmix", "KML3D", "LCMM", "BMM"):
        rows = [r for r in cases if r["scenario"] == "SCE3" and r["method"] == method]
        total = len(rows)
        usable = sum(bool(r["supplied_ari"]) for r in rows)
        eligible = sum(r["search_eligible"] == "True" for r in rows)
        assert total == 49
        if method == "LCMM":
            assert (usable, eligible) == (39, 14)
        count = f"{eligible}/{total}" if method != "BMM" else ""
        median_time = (f"{medians[method]:.1f}" if method == "GBMT" else
                       f"{medians[method]:.2f}" if method in medians else "")
        out.writerow(["mixAK" if method == "BMM" else method, f"{usable}/{total}", count, median_time])
