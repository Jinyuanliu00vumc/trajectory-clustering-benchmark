"""Check the frozen inputs against both the benchmark MD5 and release SHA-256."""
from collections import Counter
from pathlib import Path
import csv
import hashlib

root = Path(__file__).resolve().parents[1]
with (root / "data/synthetic/manifest.csv").open(newline="") as stream:
    records = list(csv.DictReader(stream))
assert Counter(r["scenario"] for r in records) == {"SCE2": 15, "SCE3": 49}
assert len({r["relative_path"] for r in records}) == len(records)
for record in records:
    payload = (root / record["relative_path"]).read_bytes()
    assert hashlib.md5(payload).hexdigest() == record["input_md5"], record["relative_path"]
    assert hashlib.sha256(payload).hexdigest() == record["sha256"], record["relative_path"]
print("Verified 15 SCE2 and 49 SCE3 inputs.")
