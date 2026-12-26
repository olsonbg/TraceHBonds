"""Check one completed pocket_imports.sh directory and report medians."""

import json
from pathlib import Path
from statistics import median
import sys


run = Path(sys.argv[1])
rows = [json.loads(line) for line in (run / "results.jsonl").read_text().splitlines()]
local = len((run / "inputs").read_text().splitlines()) == 3
cases = ["lattice-points", "lattice-4", "lattice-8"]
if local:
    cases.extend(["local-points", "local-mesh"])
assert len(rows) == 2 + 3 * len(cases), "Incomplete benchmark"
assert len({row["blender"] for row in rows}) == 1
for row in rows[:2]:
    assert (row["groups"], row["probes"]) == (3, 6)
assert rows[0]["objects"] == 1 and rows[1]["objects"] == 3 and rows[1]["faces"] > 0

print("Case | Groups | Probes | Faces | Seconds | Peak MiB | Peak increase MiB")
for case in cases:
    samples = []
    for i in range(1, 4):
        log = (run / f"{i}-{case}.log").read_text()
        result, = [line[5:] for line in log.splitlines() if line.startswith("BL12 ")]
        row = json.loads(result)
        assert row in rows[2:]
        samples.append(row)
    assert all(row["args"] == samples[0]["args"] for row in samples)
    counts = {(r["groups"], r["probes"], r["faces"]) for r in samples}
    assert len(counts) == 1, case
    groups, probes, faces = counts.pop()
    if case.startswith("lattice"):
        assert (groups, probes) == (3, 331776)
    assert (faces == 0) == case.endswith("points")
    seconds = median(r["seconds"] for r in samples)
    peak = median(r["peak_kib"] for r in samples) / 1024
    increase = median(r["peak_kib"] - r["before_kib"] for r in samples) / 1024
    print(f"{case} | {groups} | {probes} | {faces} | {seconds:.3f} | {peak:.1f} | {increase:.1f}")
