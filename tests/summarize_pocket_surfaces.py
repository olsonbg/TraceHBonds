"""Check BL08 benchmark completeness and report medians of three runs."""

from collections import defaultdict
from itertools import product
import json
from pathlib import Path
from statistics import median
import sys


runs = defaultdict(list)
for path in sys.argv[1:]:
    with Path(path).open() as stream:
        for line in stream:
            row = json.loads(line)
            runs[row["case"], row["resolution"], row["method"]].append(row)

cases = list(product(("single", "pair", "large"), (4, 8), ("density", "default", "sdf")))
assert set(runs) == set(cases), set(cases) ^ set(runs)
print("Case | Voxels/radius | Method | ms | Peak MiB | RMS % | Max % | Volume error %")
for key in cases:
    rows = runs[key]
    assert len(rows) == 3, key
    assert len({r["triangles"] for r in rows}) == 1, key
    ms = median(r["seconds"] for r in rows) * 1000
    peak = median(r["peak_mib"] for r in rows)
    rms = median(r["rms"] for r in rows) * 100
    maximum = median(r["maximum"] for r in rows) * 100
    volume = "—" if key[0] == "large" else f'{median(r["volume_percent"] for r in rows):+.2f}'
    print(*key, f"{ms:.1f}", f"{peak:.1f}", f"{rms:.2f}", f"{maximum:.2f}", volume, sep=" | ")
