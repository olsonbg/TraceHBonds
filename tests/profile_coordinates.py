"""Estimate coordinate cost against one-worker FV10 profile runs on Linux."""
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import sys

profile, probe, shim, baseline, work = (Path(arg).resolve() for arg in sys.argv[1:])
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
assert shim.is_file()
env = dict(os.environ, SLURM_CPUS_PER_TASK="1", LD_PRELOAD=str(shim))
work.mkdir()
boxes = []
with (baseline / "prefix.dump").open() as source:
    for _ in range(8):
        header = [next(source) for _ in range(9)]
        assert header[0].strip() == "ITEM: TIMESTEP"
        boxes.append([float(hi) - float(lo) for lo, hi in
                      (line.split() for line in header[5:8])])
        for _ in range(int(header[3])):
            next(source)


def frames(log):
    rows = [dict(field.split("=") for field in line.split()[1:])
            for line in log.splitlines() if line.startswith("FV_PROFILE ")]
    assert len(rows) == len(boxes)
    return sorted(rows, key=lambda row: int(row["frame"]))


def results(rows):
    return [tuple(row[key] for key in ("frame", "samples", "sites", "capped", "atom_checks"))
            for row in rows]


for rule in ("legacy", "confidence"):
    expected = frames((baseline / f"1-{rule}-profile/stderr").read_text())
    draws = [int(row["samples"]) for row in expected]
    inputs = "".join(" ".join(map(str, (*box, n))) + "\n" for box, n in zip(boxes, draws))
    (work / f"{rule}.in").write_text(inputs)
    args = [profile / "src/FreeVolume", "--verbose", "--atom-radii", root / "examples/PIB.radii",
            "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
            "-t", baseline / "prefix.dump.gz", "--cell-stopping", rule]
    checksums = None
    ratios = []
    for trial in range(5):
        directory = work / f"{rule}-{trial}"
        directory.mkdir()
        for name in (("cell", "probe") if trial % 2 == 0 else ("probe", "cell")):
            with (directory / name).open("w") as out, (directory / (name + ".err")).open("w") as err:
                subprocess.run(args if name == "cell" else [probe], cwd=directory, env=env,
                               input=inputs if name == "probe" else None, text=True,
                               stdout=out, stderr=err, check=True)
        rows = frames((directory / "cell.err").read_text())
        assert results(rows) == results(expected)
        sampling = sum(float(row["sampling_s"]) for row in rows)
        data = [line.split() for line in (directory / "probe").read_text().splitlines()]
        assert [int(row[0]) for row in data] == draws
        sums = [row[2:] for row in data]
        for xyz, box, n in zip(sums, boxes, draws):
            assert len(xyz) == 3 and all(0 < float(v) < side * n for v, side in zip(xyz, box))
        if checksums is None:
            checksums = sums
        assert sums == checksums
        elapsed = sum(float(row[1]) for row in data)
        assert 0 < elapsed < math.inf and 0 < sampling < math.inf
        ratios.append(elapsed / sampling)
        print(rule, trial, sum(draws), elapsed, sampling, ratios[-1], flush=True)
    print(rule, "median fraction", median(ratios), flush=True)
