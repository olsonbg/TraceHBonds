"""UX05. Check complete worker reports even when stdout and stderr share a file."""
from collections import Counter
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

build, probes, work = (Path(arg).resolve() for arg in sys.argv[1:4])
work.mkdir()
radii = Path(__file__).resolve().parents[1] / "examples/PIB.radii"
sides = [1, 20, 7, 6, 5] * 16
dump = work / "dump"
dump.write_text("".join(f"ITEM: TIMESTEP\n{i}\nITEM: NUMBER OF ATOMS\n1\n"
                        "ITEM: BOX BOUNDS pp pp pp\n" + f"0 {side}\n" * 3 +
                        "ITEM: ATOMS id mol x y z\n1 1 0 0 0\n" for i, side in enumerate(sides)))


def run(root, folder, workers, pockets):
    folder.mkdir()
    args = [root / "src/FreeVolume", "--verbose", "-i", probes / "atom.data",
            "-m", probes / "mol", "-t", dump, "--atom-radii", radii,
            "--max-samples", "17", "--json", "frames.json"]
    if pockets:
        args.append("--analyze-pockets")
    with (folder / "log").open("w") as log:
        subprocess.run(args, cwd=folder, env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers),
                       LD_PRELOAD=str(probes / "seed.so")), stdout=log, stderr=subprocess.STDOUT,
                       timeout=30, check=True)
    frames = json.loads((folder / "frames.json").read_bytes())
    assert len(frames) == len(sides)
    return {f["frame"]: f for f in frames}


def check(folder, workers, frames, pockets):
    lines = (folder / "log").read_text().splitlines()
    assert f"Starting {workers} threads." in lines
    assert f"Frames Read: {len(sides)}" in lines
    expected = []
    seen = set()
    for i, side in enumerate(sides, 1):
        frame = frames[i]
        hits = frame["sampling"]["hits"]
        prefix = f"Frame {i}: "
        start = prefix + f"Free-volume found {hits} times out of 17 samples -- {100*(hits/17):g}% (whole-cell FFV)"
        pos = lines.index(start)
        status = "FFV capped (legacy)" + (", pocket resolution unverified" if pockets else "")
        assert lines[pos+1] == prefix + status
        seen.update((pos, pos+1))
        expected.append(f"Warning: frame {i} reached --max-samples 17 without convergence ({hits} hits).")
        if not pockets:
            continue
        groups = frame["freevolume"]
        for group in groups:
            if "sampling" in group:
                expected.append(f"Warning: frame {i}, group {group['id']} reached --max-samples 17 "
                                f"without convergence ({group['sampling']['hits']} hits).")
        pos += 2
        while re.fullmatch(r"Vol\(\d+\) = \S+  Maximum Possible: \S+|volFrac: \S+\.", lines[pos]):
            seen.add(pos)
            pos += 1
        assert lines[pos] == prefix + f"Pockets found: {len(groups)}"
        total = sum(g["volume"] for g in groups)
        for offset, label, value, unit in [(1, "Total pocket volume", total, " A^3"),
                                           (2, "Integrated pocket volume fraction", total / side**3, ""),
                                           (3, "Cell volume", side**3, " A^3")]:
            match = re.fullmatch(re.escape(prefix + label + ": ") + r"(\S+)" + re.escape(unit), lines[pos+offset])
            assert match and math.isclose(float(match[1]), value, rel_tol=1e-5), (folder, lines[pos+offset])
        seen.update(range(pos, pos+4))
    assert any(", group " in line for line in expected) == pockets
    assert Counter(line for line in lines if line.startswith("Warning:")) == Counter(expected)
    for n in range(lines.index(f"Reading atom coordinates from {dump}") + 1, len(lines)):
        assert n in seen or not lines[n] or lines[n].startswith(("Warning:", "Frames Read: ")), (folder, lines[n])


for pockets in (False, True):
    mode = "pockets" if pockets else "cell"
    reference = run(Path(sys.argv[4]).resolve() if len(sys.argv) > 4 else build,
                    work / (mode + "-reference"), 1, pockets)
    for workers in (1, 4):
        for trial in range(5):
            folder = work / f"{mode}-{workers}-{trial}"
            frames = run(build, folder, workers, pockets)
            assert frames == reference, folder
            check(folder, workers, frames, pockets)
print("Verified 1,600 complete frame reports, warning counts and seeded JSON at one and four workers")
