"""Check mapping validation and sparse type lookup in the dedicated executable."""
import json
import os
from pathlib import Path
import subprocess
import sys

binary, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
(work / "mol").write_text("1 1 4\n")
(work / "atoms").write_text("""Sparse type fixture

4 atoms
17 atom types
0 bonds

Masses

1 1 # small
7 1 # medium
17 1 # large

Atoms # full

1 1 17 0 0 0 0
2 1 1 0 0 0 0
3 1 7 0 0 0 0
4 1 17 0 0 0 0

""")
# Coincident atoms in a 4 A cube. With radius 4 every point is blocked.
# A tiny radius leaves most sites free. Compare runs with and without a
# dominant type 17 radius while keeping the probe fixed.
(work / "dump").write_text("""ITEM: TIMESTEP
0
ITEM: NUMBER OF ATOMS
4
ITEM: BOX BOUNDS pp pp pp
0 4
0 4
0 4
ITEM: ATOMS id mol x y z
2 1 0 0 0
4 1 0 0 0
1 1 0 0 0
3 1 0 0 0
""")


def run(name, mapping, workers=1, error=None):
    directory = work / name
    directory.mkdir()
    (directory / "map").write_text(mapping)
    result = subprocess.run(
        [binary, "--verbose", "--analyze-pockets", "--atom-radii=map", "--max-samples", "64",
         "-i", "../atoms", "-m", "../mol", "-t", "../dump"],
        cwd=directory, capture_output=True, text=True, timeout=10,
        env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)))
    (directory / "log").write_text(result.stdout + result.stderr)
    if error:
        assert result.returncode == 1 and error in result.stderr, (name, result)
        assert "Reading atom coordinates" not in result.stdout
        assert not list(directory.glob("*.json"))
        if "Missing radii" not in error:
            assert "Starting " not in result.stdout
        return
    assert result.returncode == 0, result
    assert f"Starting {workers} threads." in result.stdout
    data, = json.loads((directory / "fv-FreeVolume1.json").read_text())
    return data["sampling"]["hits"], result.stdout


for index, bad in enumerate(("", " \n\t", "0 1", "-1 1", "1.5 1", "1x 1", "4294967296 1",
                             "1", "1 1 extra", "1 0", "1 -1", "1 nan", "1 inf", "1 1A",
                             "1 1e999", "1 1e-999", "1 1\n01 2", "1 1\n2 3\n7 ?")):
    run(f"bad-{index}", bad, error="map")
for workers in (1, 4):
    run(f"missing-{workers}", "7 1\n", workers, "Missing radii for LAMMPS atom type IDs: 1 17\n")
    # A valid unused type must not change the maximum cutoff.
    base = "99 100\n1 1e-2\n\n7\t0.02\n17 "
    hits, log = run(f"blocked-{workers}", base + "4", workers)
    assert hits == 0 and "Maximum atom-probe cutoff (A): 4.75\n" in log
    hits, log = run(f"open-{workers}", base + "0.03", workers)
    assert hits > 0 and "Maximum atom-probe cutoff (A): 0.78\n" in log
print("Atom radius validation, sparse coverage and cutoff checks passed")
