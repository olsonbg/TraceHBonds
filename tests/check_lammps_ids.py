"""Exercise LAMMPS ID lookup and box compatibility in the analysis readers."""
import os
from pathlib import Path
import subprocess
import sys

build, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
(work / "atoms").write_text("""Sparse topology

3 atoms
3 atom types
1 bonds

Masses

1 16 # donor
2 1 # hydrogen
3 16 # acceptor

Atoms # full

51 1 3 0 0 0 0
11 1 1 0 0 0 0
29 1 2 0 0 0 0

Bonds

1 1 11 29

""")
(work / "mol").write_text("1 11 11\n2 29 29\n3 51 51\n")
(work / "map").write_text("1 1\n2 0.5\n3 1.5\n")
dump = Path(__file__).with_name("lammps_snapshot.dump").read_text()
(work / "valid").write_text(dump)
# Existing analysis tools accept BOX BOUNDS without explicit boundary flags.
(work / "unspecified").write_text(dump.replace(" pp pp pp", ""))
# The first job must still complete if the second frame fails lookup.
(work / "unknown").write_text(dump.replace("51 1 0.35", "4000000000 1 0.35"))
# Second frame has D=17, H=18 and A=0 in a 20-unit cell. Only the
# minimum-image angle accepts this bond. The first is an interior control.
crossing = (dump.replace("11 1 0.05 ", "11 1 0.85 ")
                .replace("29 1 0.1 ", "29 1 0.9 ")
                .replace("51 1 0.35 ", "51 1 0 "))
(work / "crossing").write_text(crossing)
for workers in (1, 4):
    for binary, frames in [("TraceHBonds", [0, 1]), ("TraceHBondsLegacy", [0])]:
        folder = work / f"{workers}-{binary}-crossing"
        folder.mkdir()
        result = subprocess.run(
            [build / "src" / binary, "-i", "../atoms", "-m", "../mol",
             "-t", "../crossing", "-H", "hydrogen", "-A", "acceptor",
             "-r", "2.5", "-a", "90", "-p", "HBonds", "-s", ".dat",
             "--sizehist", "--list", "--angles"], cwd=folder, timeout=15,
            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
            capture_output=True, text=True)
        (folder / "log").write_text(result.stdout + result.stderr)
        assert result.returncode == 0 and not result.stderr, folder
        rows = (folder / "HBonds-list.dat").read_text().splitlines()
        assert sorted(int(row.split()[0]) for row in rows) == frames, folder
        angles = (folder / "HBonds-angles.dat").read_text().split()
        assert list(map(float, angles)) == [180] * len(frames), folder
    hb = ["-H", "hydrogen", "-A", "acceptor", "-r", "2.5", "-a", "90",
          "-p", "HBonds", "-s", ".dat", "--sizehist", "--list"]
    for binary, options in [
        ("FreeVolume", ["--atom-radii", "../map", "--max-samples", "10000"]),
        ("TraceHBonds", hb),
        ("TraceHBondsLegacy", hb),
    ]:
        for case in ("valid", "unspecified", "unknown"):
            folder = work / f"{workers}-{binary}-{case}"
            folder.mkdir()
            result = subprocess.run(
                [build / "src" / binary, "-i", "../atoms", "-m", "../mol",
                 "-t", "../" + case, *options], cwd=folder, timeout=15,
                env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                capture_output=True, text=True)
            (folder / "log").write_text(result.stdout + result.stderr)
            if case == "unknown":
                assert result.returncode == (0 if binary == "TraceHBondsLegacy" else 1), folder
                assert "Unknown LAMMPS atom ID 4000000000" in result.stderr, folder
                assert not list(folder.glob("HBonds*.dat")), folder
            else:
                assert result.returncode == 0, folder
            if binary == "FreeVolume":
                assert "Frame 1: Free-volume found" in result.stdout, folder
                assert ("Frame 2: Free-volume found" in result.stdout) == (case != "unknown"), folder
            elif case != "unknown":
                assert (folder / "HBonds-list.dat").read_text().split() == [
                    "0", "Molecule1", "Atom11", "Molecule2", "Atom29", "Molecule3", "Atom51"
                ], folder
    # Do not publish a partially filled direct snapshot, even after a valid frame.
    for name, malformed, diagnostic in [
        ("duplicate", dump.replace("51 1 0.35", "11 1 0.35"), "Duplicate LAMMPS atom ID"),
        ("missing", dump.replace("ATOMS\n3\n", "ATOMS\n2\n"), "atom count does not match"),
        ("truncated", dump.rsplit("29 1 0.1", 1)[0], "Incomplete LAMMPS coordinate row"),
    ]:
        folder = work / f"{workers}-{name}"
        folder.mkdir()
        (folder / "dump").write_text(malformed)
        result = subprocess.run(
            [build / "src/FreeVolume", "--atom-radii", "../map", "--max-samples", "10000",
             "-i", "../atoms", "-m", "../mol", "-t", "dump"], cwd=folder, timeout=15,
            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
            capture_output=True, text=True)
        (folder / "log").write_text(result.stdout + result.stderr)
        assert result.returncode == 1 and diagnostic in result.stderr, folder
        assert result.stdout.count("Free-volume found") == (0 if name == "missing" else 1), folder
print("Sparse topology, shuffled frames and invalid snapshot checks passed")
