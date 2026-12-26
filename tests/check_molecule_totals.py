"""UX08. Count the full topology once, independently of frames and selections."""
import os
from pathlib import Path
import subprocess
import sys

build, ids, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
# Three data molecules (two zero IDs), two bond components, one range ID.
(work / "atoms").write_text((ids / "atoms").read_text().replace("51 1 3", "51 37 3")
                            .replace("11 1 1", "11 0 1").replace("29 1 2", "29 0 2"))
(work / "ranges").write_text("1 11 11\n1 29 29\n1 51 51\n")
(work / "gap").write_text("1 11 11\n")
cases = [
    (["--molecules-from-file", "../ranges"], 1),
    (["--molecules", "../ranges"], 1),
    (["-m", "../ranges"], 1),
    (["--molecules-from-ids"], 3),
    (["--use-molecule-ids"], 3),
    (["--molecules-from-bonds"], 2),
    (["--molecules-from-file", "../gap"], None),
    (["--molecules-from-ids", "--use-molecule-ids"], None),
    (["--molecules-from-file", "../ranges", "--molecules-from-bonds"], None),
    (["--molecules-from-"], None),
]
for tool, options in [
    ("TraceHBonds", ["-H", "hydrogen", "-A", "acceptor", "-r", "2.5", "-a", "90",
                     "-p", "hb", "-s", ".dat", "--list"]),
    ("FreeVolume", ["--atom-radii", ids / "map", "--max-samples", "17"]),
    ("PairDist", ["--bin-width", "1", "--rmax", "4"]),
    ("MolAssign", ["--select-molecule", "1", "--output-trajectory", "selected"]),
]:
    for index, (source, expected) in enumerate(cases):
        folder = work / f"{tool}-{index}"
        folder.mkdir()
        result = subprocess.run([build / "src" / tool, "-i", "../atoms", "-t", ids / "valid",
                                 *options, *source], cwd=folder, capture_output=True, text=True,
                                env=dict(os.environ, SLURM_CPUS_PER_TASK="1"), timeout=15)
        assert result.returncode == int(expected is None), result
        assert "Molecules:" not in result.stdout, result
        totals = [s for s in result.stderr.splitlines() if s.startswith("Molecules:")]
        assert totals == ([] if expected is None else [f"Molecules: {expected}"]), result
print("Verified molecule totals, aliases and invalid sources across four tools")
