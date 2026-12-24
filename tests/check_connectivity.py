"""R12. Run one PIB connectivity series in a fresh directory."""
from pathlib import Path
import os
import subprocess
import sys

exe, work = (Path(arg).resolve() for arg in sys.argv[1:3])
radius, seed, workers = sys.argv[3:6]
limit = sys.argv[6] if len(sys.argv) > 6 else "6400000"
assert limit in ("6400000", "10000000")
pib = Path(__file__).resolve().parents[1] / "datafiles/PIB"
work.mkdir()
control = subprocess.check_output([exe], cwd=work, text=True).splitlines()
assert control[-1].split()[3:] == ["2", "1", "5", "1", "1", "0.666667"]
with (work / "log").open("w") as log:
    subprocess.run([exe, "--verbose", "--max-samples", limit, "--probe-radius", radius,
                    "--atom-radii", pib.parents[1] / "examples/PIB.radii",
                    "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
                    "-t", pib / "dump-000000-2timesteps.lammpstrj.gz"],
                   cwd=work, env=dict(os.environ, SLURM_CPUS_PER_TASK=workers, TEST_SEED=seed),
                   timeout=600, stdout=log, stderr=subprocess.STDOUT, check=True)
assert f"Starting {workers} threads" in (work / "log").read_text()
for frame in (1, 2):
    rows = [line.split() for line in (work / f"frame-{frame}").read_text().splitlines()[1:]]
    checkpoints = [80000] + [200000 << i for i in range(6)]
    if limit == "10000000":
        checkpoints.append(int(limit))
    assert [int(row[0]) for row in rows] == checkpoints
    previous = 0
    for row in rows:
        groups, singles, largest, merges, new = map(int, row[3:8])
        assert previous - merges + new == groups
        assert singles <= groups and 1 <= largest <= int(row[1])
        assert 0 <= float(row[8]) <= 1
        previous = groups
    if float(radius) == 0.75 and seed == "2" and frame == 1:
        # R11 seed 2, frame one, same GCC/libstdc++ draw stream.
        assert [tuple(int(row[i]) for i in (1, 3, 5)) for row in rows[3:5]] == [
            (59816, 351, 55656), (120017, 202, 118254)]
    print(work.name, frame, *rows[-1])
