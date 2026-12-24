"""Compare Linux peak RSS and seeded whole-cell results on the long PIB dump."""
import os
from pathlib import Path
import re
import subprocess
import sys

reference, current, shim, work = (Path(arg).resolve() for arg in sys.argv[1:])
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
assert shim.is_file()
work.mkdir()
expected = None
for workers in (1, 4):
    for label, build in (("before", reference), ("after", current)):
        folder = work / f"{workers}-{label}"
        folder.mkdir()
        command = [build / "src/FreeVolume", "--verbose", "--max-samples", "10000",
                   "--atom-radii", root / "examples/PIB.radii", "-i", pib / "4000000-final.data",
                   "-m", pib / "molecules.txt", "-t", pib / "dump-000000.lammpstrj.xz"]
        env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers), LD_PRELOAD=str(shim))
        with (folder / "stdout").open("w") as out, (folder / "stderr").open("w") as err:
            with subprocess.Popen(command, cwd=folder, env=env, stdout=out, stderr=err) as proc:
                _, status, usage = os.wait4(proc.pid, 0)
                proc.returncode = os.waitstatus_to_exitcode(status)
        assert proc.returncode == 0, folder
        log = (folder / "stdout").read_text()
        assert f"Starting {workers} threads." in log and not list(folder.glob("*.json"))
        rows = sorted(re.findall(r"Frame (\d+): Free-volume found (\d+) times out of 10000 samples -- (\S+)%", log))
        assert len(rows) == 501 and {int(r[0]) for r in rows} == set(range(1, 502)), folder
        assert log.count("FFV capped (legacy)") == len(rows)
        if expected is None:
            expected = rows
        assert rows == expected, folder
        print(folder.name, len(rows), "frames", usage.ru_maxrss, "KiB", flush=True)
