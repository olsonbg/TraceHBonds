"""Linux FV09 comparison: FV07 binary, current binary, seed shim, fresh output."""
import json
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import time

reference, current, shim, out = (Path(x).resolve() for x in sys.argv[1:])
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
out.mkdir()
assert shim.is_file()


def run(binary, directory, workers, rule, pockets, seeded):
    directory.mkdir()
    args = [binary, "--verbose", "--atom-radii", root / "examples/PIB.radii",
            "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
            "-t", pib / "dump-000000-2timesteps.lammpstrj.gz", "--cell-stopping", rule]
    if pockets:
        args.extend(["--analyze-pockets", "--max-samples", "20000"])
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers))
    env.pop("LD_PRELOAD", None)
    if seeded:
        env["LD_PRELOAD"] = str(shim)
    with (directory / "log").open("w") as log:
        start = time.monotonic()
        with subprocess.Popen(args, cwd=directory, env=env, stdout=log,
                              stderr=subprocess.STDOUT) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.monotonic() - start
    assert proc.returncode == 0, directory
    text = (directory / "log").read_text()
    assert f"Starting {workers} threads" in text
    frames = sorted(re.findall(r"Frame (\d+): Free-volume found (\d+) times out of (\d+) samples", text))
    assert [f[0] for f in frames] == ["1", "2"], directory
    payload = []
    for path in sorted(directory.glob("*.json")):
        frame, = json.loads(path.read_text())
        if binary == current:
            assert frame.pop("cell stopping") == rule
            assert frame.pop("cell status") == ("capped" if "sampling" in frame else "converged")
            assert frame.pop("pocket resolution") == "unverified"
        payload.append(frame)
    assert len(payload) == (2 if pockets else 0)
    print(directory.name, elapsed, usage.ru_maxrss, frames, flush=True)
    return (frames, payload), (elapsed, usage.ru_maxrss)


for workers in (1, 4):
    for rule in ("legacy", "confidence"):
        for pockets in (False, True):
            case = f"{workers}-{rule}-{'pockets' if pockets else 'cell'}"
            values = {"before": [], "after": []}
            builds = [("before", reference), ("after", current)]
            for trial in range(4):
                for label, binary in (builds if trial % 2 == 0 else reversed(builds)):
                    data, stats = run(binary, out / f"{case}-{trial}-{label}",
                                      workers, rule, pockets, trial == 0)
                    if trial:
                        values[label].append(stats)
                    elif label == "before":
                        expected = data
                    else:
                        assert data == expected, case
            for label, samples in values.items():
                seconds, rss = zip(*samples)
                print("median", case, label, round(median(seconds), 3), median(rss), flush=True)
