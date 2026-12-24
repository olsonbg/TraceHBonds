"""Linux FV15 benchmark. Supply FV09, FV10 and current Release directories,
seed.so, the full 501-frame PIB trajectory and a fresh output directory."""
import json
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import time

reference, before, after, shim, trajectory, work = (Path(a).resolve() for a in sys.argv[1:])
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
assert shim.is_file() and trajectory.is_file()
work.mkdir()
ids = set(range(1, 502))


def run(build, label, workers, rule, trial):
    folder = work / f"{rule}-{workers}-{label}-{trial}"
    folder.mkdir()
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers))
    env.pop("LD_PRELOAD", None)
    if trial == "seeded":
        env["LD_PRELOAD"] = str(shim)
    args = [build / "src/FreeVolume", "--verbose", "--atom-radii", root / "examples/PIB.radii",
            "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
            "-t", trajectory, "--cell-stopping", rule]
    print("start", folder.name, flush=True)
    with (folder / "stdout").open("w") as out, (folder / "stderr").open("w") as err:
        start = time.monotonic()
        with subprocess.Popen(args, cwd=folder, env=env, stdout=out, stderr=err) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        wall = time.monotonic() - start
    assert proc.returncode == 0 and not list(folder.glob("*.json")), folder
    output = (folder / "stdout").read_text()
    assert f"Starting {workers} threads." in output and "Frames Read: 501" in output, folder
    assert not re.search(r"^FV_", (folder / "stderr").read_text(), re.M), folder
    samples = re.findall(r"Frame (\d+): Free-volume found (\d+) times out of (\d+) samples -- (\S+)%", output)
    stops = re.findall(rf"Frame (\d+): FFV (converged|capped) \({rule}\)", output)
    states = {int(i): state for i, state in stops}
    assert len(samples) == len(stops) == len(ids) and states.keys() == ids, folder
    rows = {int(i): (int(h), int(n), ffv, states[int(i)]) for i, h, n, ffv in samples}
    assert rows.keys() == ids, folder
    stats = dict(wall_s=wall, fps=len(ids)/wall, rss_kib=usage.ru_maxrss,
                 draws=sum(row[1] for row in rows.values()), hits=sum(row[0] for row in rows.values()),
                 capped=sum(state == "capped" for state in states.values()))
    print(folder.name, json.dumps(stats), flush=True)
    return rows, stats


cases = [("FV10", before, 1), ("current", after, 1), ("FV10", before, 4), ("current", after, 4)]
for rule in ("legacy", "confidence"):
    expected, _ = run(reference, "FV09", 1, rule, "seeded")
    reports = {case: [] for case in cases}
    for trial in ("seeded", 1, 2, 3):
        for case in (cases[::-1] if trial in ("seeded", 2) else cases):
            label, build, workers = case
            rows, stats = run(build, label, workers, rule, trial)
            if trial == "seeded":
                for i in sorted(ids):
                    assert rows[i] == expected[i], (rule, label, workers, i, rows[i], expected[i])
            else:
                reports[case].append(stats)
    for (label, _, workers), trials in reports.items():
        print("median", rule, label, workers,
              json.dumps({k: median(t[k] for t in trials) for k in trials[0]}), flush=True)
