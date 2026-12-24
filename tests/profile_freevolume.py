"""Linux PIB benchmark for ordinary and instrumented Release builds."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import time

if len(sys.argv) not in (4, 5):
    sys.exit("Usage: profile_freevolume.py ORDINARY PROFILE NEW_DIRECTORY [REFERENCE]")
ordinary, profile, work = (Path(arg).resolve() for arg in sys.argv[1:4])
builds = {"ordinary": ordinary, "profile": profile}
if len(sys.argv) == 5:
    builds = {"reference": Path(sys.argv[4]).resolve(), **builds}
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
limit = 20000
work.mkdir()


def run(label, build, workers, trial):
    directory = work / f"{workers}-{trial}-{label}"
    directory.mkdir()
    args = [build / "src/FreeVolume", "--verbose", "--max-samples", str(limit),
            "--atom-radii", root / "examples/PIB.radii", "-i", pib / "4000000-final.data",
            "-m", pib / "molecules.txt", "-t", pib / "dump-000000-2timesteps.lammpstrj.gz"]
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers))
    env.pop("LD_PRELOAD", None)
    with (directory / "stdout").open("w") as out, (directory / "stderr").open("w") as err:
        start = time.monotonic()
        with subprocess.Popen(args, cwd=directory, env=env, stdout=out, stderr=err) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            wall = time.monotonic() - start
            proc.returncode = os.waitstatus_to_exitcode(status)
            assert proc.returncode == 0, directory
    log = (directory / "stdout").read_text()
    assert f"Starting {workers} threads." in log
    rows = [dict(field.split("=") for field in line.split()[1:])
            for line in (directory / "stderr").read_text().splitlines()
            if line.startswith("FV_PROFILE ")]
    assert sorted(row["frame"] for row in rows) == (["1", "2"] if build == profile else [])
    result = dict(build=label, workers=workers, trial=trial, wall_s=wall,
                  cpu_s=usage.ru_utime + usage.ru_stime, rss_kib=usage.ru_maxrss,
                  above_bound=log.count("Maximum Possible"))
    for frame in (1, 2):
        data, = json.loads((directory / f"fv-FreeVolume{frame}.json").read_text())
        groups = data["freevolume"]
        sites = sum(g["count"] for g in groups)
        assert data["probe"]["size"] == 0.75
        assert math.isclose(data["fractional free volume"], sites / limit, rel_tol=1e-5)
        assert all(len(g["locations"]) == g["count"] and math.isfinite(g["volume"])
                   and g["volume"] >= 0 for g in groups)
        if rows:
            row = next(r for r in rows if int(r["frame"]) == frame)
            # Occupancy starts at 2.0. Integration can converge at its first batch.
            integrated = [g["count"] for g in groups if g["count"] > 2]
            assert int(row["samples"]) == limit and int(row["sites"]) == sites
            assert int(row["capped"]) == ("sampling" in data)
            assert int(row["capped_groups"]) == sum("sampling" in g for g in groups)
            assert int(row["largest"]) == max((g["count"] for g in groups), default=0)
            assert 0 <= int(row["pair_checks"]) <= sites * (sites - 1) // 2
            # A blocked point needs at least one check. Empty neighborhoods need none.
            assert limit - sites <= int(row["atom_checks"]) <= limit * 18772
            draws = int(row["integration_samples"])
            assert draws % 10000 == 0 and 10000 * len(integrated) <= draws <= limit * len(integrated)
            assert draws <= int(row["site_checks"]) <= limit * sum(integrated)
            for key, value in row.items():
                if key == "largest":
                    result[key] = max(result.get(key, 0), int(value))
                elif key != "frame":
                    number = float(value) if key.endswith("_s") else int(value)
                    assert math.isfinite(number) and number >= 0
                    result[key] = result.get(key, 0) + number
    print(json.dumps(result), flush=True)


for count in (1, 4):
    for index in range(6):  # Exclude warm-up trial zero from summaries.
        for name, binary in builds.items():
            run(name, binary, count, index)
