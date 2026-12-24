"""Linux PIB benchmark for ordinary and instrumented Release builds."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import time

parser = argparse.ArgumentParser(description=__doc__)
for name in ("ordinary", "profile", "work"):
    parser.add_argument(name, type=Path)
parser.add_argument("reference", type=Path, nargs="?")
parser.add_argument("--samples", type=int, choices=(20000, 80000), default=20000)
args = parser.parse_args()
ordinary, profile, work = args.ordinary.resolve(), args.profile.resolve(), args.work.resolve()
builds = {"ordinary": ordinary, "profile": profile}
if args.reference:
    builds = {"reference": args.reference.resolve(), **builds}
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
limit = args.samples
work.mkdir()


def run(label, build, workers, trial):
    directory = work / f"{workers}-{trial}-{label}"
    directory.mkdir()
    args = [build / "src/FreeVolume", "--verbose", "--max-samples", str(limit),
            "--atom-radii", root / "examples/PIB.radii", "-i", pib / "4000000-final.data",
            "-m", pib / "molecules.txt", "-t", pib / "dump-000000-2timesteps.lammpstrj.gz"]
    # Allow comparisons against binaries predating opt-in analysis.
    help_text = subprocess.run([args[0], "--help"], capture_output=True).stdout
    if b"--analyze-pockets" in help_text:
        args.append("--analyze-pockets")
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
        # Occupancy can converge at any full checkpoint after its first batch.
        totals = [limit] if "sampling" in data else range(20000, limit + 1, 10000)
        possible = [n for n in totals if math.isclose(
            data["fractional free volume"], sites / n, rel_tol=1e-5)]
        assert possible
        assert all(len(g["locations"]) == g["count"] and math.isfinite(g["volume"])
                   and g["volume"] >= 0 for g in groups)
        if rows:
            row = next(r for r in rows if int(r["frame"]) == frame)
            # Occupancy starts at 2.0. Integration can converge at its first batch.
            integrated = [g["count"] for g in groups if g["count"] > 2]
            assert int(row["samples"]) in possible and int(row["sites"]) == sites
            assert int(row["capped"]) == ("sampling" in data)
            assert int(row["capped_groups"]) == sum("sampling" in g for g in groups)
            assert int(row["largest"]) == max((g["count"] for g in groups), default=0)
            assert 0 <= int(row["pair_checks"]) <= sites * (sites - 1) // 2
            # A blocked point needs at least one check. Empty neighborhoods need none.
            assert int(row["samples"]) - sites <= int(row["atom_checks"]) <= int(row["samples"]) * 18772
            draws = int(row["integration_samples"])
            assert draws % 10000 == 0 and 10000 * len(integrated) <= draws <= limit * len(integrated)
            # Empty integration bins can skip every site. Each hit needs a check.
            hits = sum(g["sampling"]["hits"] for g in groups if "sampling" in g)
            assert hits <= int(row["site_checks"]) <= limit * sum(integrated)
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
