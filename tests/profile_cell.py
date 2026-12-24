"""Linux whole-cell PIB baseline. Pass reference, ordinary and profiled build
directories, the probe check's seed.so and a fresh output directory."""
import gzip
import json
import lzma
import math
import os
from pathlib import Path
import re
from statistics import median
import subprocess
import sys
import time

reference, ordinary, profile, shim, work = (Path(x).resolve() for x in sys.argv[1:])
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
assert shim.is_file()
work.mkdir()
frames = 8
ids = set(range(1, frames + 1))
plain = work / "prefix.dump"
compressed = work / "prefix.dump.gz"
with lzma.open(pib / "dump-000000.lammpstrj.xz") as source, plain.open("wb") as out:
    for _ in range(frames):
        header = [source.readline() for _ in range(9)]
        assert header[0].strip() == b"ITEM: TIMESTEP" and int(header[3]) == 18772
        out.writelines(header)
        for _ in range(18772):
            out.write(source.readline())
compressed.write_bytes(gzip.compress(plain.read_bytes(), compresslevel=6, mtime=0))


def metrics(log, workers, results):
    def rows(label):
        return [dict(field.split("=") for field in line.split()[1:])
                for line in log.splitlines() if line.startswith(label + " ")]

    pool, = rows("FV_POOL")
    assert int(pool["workers"]) == workers
    jobs = rows("FV_JOB")
    assert len(jobs) == frames + 1 and sum(int(j["reader"]) for j in jobs) == 1
    window = float(pool["window_s"])
    busy = sum(float(j["busy_s"]) for j in jobs)
    stats = dict(topology_s=float(pool["topology_s"]), window_s=window,
                 reader_s=sum(float(j["busy_s"]) for j in jobs if j["reader"] == "1"),
                 idle_worker_s=workers * window - busy)
    for label, fields in [("FV_READ", "input_s lookup_s history_s snapshot_s"),
                          ("FV_PROFILE", "grid_s sampling_s atom_checks")]:
        records = rows(label)
        assert len(records) == frames and {int(r["frame"]) for r in records} == ids
        for key in fields.split():
            values = [float(r[key]) for r in records]
            assert all(math.isfinite(v) and v >= 0 for v in values)
            stats[key] = sum(values)
        if label == "FV_PROFILE":
            for row in records:
                hits, draws, _, status = results[int(row["frame"])]
                assert (row["sites"], row["samples"]) == (hits, draws)
                assert int(row["capped"]) == (status == "capped")
                assert "grouping_s" not in row
    assert all(math.isfinite(v) and v >= 0 for v in stats.values())
    return stats


def run(build, workers, rule, trial, trajectory=compressed):
    directory = work / f"{workers}-{rule}-{trial}"
    directory.mkdir()
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers))
    env.pop("LD_PRELOAD", None)
    if isinstance(trial, str):
        env["LD_PRELOAD"] = str(shim)
    args = [build / "src/FreeVolume", "--verbose", "--atom-radii", root / "examples/PIB.radii",
            "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
            "-t", trajectory, "--cell-stopping", rule]
    with (directory / "stdout").open("w") as out, (directory / "stderr").open("w") as err:
        start = time.monotonic()
        with subprocess.Popen(args, cwd=directory, env=env, stdout=out, stderr=err) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        wall = time.monotonic() - start
    assert proc.returncode == 0 and not list(directory.glob("*.json")), directory
    text = (directory / "stdout").read_text()
    log = (directory / "stderr").read_text()
    assert f"Starting {workers} threads." in text
    samples = re.findall(r"Frame (\d+): Free-volume found (\d+) times out of (\d+) samples -- (\S+)%", text)
    stops = re.findall(rf"Frame (\d+): FFV (\w+) \({rule}\)", text)
    assert len(samples) == len(stops) == frames and set(map(int, dict(stops))) == ids, directory
    results = {int(i): (hits, draws, ffv, dict(stops)[i]) for i, hits, draws, ffv in samples}
    assert results.keys() == ids
    report = dict(wall_s=wall, fps=frames / wall, rss_kib=usage.ru_maxrss,
                  draws=sum(int(v[1]) for v in results.values()))
    if build == profile:
        report.update(metrics(log, workers, results))
    else:
        assert not re.search(r"^FV_", log, re.M)
    print(directory.name, json.dumps(report), flush=True)
    return results, report


for rule in ("legacy", "confidence"):
    expected, _ = run(reference, 1, rule, "reference")
    for workers in (1, 4):
        for label, build in [("seeded", ordinary), ("profile", profile)]:
            assert run(build, workers, rule, label)[0] == expected
        if workers == 4:
            assert run(profile, workers, rule, "plain", plain)[0] == expected
        trials = [run(ordinary, workers, rule, i)[1] for i in range(3)]
        print("median", rule, workers, {k: median(t[k] for t in trials) for k in trials[0]}, flush=True)
