"""UX02. Force open and buffered write failures using the CI LAMMPS fixture."""
from contextlib import nullcontext
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys

build, ids, work = (Path(p).resolve() for p in sys.argv[1:])
work.mkdir()
dump = work / "dump"
dump.write_bytes((ids / "valid").read_bytes() * 3)
common = ["-i", ids / "atoms", "-m", ids / "mol", "-t", dump, "--verbose"]
hb = ["-H", "hydrogen", "-A", "acceptor", "-r", "2.5", "-a", "90"]
names = ["-p", "hb", "-s", ".dat"]
fv = ["--atom-radii", ids / "map", "--max-samples", "17", "--analyze-pockets"]


def short_write():
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (1, 1))


def run(name, args, error, *, tool="TraceHBonds", block=None, limit=False, full=False):
    folder = work / f"{workers}-{name}"
    folder.mkdir()
    if block:
        (folder / block).mkdir()
    with (open("/dev/full", "wb") if full else nullcontext(subprocess.PIPE)) as out:
        result = subprocess.run([build / "src" / tool, *common, *args], cwd=folder,
                                env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                                stdout=out, stderr=subprocess.PIPE, text=True, timeout=20,
                                preexec_fn=short_write if limit else None)
    if not full:
        (folder / "stdout").write_text(result.stdout)
    (folder / "stderr").write_text(result.stderr)
    assert result.returncode == int(bool(error)), (folder, result.stderr)
    assert error in result.stderr, (folder, result.stderr)
    return folder


for workers in (1, 4):
    for i, options in enumerate([names[:2], names[2:], ["-p", "", *names[2:]], [*names[:2], "-s", ""]]):
        folder = run(f"missing{i}", [*hb, *options, "--list"], "prefix (-p) and suffix (-s)")
        assert "Starting " not in (folder / "stdout").read_text()
        assert not list(folder.glob("hb*"))

    missing = [*hb, "-p", "absent/hb", "-s", ".dat", "--list"]
    run("parent", missing, "absent/hb-list.dat")
    run("legacy", missing, "", tool="TraceHBondsLegacy")
    for label in ("list", "angles", "lengths", "lifetimes", "NN-AllFrames", "NN-Combined", "NN-only",
                  "size", "structure"):
        path = {"size": "hb3.dat", "structure": "hb-Structure3.dat"}.get(label, f"hb-{label}.dat")
        args = [*hb, *names, "--all", "--jsonall", "--frames", "3-6"]
        folder = run(label, args, path, block=path)
        assert f"Saved {path}" not in (folder / "stdout").read_text()
        if label in ("size", "structure"):
            assert "frame 3" in (folder / "stderr").read_text()
        assert (folder / "hb-Structure6.dat").is_file()

    short = run("short", [*hb, *names, "--list"], "hb-list.dat", limit=True)
    assert "Saved hb-list.dat" not in (short / "stdout").read_text()
    empty = run("empty", [*hb, *names, "--list", "--frames", "2"], "")
    assert "No hydrogen bonds found" in (empty / "stdout").read_text()
    assert not (empty / "hb-list.dat").exists()

    blocked = "fv-FreeVolume3.json"
    folder = run("pockets", [*fv, "--frames", "2-6"], blocked, tool="FreeVolume", block=blocked)
    err = (folder / "stderr").read_text()
    assert "for frame 3" in err and "Trajectory read failed" not in err
    for n in (2, 4, 5, 6):
        assert json.loads((folder / f"fv-FreeVolume{n}.json").read_text())[0]["sampling"]["samples"] == 17
    short = run("short-pockets", fv, "write or close", tool="FreeVolume", limit=True)
    for n in range(1, 7):
        assert f"fv-FreeVolume{n}.json" in (short / "stderr").read_text()
    run("stdout", fv[:-1], "standard output", tool="FreeVolume", full=True)

print("Analysis output failures, worker completion and zero bonds passed with one and four workers")
