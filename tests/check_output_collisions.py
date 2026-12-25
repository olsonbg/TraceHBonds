"""UX03. Reuse paths deliberately and check contents after each failure."""
import gzip
import json
import os
from pathlib import Path
import resource
import signal
import subprocess
import sys

build, ids, work = (Path(p).resolve() for p in sys.argv[1:])
work.mkdir()
common = ["-i", ids / "atoms", "-m", ids / "mol", "-t", ids / "valid"]
hb = ["TraceHBonds", *common, "-H", "hydrogen", "-A", "acceptor", "-r", "2.5",
      "-a", "90", "-p", "hb", "-s", ".dat", "--list"]
fv = ["FreeVolume", *common, "--atom-radii", ids / "map", "--max-samples", "17"]
old = b"earlier result\n"


def replace_arg(args, option, value):
    updated = args.copy()
    updated[updated.index(option) + 1] = value
    return updated


def run(args, error="", limit=None):
    def restrict():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))

    result = subprocess.run([build / "src" / args[0], *args[1:]], cwd=folder,
                            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                            capture_output=True, text=True, timeout=20,
                            preexec_fn=restrict if limit else None)
    assert result.returncode == int(bool(error)) and error in result.stderr, (args, result.stderr)
    assert not list(folder.glob(".tracecore-*"))
    return result.stderr


for workers in (1, 4):
    folder = work / str(workers)
    folder.mkdir()
    listing = folder / "hb-list.dat"
    listing.write_bytes(old)
    run(hb, "--overwrite")
    run([*hb, "--over"], "in full")
    for extra in ([], ["--overwrite"]):
        run([*hb, "--frames", "2", *extra], "stale")
    run([*hb, "--overwrite"], listing.name, 1)
    assert listing.read_bytes() == old
    run([*hb, "--overwrite"])
    assert listing.stat().st_size and listing.read_bytes() != old
    listing.write_bytes((ids / "valid").read_bytes())
    run([*replace_arg(hb, "-t", listing), "--overwrite"], "input file")
    assert listing.read_bytes() == (ids / "valid").read_bytes()

    stale = ["hb2.dat", "hb-Structure2.dat", "hb-lifetimes.dat", "hb-lengths.dat",
             "hb-angles.dat", "hb-NN-only.dat", "hb-NN-Combined.dat", "hb-NN-AllFrames.dat"]
    for path in stale:
        (folder / path).write_bytes(old)
    err = run([*hb, "--all", "--jsonall", "--frames", "2", "--overwrite"], "stale")
    assert all(path in err and (folder / path).read_bytes() == old for path in stale)

    pocket = folder / "fv-FreeVolume1.json"
    pocket.write_bytes(old)
    pockets = [*fv, "--analyze-pockets", "--frames", "1"]
    run(pockets, pocket.name)
    run([*pockets, "--overwrite"], pocket.name, 1)
    assert pocket.read_bytes() == old
    run([*pockets, "--overwrite"])
    assert json.loads(pocket.read_bytes())[0]["sampling"]["samples"] == 17

    cells = folder / "cells.json.gz"
    cells.write_bytes(old)
    combined = [*fv, "--json", cells]
    run(combined, cells.name)
    run([*combined, "--overwrite"], cells.name, 1)
    assert cells.read_bytes() == old
    run([*combined, "--overwrite"])
    assert len(json.loads(gzip.decompress(cells.read_bytes()))) == 2
    malformed = folder / "broken.dump"
    malformed.write_bytes((ids / "valid").read_bytes() + b"ITEM: TIMESTEP\n")
    saved = cells.read_bytes()
    run([*replace_arg(combined, "-t", malformed), "--overwrite"], malformed.name)
    assert cells.read_bytes() == saved
    radii = folder / "radii"
    radii.write_bytes((ids / "map").read_bytes())
    run([*replace_arg(fv, "--atom-radii", radii), "--json", radii, "--overwrite"], "input file")
    assert radii.read_bytes() == (ids / "map").read_bytes()
    for name, link in (("sym", os.symlink), ("hard", os.link)):
        link(cells, folder / name)
        run([*fv, "--json", name, "--overwrite"], "without links")

paths = ["out.dump", "out.data", "out.map"]
ma = ["MolAssign", *common, "--output-trajectory", paths[0],
      "--output-data", paths[1], "--output-map", paths[2]]
for i, path in enumerate([*paths, "./out.data", "absent/map"]):
    folder = work / f"conflict{i}"
    folder.mkdir()
    if path in paths:
        (folder / path).write_bytes(old)
        run(ma, path)
        assert list(folder.iterdir()) == [folder / path] and (folder / path).read_bytes() == old
    else:
        run([*ma[:-1], path], path)
        assert not list(folder.iterdir())

# Recover from a collision without removing or replacing the earlier result.
folder = work / "conflict2"
run(replace_arg(ma, "--output-map", "retry.map"))
assert (folder / "out.map").read_bytes() == old
assert (folder / "retry.map").read_text().splitlines() == [
    "# AtomID MoleculeID", "11 1", "29 2", "51 3"]
assert "51 3 3 " in (folder / "out.data").read_text()
assert (folder / "out.dump").read_text().count("\n51 3 ") == 2

folder = work / "late"
folder.mkdir()
data = folder / "padded"
data.write_bytes(b"x" * 1024 + (ids / "atoms").read_bytes())
err = run(replace_arg(ma, "-i", data), "Earlier output", 512)
assert all(path in err for path in paths[:2]) and not (folder / paths[2]).exists()
print("Collision, stale output, input protection and late write checks passed")
