"""R17. Use the inputs from check_lammps_ids.py and a new results directory."""
import bz2
import gzip
import lzma
import os
from pathlib import Path
import subprocess
import sys

build, ids, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
dump = (ids / "valid").read_bytes()
first = dump[:dump.index(b"ITEM: TIMESTEP", 1)]
cases = {
    "timestep": b"ITEM: TIMESTEP\nbad\n",
    "truncated": b"ITEM: TIMESTEP\n1\n",
    "count": first.replace(b"ATOMS\n3", b"ATOMS\n3bad"),
    "bounds": first.replace(b"-10 10", b"0 nan"),
    "missing-box": first[:first.index(b"ITEM: BOX")] + first[first.index(b"ITEM: ATOMS"):],
    "duplicate-box": first.replace(b"ITEM: ATOMS", b"ITEM: BOX BOUNDS\nITEM: ATOMS"),
    "coordinates": first.replace(b"-6 -10", b"nan -10"),
    "trailing": b"unexpected line\n",
}


def check(path, workers, mode, success, reports):
    folder = work / f"{path.name}-{workers}-{mode}"
    folder.mkdir()
    volume = mode == "FreeVolume"
    args = [build / "src" / ("FreeVolume" if volume else "TraceHBonds"),
            "-i", ids / "atoms", "-m", ids / "mol", "-t", path]
    if path.suffix == ".arc":
        args = [build / "src/TraceHBonds", "-i", path, "--list", "-p", "hb", "-s", ".dat",
                "-a", "90", "-r", "2.5", "-H", "h1o", "-A", "o2h", "-A", "o1="]
        if mode == "retained":
            args.append("--sizehist")
    elif volume:
        args += ["--atom-radii", ids / "map", "--max-samples", "10000"]
    else:
        args += ["--list", "-p", "hb", "-s", ".dat", "-H", "hydrogen", "-A", "acceptor",
                 "-a", "90", "-r", "2.5"]
        if mode == "retained":
            args.append("--sizehist")
    with (folder / "stdout").open("w") as out, (folder / "stderr").open("w") as err:
        run = subprocess.run(args, cwd=folder, timeout=15, stdout=out, stderr=err,
                             env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)))
    stdout, stderr = ((folder / name).read_text() for name in ("stdout", "stderr"))
    # Only dedicated FreeVolume currently propagates the coordinator's status.
    assert run.returncode == int(volume and not success), folder
    if success:
        assert "Error reading" not in stderr, folder
    else:
        assert f"Error reading {path}, frame " in stderr, folder
        if reports is not None:
            assert f"frame {reports + 1}," in stderr, folder
    if volume:
        actual = stdout.count("Free-volume found")
        assert (actual == reports if reports is not None else actual <= 2), folder
        assert ("results are partial" in stderr) == (not success and actual > 0), folder
    elif success:
        assert len((folder / "hb-list.dat").read_text().splitlines()) == 1, folder
    else:
        assert not list(folder.glob("hb*")), folder


def exercise(name, data, success=False, reports=0):
    path = work / name
    path.write_bytes(data)
    for workers in (1, 4):
        for mode in ("temporary", "retained", "FreeVolume"):
            check(path, workers, mode, success, reports)


exercise("empty", b"")
exercise("no-newline", dump.rstrip(), True, 2)
for name, bad in cases.items():
    exercise(name, bad)
    exercise(name + "-later", first + bad, reports=1)
for codec in (gzip, bz2, lzma):
    compressed = codec.compress(dump)
    exercise(codec.__name__, compressed, True, 2)
    # Decoders can buffer different numbers of complete frames before failure.
    exercise(codec.__name__ + "-short", compressed[:-1], reports=None)

base = Path(__file__).resolve().parents[1] / "datafiles/KnownGoodResults/data/D4out-NPT331-singleframe"
xz = base.with_suffix(".arc.xz").read_bytes()
mdf = lzma.decompress(base.with_suffix(".mdf.xz").read_bytes())
for name, data, reports in [
    ("empty.arc", b"", 0),
    ("header.arc", b"!DATE incomplete\n", 0),
    ("header-later.arc", lzma.decompress(xz) + b"!DATE incomplete\n", 1),
    ("short.arc", xz[:-1], None),
]:
    path = work / name
    path.write_bytes(data)
    path.with_suffix(".mdf").write_bytes(mdf)
    for workers in (1, 4):
        for mode in ("temporary", "retained"):
            check(path, workers, mode, False, reports)
print("LAMMPS and ARC header, EOF, queue output and compressed stream checks passed")
