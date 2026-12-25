"""R26. Compare signature-detected input with plain fixtures and reject incomplete streams."""
import json
import os
from pathlib import Path
import random
import subprocess
import sys

build, run, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
ids = run / "ids"
enabled = "TRACE_ZSTD:INTERNAL=ON" in (build / "CMakeCache.txt").read_text().splitlines()
dump = (ids / "valid").read_bytes()
lam = ["-i", "atoms", "-m", "mol", "-t", "dump"]
hb = ["--list", "-p", "hb", "-s", ".dat", "-r", "2.5", "-a", "90"]
volume = ["--atom-radii", ids / "map", "--max-samples", "17", "--json", "cells.json"]
pairs = ["--bin-width", "1", "--rmax", "4"]
arc = Path(__file__).with_name("arc_snapshot.arc").read_bytes()
mdf = b"""@molecule Molecule
XXXX_1:D O don ? 0 0 0 1 0 8 1 0 H A
XXXX_1:H H hyd ? 0 0 0 1 0 8 1 0 D
XXXX_1:A O acc ? 0 0 0 1 0 8 1 0 D
"""
inputs = {"atoms": (ids / "atoms").read_bytes(), "mol": (ids / "mol").read_bytes(),
          "dump": dump, "box.arc": arc, "box.mdf": mdf}


def encode(data):
    return subprocess.check_output(["zstd", "-qc", "--check"], input=data, timeout=10)


def invoke(label, binary, options, files, error=None):
    folder = work / f"{label}-{binary}-{workers}"
    folder.mkdir()
    for name, data in files.items():
        (folder / name).write_bytes(data)
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers), LD_PRELOAD=str(run / "probes/seed.so"))
    result = subprocess.run([build / "src" / binary, *options], cwd=folder, env=env,
                            capture_output=True, text=True, timeout=15)
    (folder / "stdout").write_text(result.stdout)
    (folder / "stderr").write_text(result.stderr)
    status = int(error is not None and binary != "TraceHBondsLegacy")
    assert result.returncode == status, (folder, result)
    if error:
        assert error in result.stderr, (folder, result.stderr)
        assert not (folder / "hb-list.dat").exists() and not (folder / "cells.json").exists()
        assert not list(folder.glob(".freevolume-*"))
        return result
    if binary.startswith("TraceHBonds"):
        assert not result.stderr, (folder, result.stderr)
    if binary == "FreeVolume":
        return sorted(json.loads((folder / "cells.json").read_bytes()), key=lambda obj: obj["frame"])
    if binary == "PairDist":
        assert "# Selected" in result.stdout
        return result.stdout
    if binary == "MolAssign":
        return [(folder / name).read_bytes() for name in ("out.data", "out.dump", "out.map")]
    return sorted((folder / "hb-list.dat").read_bytes().splitlines())


workers = 1
magic = bytes.fromhex("28 b5 2f fd")
if not enabled:
    invoke("disabled", "FreeVolume", lam + volume, dict(inputs, dump=magic),
           "lacks Zstd support for input dump")
    print("Verified disabled Zstd input rejection")
    sys.exit(0)

compressed = {name: encode(data) for name, data in inputs.items()}
packed = compressed["dump"]
arc_args = ["-i", "box.arc", "-H", "hyd", "-A", "acc", *hb]
bond_args = lam + ["-H", "hydrogen", "-A", "acceptor", *hb]
rewrite = lam + ["--output-data", "out.data", "--output-trajectory", "out.dump",
                 "--output-map", "out.map"]
for name, options, reason in [("box.mdf", arc_args, "MDF input stream failure"),
                              ("mol", bond_args, "Molecule input stream failure"),
                              ("atoms", bond_args, "LAMMPS data stream failure")]:
    short = {**compressed, name: compressed[name][:-1]}
    line = len(inputs[name].splitlines()) + 1
    invoke("short-" + name, "TraceHBonds", options, short, f"{name}:{line}: {reason}")

car = {"box.car.zst": compressed["box.arc"], "box.mdf.zst": compressed["box.mdf"]}
assert invoke("car", "TraceHBonds", ["-i", "box.car.zst", *arc_args[2:]], car) == invoke(
    "arc", "TraceHBonds", arc_args, inputs)

for workers in (1, 4):
    for binary, options, label in [
        ("TraceHBonds", bond_args, "lam"),
        ("TraceHBondsLegacy", bond_args, "lam"),
        ("TraceHBonds", arc_args, "arc"),
        ("TraceHBondsLegacy", arc_args, "arc"),
        ("FreeVolume", lam + volume, "cell"),
        ("PairDist", lam + pairs, "pairs"),
        ("MolAssign", rewrite, "rewrite"),
    ]:
        plain = invoke("plain-" + label, binary, options, inputs)
        assert plain and invoke("zstd-" + label, binary, options, compressed) == plain, (binary, label)

    short = dict(compressed, dump=packed[:-1])
    location = "frame 3, frame line 1: input stream failure or incomplete compressed data (file line 25)"
    for binary, options in [("TraceHBonds", bond_args), ("TraceHBondsLegacy", bond_args),
                            ("FreeVolume", lam + volume), ("PairDist", lam + pairs),
                            ("MolAssign", rewrite)]:
        failure = invoke("trailer", binary, options, short, location)
        if binary == "FreeVolume":
            assert failure.stdout.count("Free-volume found") == 2 and "partial" in failure.stderr

    invoke("arc-short", "TraceHBonds", arc_args,
           {**compressed, "box.arc": compressed["box.arc"][:-1]}, "file line 15")
    for label, data in [("checksum", packed[:-1] + bytes([packed[-1] ^ 1])),
                        ("header", magic), ("block", packed[:len(packed)//2]),
                        ("garbage", packed + b"garbage")]:
        result = invoke(label, "FreeVolume", lam + volume, dict(compressed, dump=data),
                        "Error reading dump, frame ")
        assert "file line " in result.stderr
        if label in ("checksum", "garbage"):
            assert "Decoder error: Zstd: " in result.stderr
        if label == "garbage":
            assert "Error reading dump, " + location in result.stderr.splitlines()

# A compressed member can end inside a record. Exercise repeated input refills
# and a final line without a newline using a long ignored dump column.
extra = random.Random(26).randbytes(200000).hex().encode()
large = dump.rstrip() + b" " + extra
joined = encode(large[:7]) + encode(large[7:])
assert len(joined) > 131075
assert invoke("joined", "PairDist", lam + pairs, dict(compressed, dump=joined)) == invoke(
    "expected", "PairDist", lam + pairs, inputs)
print("Verified Zstd LAMMPS, ARC/MDF, concatenation, checksum errors, truncation and worker draining")
