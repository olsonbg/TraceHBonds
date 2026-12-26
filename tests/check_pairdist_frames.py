"""PD03. Exercise frame selection with the sparse topology from check_lammps_ids.py."""
import lzma
from pathlib import Path
import subprocess
import sys

binary, ids, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
first = (ids / "valid").read_bytes().split(b"ITEM: TIMESTEP", 2)[1].split(b"\n", 2)[2]
steps = [-7, 5000000000, 2, 2, 900, 1, 4, 0, 123]
dump = b"".join(f"ITEM: TIMESTEP\n{step}\n".encode() + first for step in steps)
(work / "dump").write_bytes(lzma.compress(dump))
(work / "bad").write_bytes(dump.replace(b"TIMESTEP\n123", b"TIMESTEP\nbad"))
inputs = ["-i", ids / "atoms", "-t", "dump"]
sources = [["-m", ids / "mol"], ["--use-molecule-ids"], ["--molecules-from-bonds"]]
base = inputs + sources[1]


def run(args, error=None):
    proc = subprocess.run([binary, *args], cwd=work, capture_output=True, text=True, timeout=10)
    assert proc.returncode == int(error is not None), proc
    if error:
        assert error in proc.stderr and "Selected " not in proc.stdout, proc
    else:
        count = 3 if "-m" in args else 2 if "--molecules-from-bonds" in args else 1
        assert proc.stderr == f"Molecules: {count}\n", proc
    return proc.stdout.splitlines()


for source in sources:
    for spec, expected in [
        (None, range(1, 10)), ("all", range(1, 10)), ("3", [3]),
        ("7,3,1,7", [1, 3, 7]), ("3-5", [3, 4, 5]), ("1-10:4", [1, 5, 9]),
        ("6-6:2", [6]), ("2,3-6,1-9:2,5", [1, 2, 3, 4, 5, 6, 7, 9]),
    ]:
        args = inputs + source + ["--verbose"]
        if spec is not None:
            args.extend(["--frames", spec])
        lines = run(args)
        assert [s for s in lines if s.startswith("Frame ")] == [
            f"Frame {n} timestep {steps[n-1]}" for n in expected
        ], (args, lines)
        assert lines[-1] == f"Selected {len(expected)} of 9 frames.", lines

assert run([*base, "--frames=1-9:3"])[-1] == "Selected 3 of 9 frames."
for spec in ("", "0", "-1", "+1", "1.5", " 2", "1,", ",2", "1,,2", "all,1", "2-",
             "4-2", "2:1", "1-3:", "1-3:0", "1-3:-1", "1-2:1:2", "18446744073709551616"):
    run([*base, "--frames", spec], "--frames")
for spec in ("10", "9,10", "1-10:3", "1-4294967295"):
    run([*base, "--frames", spec], "trajectory contains 9 frames")
for args in ([], inputs, inputs[:2] + sources[0], inputs[2:] + sources[2], base + sources[0],
             base + sources[1], base + ["extra"], base + ["-i", "other"], base + ["-t", ""],
             base + ["--frames", "1", "--frames", "2"], base + ["--version"]):
    run(args, "--")
run([*inputs[:2], "-t", "bad", *sources[1], "--frames", "1"], "frame 9, frame line 2")
# PairDist requires explicit periodic boundaries even for selection-only runs.
run([*inputs[:2], "-t", ids / "unspecified", *sources[1]], "fully periodic")
assert {p.name for p in work.iterdir()} == {"bad", "dump"}
print("PairDist frame selection, molecule sources and input failures passed")
