"""PD04. Compare the PairDist CLI against independent exact pair enumeration."""
from fractions import Fraction
from math import isclose, pi
from pathlib import Path
import subprocess
import sys

from check_pairdist_reference import CASES, CUBE, ORIGIN, reference

binary, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()


def fixture(name, box, points):
    data = work / (name + ".data")
    dump = work / (name + ".dump")
    n = len(points)
    data.write_text(f"Reference\n\n{n} atoms\n1 atom types\n\nMasses\n\n1 1 # X\n\nAtoms # full\n\n"
                    + "".join(f"{i} 1 1 0 0 0 0\n" for i in range(1, n + 1)) + "\n")
    dump.write_text(f"ITEM: TIMESTEP\n99\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n"
                    + "".join(f"0 {length}\n" for length in box)
                    + "ITEM: ATOMS id mol x y z\n"
                    + "".join(f"{i} 1 {float(x)} {float(y)} {float(z)}\n"
                              for i, (x, y, z) in reversed(list(enumerate(points, 1)))))
    return data, dump


def run(paths, options, error=None):
    data, dump = paths
    cmd = [binary, "-i", data, "-t", dump, "--use-molecule-ids", *options]
    proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=10)
    assert proc.returncode == int(error is not None), proc
    if error:
        assert error in proc.stderr and "# Selected" not in proc.stdout, proc
    return proc.stdout.splitlines()


def check(lines, inputs):
    rows = [list(map(float, line.split())) for line in lines if not line.startswith("#")]
    for row, (_, _, center, _, radial, p, a, b) in zip(rows, reference(*inputs), strict=True):
        expected = (center, radial, p / pi, a - b * pi)
        assert all(isclose(x, y, rel_tol=1e-12, abs_tol=1e-12)
                   for x, y in zip(row, expected, strict=True)), (row, expected)


cases = dict(CASES)
cases["Decimal"] = (CUBE, [ORIGIN, (Fraction(3, 10), 0, 0)], Fraction(1, 10), Fraction(7, 10))
cases["Many"] = ((12, 10, 8), [(i % 12, i * 3 % 10, i * 7 % 8) for i in range(32)],
                 Fraction(1, 4), Fraction(31, 8))
for name, inputs in cases.items():
    box, points, width, cutoff = inputs
    paths = fixture(name, box, points)
    lines = run(paths, ["--bin-width", str(float(width)), "--rmax", str(float(cutoff))])
    assert lines[:2] == ["# Frame 1 timestep 99", "# r R(r) g(r) G(r)"]
    assert lines[-1] == "# Selected 1 of 1 frames."
    check(lines, inputs)

paths = fixture("Changing", CUBE, [ORIGIN, (2, 0, 0)])
dump = paths[1]
text = dump.read_text()
dump.write_text(text + text.replace("0 8", "0 6").replace("99", "101"))
options = ["--bin-width", "2", "--rmax", "4"]
run(paths, options, "frame 2: --rmax exceeds")
check(run(paths, options + ["--frames", "1"]), CASES["Edge"])
lines = run(paths, ["--bin-width", "2", "--rmax", "3", "--frames", "1-2,2", "--verbose"])
split = lines.index("# Frame 2 timestep 101")
assert lines[-1] == "# Selected 2 of 2 frames."
for rows, length in ((lines[:split], 8), (lines[split:], 6)):
    check(rows, ((length,) * 3, [ORIGIN, (2, 0, 0)], 2, 3))

for flag in ("--bin-width", "--rmax"):
    run(paths, [flag, "1"], "together")
    run(paths, options + [flag, "1"], "once")
    for bad in ("0", "-1", "nan", "inf", "", "1.2x", "1e999", "1e-999"):
        run(paths, [flag, bad], "finite positive")
run(paths, ["--bin-width", "1e-15", "--rmax", "2"], "bins requested")
dump.write_text(text.replace("pp pp pp", "pp ff pp"))
run(paths, options, "fully periodic orthorhombic")
print("Verified PD01 curves, decimal boundaries, changing density, cutoffs and option failures")
