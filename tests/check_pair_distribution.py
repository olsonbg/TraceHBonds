"""PD04 through PD06. Compare the PairDist CLI against independent exact pair enumeration."""
from fractions import Fraction
from math import isclose, pi
from pathlib import Path
import subprocess
import sys

from check_pairdist_reference import CASES, CUBE, ORIGIN, reference

binary, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()


def fixture(name, box, points, ids=None):
    data = work / (name + ".data")
    dump = work / (name + ".dump")
    n = len(points)
    if ids is None:
        ids = range(1, n + 1)
    data.write_text(f"Reference\n\n{n} atoms\n1 atom types\n\nMasses\n\n1 1 # X\n\nAtoms # full\n\n"
                    + "".join(f"{i} 1 1 0 0 0 0\n" for i in ids) + "\n")
    dump.write_text(f"ITEM: TIMESTEP\n99\nITEM: NUMBER OF ATOMS\n{n}\nITEM: BOX BOUNDS pp pp pp\n"
                    + "".join(f"0 {length}\n" for length in box)
                    + "ITEM: ATOMS id mol x y z\n"
                    + "".join(f"{i} 1 {float(x)} {float(y)} {float(z)}\n"
                              for i, (x, y, z) in reversed(list(zip(ids, points, strict=True)))))
    return data, dump


def run(paths, options, error=None, source=("--use-molecule-ids",)):
    data, dump = paths
    cmd = [binary, "-i", data, "-t", dump, *source, *options]
    proc = subprocess.run(cmd, cwd=work, capture_output=True, text=True, timeout=10)
    assert proc.returncode == int(error is not None), proc
    if error:
        assert error in proc.stderr and "# Selected" not in proc.stdout, proc
    return proc.stdout.splitlines()


def check(lines, inputs, intra_counts=None):
    rows = [list(map(float, line.split())) for line in lines if not line.startswith("#")]
    for i, (row, shell) in enumerate(zip(rows, reference(*inputs), strict=True)):
        _, _, center, count, radial, p, a, b = shell
        intra = count if intra_counts is None else intra_counts[i]
        assert 0 <= intra <= count
        fraction = intra / count if count else 0
        total = (radial, p / pi, a - b * pi)
        same = (radial * fraction, p / pi * fraction, a * fraction)
        other = tuple(t - x for t, x in zip(total, same))
        expected = (center, *total, *same, *other)
        for k in range(1, 4):
            assert isclose(row[k], row[k+3] + row[k+6], rel_tol=1e-12, abs_tol=1e-12), row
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
    assert "# Mean of 1 frame" in lines
    assert "# r R(r) g(r) G(r) R_intra g_intra G_intra R_inter g_inter G_inter" in lines
    assert lines[-1] == "# Selected 1 of 1 frames."
    check(lines, inputs)

# Wrap distances for IDs (11,29), (11,51), (29,51) are 0.5, 1.5, 2.
# Each source groups a different pair. Dump molecule IDs all disagree.
data, dump = fixture("Sources", *CASES["Wrap"][:2], ids=(11, 29, 51))
data.write_text("""Shuffled topology

3 atoms
1 atom types
1 bonds
1 bond types

Masses

1 1 # X

Atoms # full

51 0 1 0 0 0 0
11 7 1 0 0 0 0
29 7 1 0 0 0 0

Bonds

1 1 29 51

""")
ranges = work / "ranges"
ranges.write_text("8 51 51\n3 29 29\n8 11 11\n")
for source, counts in [(("--use-molecule-ids",), [2, 0, 0]),
                       (("-m", ranges), [0, 2, 0]),
                       (("--molecules-from-bonds",), [0, 0, 2])]:
    for width, expected in [(1, counts), (3, [2])]:
        lines = run((data, dump), ["--bin-width", str(width), "--rmax", "2.5"], source=source)
        check(lines, (*CASES["Wrap"][:2], width, Fraction(5, 2)), expected)

# Use distinct volumes and populations in both components. The middle
# frame is excluded by a stride and the final frame is requested twice.
first = dump.read_text()
last = first.replace("0 8\n", "0 12\n").replace("99\n", "105\n").replace("1.75 ", "0.75 ")
assert last != first and "0.75 " in last
dump.write_text(first + first + last)
options = ["--bin-width", "1", "--rmax", "2.5"]


def numeric(lines):
    return [list(map(float, line.split())) for line in lines if not line.startswith("#")]


for source in (("--use-molecule-ids",), ("-m", ranges), ("--molecules-from-bonds",)):
    def calculate(*args):
        return run((data, dump), options + list(args), source=source)

    a, b = [numeric(calculate("--frames", n)) for n in ("1", "3")]
    assert a != b
    selection = ("--frames", "3,1-3:2")
    mean = calculate(*selection, "--verbose")
    assert mean[:3] == [f"# Input {data}", f"# Trajectory {dump}",
                        "# Molecules " + (f"--molecules {ranges}" if source[0] == "-m" else source[0])]
    assert "# Frames 3,1-3:2 (one-based, unique, file order)" in mean
    assert "# --bin-width 1 --rmax 2.5" in mean
    assert "# Mean of 2 equally weighted frames" in mean
    assert mean[-1] == "# Selected 2 of 3 frames."
    assert [x for x in mean if x.startswith("# Frame ")] == [
        "# Frame 1 timestep 99", "# Frame 3 timestep 105"]
    assert numeric(calculate(*selection, "--per-frame")) == a + b
    for x, y, z in zip(a, b, numeric(mean), strict=True):
        assert len(z) == 10 and z[0] == x[0] == y[0]
        for i in range(1, 10):
            assert isclose(z[i], (x[i] + y[i]) / 2, rel_tol=1e-12, abs_tol=1e-12)
        for i in range(1, 4):
            assert isclose(z[i], z[i+3] + z[i+6], rel_tol=1e-12, abs_tol=1e-12)

assert not numeric(run((data, dump), options + ["--frames", "1,4"], "requested frame 4"))
run((data, dump), ["--per-frame"], "required for --per-frame")
dump.write_text(first + last.replace("105", "bad"))
assert not numeric(run((data, dump), options + ["--frames", "1"], "TIMESTEP"))

paths = fixture("Changing", CUBE, [ORIGIN, (2, 0, 0)])
dump = paths[1]
text = dump.read_text()
dump.write_text(text + text.replace("0 8", "0 6").replace("99", "101"))
options = ["--bin-width", "2", "--rmax", "4"]
run(paths, options, "frame 2: --rmax exceeds")
check(run(paths, options + ["--frames", "1"]), CASES["Edge"])
lines = run(paths, ["--bin-width", "2", "--rmax", "3", "--frames", "1-2,2", "--per-frame"])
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
print("Verified equal-frame averages, per-frame output, all three molecule sources, component sums, PD01 curves, decimal boundaries, changing density, cutoffs and option failures")

# PD10. A three-axis distance just below 2.25 rounds up in single precision.
# Include a second case exactly on the edge and exercise the first shell.
for name, point, index in [
    ("Below", tuple(Fraction(x, 10000) for x in (12183, 15159, 11315)), 17),
    ("On", (Fraction(9, 4), 0, 0), 18),
    ("First", (Fraction(1, 16), 0, 0), 0),
]:
    inputs = (CUBE, [ORIGIN, point], Fraction(1, 8), 4)
    lines = run(fixture(name, *inputs[:2]), ["--bin-width", "0.125", "--rmax", "4"])
    check(lines, inputs)
    center, radial, g, reduced = numeric(lines)[index][:4]
    assert radial == 8
    rho = 2 / 8**3
    midpoint = radial / (4 * pi * rho * center**2)
    correction = g * 0.125**2 / (12 * center**2)
    assert isclose(g + correction, midpoint, rel_tol=1e-12)
    assert isclose(reduced + 4 * pi * center * rho * correction,
                   radial / center - 4 * pi * center * rho, rel_tol=1e-12)
print("Verified near-edge precision and conversion to Debyer midpoint curves")
