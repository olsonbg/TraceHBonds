"""PD09. Check each type table against directed pairs and reconstruct all nine curves."""
from itertools import permutations
from math import isclose, pi
import os
from pathlib import Path
import subprocess
import sys

binary, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
# ID, molecule, type, x. Type 2 is unused. Dump rows reverse topology order.
atoms = [(31, 1, 4, 0), (7, 2, 1, 1), (12, 1, 1, 2), (5, 2, 3, 3),
         (8, 1, 1, 3.25), (9, 2, 3, 7.75)]
(work / "data").write_text(
    "Types\n\n6 atoms\n4 atom types\n\nMasses\n\n"
    + "".join(f"{i} 1 # X\n" for i in range(1, 5)) + "\nAtoms # full\n\n"
    + "".join(f"{i} {m} {t} 0 0 0 0\n" for i, m, t, x in atoms) + "\n")
(work / "dump").write_text("".join(
    f"ITEM: TIMESTEP\n{side}\nITEM: NUMBER OF ATOMS\n6\nITEM: BOX BOUNDS pp pp pp\n"
    + f"0 {side}\n" * 3 + "ITEM: ATOMS id mol x y z\n"
    + "".join(f"{i} 1 {x} 0 0\n" for i, m, t, x in reversed(atoms))
    for side in (8, 12)))


def run(workers, *args, error=None):
    cmd = [binary, "-i", "data", "-t", "dump", "--use-molecule-ids", *args]
    result = subprocess.run(cmd, cwd=work, text=True, capture_output=True, timeout=10,
                            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)))
    assert result.returncode == int(error is not None), result
    if error:
        assert error in result.stderr and "# Mean" not in result.stdout, result
    return result.stdout.splitlines()


def close(x, y):
    assert isclose(x, y, abs_tol=1e-12, rel_tol=1e-12), (x, y)


def expected(side, pair, a, b):
    rho = 6 / side**3
    r = (a + b) / 2
    counts = [0, 0]
    for (_, m, t, x), (_, n, u, y) in permutations(atoms, 2):
        d = abs(x - y)
        if sorted((t, u)) == list(pair) and a <= min(d, side - d) < b:
            counts[int(m != n)] += 1
    # Independent draws with replacement set the background, even for singleton types.
    background = sum(sorted((x[2], y[2])) == list(pair) for x in atoms for y in atoms) / 36
    row = [r]
    for count, base in ((sum(counts), background), (counts[0], 0), (counts[1], background)):
        g = count / (6 * rho * 4 * pi * (b**3 - a**3) / 3)
        row.extend((count / (6 * (b - a)), g, 4 * pi * rho * r * (g - base)))
    return row


pairs = [(1, 1), (1, 3), (3, 3), (1, 4), (3, 4), (4, 4)]
run(1, "--type-partials", error="required for")
run(1, "--type-partials", "--bin-width", "0.00001", "--rmax", "3", error="combined bins")
for mode in ([], ["--per-frame"]):
    args = ["--bin-width", "1", "--rmax", "3.5", *mode]
    plain = [line for line in run(1, *args) if not line.startswith("#")]
    lines = run(1, *args, "--type-partials")
    assert lines == run(4, *args, "--type-partials")
    tables = []
    for line in lines:
        if line.startswith(("# Types ", "# All atoms")):
            tables.append((line, []))
        elif not line.startswith("#"):
            tables[-1][1].append(line)
    assert len(tables) == (14 if mode else 7)
    for group, sides in enumerate(((8,), (12,)) if mode else ((8, 12),)):
        label, total = tables[group * 7]
        assert label == "# All atoms" and total == plain[group * 4:group * 4 + 4]
        parts = tables[group * 7 + 1:group * 7 + 7]
        for k, line in enumerate(total):
            sums = [0.] * 9
            for pair, (label, rows) in zip(pairs, parts, strict=True):
                assert label == "# Types %d %d" % pair and len(rows) == 4
                row = list(map(float, rows[k].split()))
                refs = [expected(side, pair, k, min(k + 1, 3.5)) for side in sides]
                for value, samples in zip(row, zip(*refs), strict=True):
                    close(value, sum(samples) / len(samples))
                for c in range(9):
                    sums[c] += row[c + 1]
            for value, target in zip(sums, map(float, line.split()[1:]), strict=True):
                close(value, target)
print("PairDist type partials, backgrounds, reconstruction and worker agreement passed")
