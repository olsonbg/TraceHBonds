"""PD09 and PD11. Check each type table against directed pairs and reconstruct all nine curves."""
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
    "Types\n\n6 atoms\n4 atom types\n4 bonds\n1 bond types\n\nMasses\n\n"
    + "".join(f"{i} 1 # X\n" for i in range(1, 5)) + "\nAtoms # full\n\n"
    + "".join(f"{i} {m} {t} 0 0 0 0\n" for i, m, t, x in atoms)
    # Type 4 atom 31 bridges atoms 12 and 8 in the original topology.
    + "\nBonds\n\n1 1 12 31\n2 1 31 8\n3 1 7 5\n4 1 5 9\n\n")
(work / "dump").write_text("".join(
    f"ITEM: TIMESTEP\n{side}\nITEM: NUMBER OF ATOMS\n6\nITEM: BOX BOUNDS pp pp pp\n"
    + f"0 {side}\n" * 3 + "ITEM: ATOMS id mol x y z\n"
    + "".join(f"{i} 1 {x} 0 0\n" for i, m, t, x in reversed(atoms))
    for side in (8, 12)))


def run(workers, *args, error=None, source="--use-molecule-ids"):
    cmd = [binary, "-i", "data", "-t", "dump", source, *args]
    result = subprocess.run(cmd, cwd=work, text=True, capture_output=True, timeout=10,
                            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)))
    assert result.returncode == int(error is not None), result
    if error:
        assert error in result.stderr and "# Mean" not in result.stdout, result
    return result.stdout.splitlines()


def close(x, y):
    assert isclose(x, y, abs_tol=1e-12, rel_tol=1e-12), (x, y)


def expected(side, pair, a, b, population):
    size = len(population)
    rho = size / side**3
    r = (a + b) / 2
    counts = [0, 0]
    for (_, m, t, x), (_, n, u, y) in permutations(population, 2):
        d = abs(x - y)
        if sorted((t, u)) == list(pair) and a <= min(d, side - d) < b:
            counts[int(m != n)] += 1
    # Independent draws with replacement set the background, even for singleton types.
    background = sum(sorted((x[2], y[2])) == list(pair) for x in population for y in population) / size**2
    row = [r]
    for count, base in ((sum(counts), background), (counts[0], 0), (counts[1], background)):
        g = count / (size * rho * 4 * pi * (b**3 - a**3) / 3)
        row.extend((count / (size * (b - a)), g, 4 * pi * rho * r * (g - base)))
    return row


pairs = [(1, 1), (1, 3), (3, 3), (1, 4), (3, 4), (4, 4)]
run(1, "--type-partials", error="required for")
run(1, "--type-partials", "--bin-width", "0.00001", "--rmax", "3", error="combined bins")
for mode in ([], ["--per-frame"]):
    args = ["--bin-width", "1", "--rmax", "3.5", *mode]
    def tables(workers, *options, source="--use-molecule-ids"):
        lines = run(workers, *args, *options, "--type-partials", source=source)
        if not options:
            assert lines == run(4, *args, "--type-partials")
        result = []
        for line in lines:
            if line.startswith(("# Types ", "# All atoms", "# Retained atoms")):
                result.append((line, []))
            elif not line.startswith("#"):
                result[-1][1].append(line)
        return result

    full = tables(1)
    for kept, options in [({1, 3, 4}, []), ({1, 3}, ["--exclude-types", "4"]),
                          ({4}, ["--include-types", "4"])]:
        population = [atom for atom in atoms if atom[2] in kept]
        ratio = len(atoms) / len(population)
        selected = [pair for pair in pairs if set(pair) <= kept]
        result = tables(1, *options)
        if options:
            assert result == tables(4, *options)
            # Equivalent selectors, reordered and repeated IDs, and bond-derived membership.
            other = ["--include-types", "3,1,3"] if kept == {1, 3} else ["--exclude-types", "1,3"]
            assert result == tables(4, *other, source="--molecules-from-bonds")
        plain = [line for line in run(1, *args, *options) if not line.startswith("#")]
        block = len(selected) + 1
        assert len(result) == block * (2 if mode else 1)
        for group, sides in enumerate(((8,), (12,)) if mode else ((8, 12),)):
            label, total = result[group * block]
            assert label == ("# Retained atoms" if options else "# All atoms")
            assert total == plain[group * 4:group * 4 + 4] and len(total) == 4
            parts = result[group * block + 1:(group + 1) * block]
            for k, line in enumerate(total):
                sums = [0.] * 9
                for pair, (label, rows) in zip(selected, parts, strict=True):
                    assert label == "# Types %d %d" % pair and len(rows) == 4
                    row = list(map(float, rows[k].split()))
                    refs = [expected(side, pair, k, min(k + 1, 3.5), population) for side in sides]
                    for value, samples in zip(row, zip(*refs), strict=True):
                        close(value, sum(samples) / len(samples))
                    original = full[group * 7 + 1 + pairs.index(pair)][1][k]
                    for c, value in enumerate(map(float, original.split()[1:])):
                        scaled = value * (ratio**2 if c % 3 == 1 else ratio)
                        close(row[c + 1], scaled)
                        sums[c] += scaled
                for value, target in zip(sums, map(float, line.split()[1:]), strict=True):
                    close(value, target)

args = ["--bin-width", "1", "--rmax", "3.5"]
for flag in ("--include-types", "--exclude-types"):
    run(1, flag, "1", error="required for")
    for bad in ("", ",1", "1,", "1,,3", "0", "-1", "+1", "1-3", "1 3", "4294967296"):
        run(1, *args, flag, bad, error="positive atom type IDs")
    run(1, *args, flag, "1", flag, "3", error="once")
    run(1, *args, flag, "1,2", error="absent")
run(1, *args, "--include-types", "1", "--exclude-types", "3", error="once")
run(1, *args, "--exclude-types", "1,3,4", error="retains no atoms")
# A malformed excluded atom still invalidates a skipped frame.
dump = work / "dump"
dump.write_text(dump.read_text().rsplit("31 1 ", 1)[0] + "31 1 bad 0 0\n")
run(4, *args, "--exclude-types", "4", "--frames", "1", error="frame 2")
print("PairDist type selection, bond connectivity, partials and reconstruction passed")
