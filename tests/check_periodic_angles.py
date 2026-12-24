"""Compare R07 one-worker D4out runs in chronological order."""
from collections import Counter
from itertools import groupby
from math import isfinite
from pathlib import Path
import re
import sys

from check_lifetimes import calculate


def candidates(directory):
    frames = [Counter() for _ in range(1000)]
    with (directory / "stderr.log").open() as rows:
        for row in rows:
            marker, frame, _, _, _, _, _, raw, wrapped = row.split()
            x, y = float(raw), float(wrapped)
            if marker != "R07" or not (isfinite(x) and isfinite(y)):
                sys.exit(f"Invalid diagnostic: {row}")
            counts = frames[int(frame)]
            counts["distance"] += 1
            counts["raw"] += x > 90
            counts["periodic"] += y > 90
            counts["added"] += x <= 90 < y
            counts["lost"] += y <= 90 < x
            counts["changed"] += min(x, y) > 90 and abs(x - y) > 1e-6
    return frames


def bonds(directory):
    with (directory / "HBonds-list.dat").open() as rows:
        for frame, group in groupby(rows, lambda row: int(row.split()[0])):
            yield frame, Counter(group)


def lifetimes(directory, counts):
    rows = (directory / "HBonds-lifetimes.dat").read_text().splitlines()
    if rows != ["# Continuous Intermittent", *calculate(directory, counts)]:
        sys.exit(f"{directory}: lifetime table differs from bond histories")
    return rows[1:]


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: check_periodic_angles.py RAW1 PERIODIC1")
    raw, periodic = map(Path, sys.argv[1:])
    frames = candidates(periodic)
    totals = sum(frames, Counter())
    for mode, directory in (("raw", raw), ("periodic", periodic)):
        log = (directory / "stdout.log").read_text()
        reported = re.findall(r"Hydrogen-acceptor pairs found: (\d+)", log)
        if not reported or int(reported[-1]) != totals[mode]:
            sys.exit(f"{directory}: unexpected candidate count")
    print("Candidates, frame zero and total:", frames[0], totals)
    changes = []
    for i, (f, x), (g, y) in zip(range(1000), bonds(raw), bonds(periodic), strict=True):
        if f != i or g != i:
            sys.exit(f"Expected ordered frame {i}")
        changes.append(Counter(raw=x.total(), periodic=y.total(),
                               added=(y-x).total(), lost=(x-y).total()))
    print("Bonds, frame zero and total:", changes[0], sum(changes, Counter()))
    print("Frames changed:", sum(bool(c["added"] or c["lost"]) for c in changes))
    before = lifetimes(raw, (496, 534, 510452))
    after = lifetimes(periodic, (649, 689, 665235))
    print("Lifetime rows changed:", sum(x != y for x, y in zip(before, after)))
    for lag in (0, 1, 10, 100, 499):
        print(before[lag], "->", after[lag])
