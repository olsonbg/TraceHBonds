"""Recompute lifetime tables from the full 1,000-frame D4out-NPT331 ARC list."""
from pathlib import Path
import sys


def calculate(directory, expected_counts=(496, 534, 510452)):
    # The D4out fixture identifies atoms by molecule and atom name.
    presence = {}
    counts = [0] * 1000
    with (directory / "HBonds-list.dat").open() as rows:
        for row in rows:
            frame, _, _, hm, h, am, a = row.split()
            frame = int(frame)
            counts[frame] += 1
            pair = hm, h, am, a
            bit = 1 << frame
            if presence.get(pair, 0) & bit:
                sys.exit(f"Ambiguous pair {pair} in frame {frame}")
            presence[pair] = presence.get(pair, 0) | bit

    width = len(counts) // 2
    continuous = [0] * width
    intermittent = [0] * width
    # One bit per trajectory frame. Align each lag with the original time
    # origins and keep a running intersection for uninterrupted survival.
    for history in presence.values():
        if not history & 1:
            continue
        origins = history & ((1 << width) - 1)
        surviving = origins
        for lag in range(width):
            present = origins & (history >> lag)
            surviving &= present
            continuous[lag] += surviving.bit_count()
            intermittent[lag] += present.bit_count()

    if (counts[0], max(counts), sum(counts)) != expected_counts:
        sys.exit(f"{directory}: unexpected D4out bond counts")
    return [f"{lag}\t{c/continuous[0]:.6g}\t{i/intermittent[0]:.6g}"
            for lag, (c, i) in enumerate(zip(continuous, intermittent))]


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit("Usage: check_lifetimes.py ARC_DIRECTORY ...")
    for arg in sys.argv[1:]:
        directory = Path(arg)
        expected = calculate(directory)
        lines = (directory / "HBonds-lifetimes.dat").read_text().splitlines()
        if lines != ["# Continuous Intermittent", *expected]:
            sys.exit(f"{directory}: lifetime table differs from bond histories")
        print(f"{directory}: matched all {len(expected)} lifetime rows")
