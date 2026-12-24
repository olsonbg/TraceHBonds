"""Verify periodic placement for FV02 frame 2, group 267, or replay the pre-R09 defect."""
import argparse
from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import random
import subprocess

# Rounded values from the saved JSON. No original random sequence was saved.
SIDE = 54.9491
R = 0.75
SITES = [(0.1721, 23.5696, 53.2865), (54.5265, 23.327, 54.6028),
         (54.2527, 23.3084, 54.8605)]
BOUND = 3 * (4 * math.pi * R**3 / 3)


def images(sites, sides):
    # Each original predecessor selects one image in groupBox.
    return [sites[0]] + [tuple(a + math.remainder(b - a, side)
                               for a, b, side in zip(prev, cur, sides))
                         for prev, cur in zip(sites, sites[1:])]


def geometry(sites):
    centers = images(sites, [SIDE] * 3)
    box = math.prod(max(axis) - min(axis) + 2 * R for axis in zip(*centers))
    # End spheres are disjoint, so no triple intersection. Subtract two
    # spherical caps per overlapping pair using the cap height formula.
    assert math.dist(centers[0], centers[2]) > 2 * R
    union = BOUND
    for a, b in combinations(centers, 2):
        h = max(0, R - math.dist(a, b) / 2)
        union -= 2 * math.pi * h**2 * (R - h / 3)
    p = union / box
    sigma = math.sqrt(union * (box - union) / 20000)
    print(f"box={box:.8f} union={union:.8f} sigma(20k)={sigma:.8f}")
    return box, p


def replay(binary, work, name, sites, box, batches, draws=None, *, capped=None, limit=20000):
    directory = work / name
    directory.mkdir()
    # Three free draws, then blocked draws at the only atom. Integration
    # points are a sphere center and an empty corner inside the actual box.
    fixture = [f"{SIDE} {SIDE} {SIDE} {R} {limit} 1", "1 0 0 0"]
    fixture.extend(f"A {x} {y} {z}" for x, y, z in sites)
    fixture.extend(["A 0 0 0"] * (limit - 3))
    if draws is None:
        x, y, z = sites[0]
        for index, hits in enumerate(batches):
            fixture.extend([f"I {x} {y} {z}"] * hits)
            size = min(10000, limit - index * 10000)
            fixture.extend([f"I {x} {y + 0.7} {z - 0.7}"] * (size - hits))
    else:
        fixture.extend(f"I {x} {y} {z}" for x, y, z in draws)
    text = "\n".join(fixture) + "\n"
    (directory / "input").write_text(text)
    with (directory / "log").open("w") as log:
        subprocess.run([binary], cwd=directory, input=text, text=True, check=True,
                       timeout=15, stdout=log, stderr=subprocess.STDOUT)
    if draws is not None:
        trace = (directory / "trace").read_text().splitlines()[limit:]
        for i, point in enumerate(draws):
            hit = any(math.hypot(*(math.remainder(a-b, SIDE) for a, b in zip(point, site))) < R
                      for site in sites)
            assert int(trace[i]) == hit, (name, i)
    result, = json.loads((directory / "fv-FreeVolume1.json").read_text())
    group, = result["freevolume"]
    samples = min(limit, 10000 * len(batches))
    expected = box * sum(batches) / samples
    assert group["locations"] == [[round(v, 4) for v in p] for p in sites]
    assert group["volume"] == float(format(expected, ".6g"))
    if capped is None:  # Historical successive-estimate rule
        capped = len(batches) == 2 and batches[0] != batches[1]
    assert ("sampling" in group) == capped
    if capped:
        assert group["sampling"] == dict(samples=limit, hits=sum(batches), converged=False)
    assert ("Maximum Possible" in (directory / "log").read_text()) == (expected > BOUND)
    print(name, group["volume"], "capped" if capped else "converged")
    return group["volume"]


def survey(root):
    frame, = json.loads((root / "4-5-profile/fv-FreeVolume2.json").read_text())
    group = frame["freevolume"][267]
    assert group["locations"] == [list(p) for p in SITES]
    assert group["volume"] == 6.3262 and "sampling" not in group
    counts = Counter()
    files = sorted(root.glob("[14]-[1-5]-*/fv-FreeVolume[12].json"))
    assert len(files) == 40
    for path in files:
        frame, = json.loads(path.read_text())
        sides = frame["PBC"]["xyz"]
        assert frame["probe"]["size"] == R
        for group in frame["freevolume"]:
            if group["count"] < 3:
                continue
            centers = images(group["locations"], sides)
            lost = any(math.dist(a, b) > 2 * R and
                       math.hypot(*(math.remainder(x - y, s)
                                    for x, y, s in zip(a, b, sides))) < 2 * R
                       for a, b in combinations(centers, 2))
            above = group["volume"] > group["count"] * BOUND / 3
            counts[lost, "sampling" in group, above] += 1
    print("lost overlap, capped, above bound", sorted(counts.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--fv02-runs", type=Path)
    version = parser.add_mutually_exclusive_group()
    version.add_argument("--r09", action="store_true", help="expect historical stopping")
    version.add_argument("--pre-r09", action="store_true", help="expect historical split placement")
    args = parser.parse_args()
    args.work.mkdir()
    print(f"bound={BOUND:.8f}")
    print("Historical split and compact reference geometry")
    box, p = geometry(SITES)
    # Translate all sites together across the seam without changing the
    # periodic geometry. All three centers now belong to one compact image.
    shifted = [((x + 5) % SIDE, y, z) for x, y, z in SITES]
    compact, q = geometry(shifted)
    assert compact * q < box * p < BOUND
    assert math.isclose(compact * q, 4.18412130, abs_tol=1e-8)
    if args.fv02_runs:
        survey(args.fv02_runs)
    if not args.pre_r09:
        # Place identical hit fractions in each box. The hit count is
        # chosen from the analytic union and is independent of production.
        hits = round(10000 * q)
        capped = None if args.r09 else True
        cases = [("equal", [hits, hits]), ("unequal", [hits - 1, hits + 1]),
                 ("initial", [100] if args.r09 else [100, hits])]
        if not args.r09:
            cases.extend([("zero", [0, 0]), ("rare", [1, 1])])
            # At this fraction the bound first passes at look nine.
            replay(args.binary.resolve(), args.work, "repeated", SITES, compact,
                   [hits] * 9, capped=False, limit=100000)
            replay(args.binary.resolve(), args.work, "partial", SITES, compact,
                   [0, 1], capped=True, limit=10001)
            replay(args.binary.resolve(), args.work, "early", SITES, compact,
                   [10000], capped=False)
            replay(args.binary.resolve(), args.work, "at-limit", SITES, compact,
                   [10000], capped=False, limit=10000)
        for name, batches in cases:
            original = replay(args.binary.resolve(), args.work, name, SITES, compact, batches, capped=capped)
            translated = replay(args.binary.resolve(), args.work, name + "-translated",
                                shifted, compact, batches, capped=capped)
            assert original == translated
        # Also exercise the full box with independent uniform points. Derive
        # the hit count from the compact centers, then check both traces
        # against periodic distances to the original sites.
        rng = random.Random(909)
        bounds = [(min(axis) - R, max(axis) + R) for axis in zip(*shifted)]
        draws = [tuple(rng.uniform(a, b) for a, b in bounds) for _ in range(20000)]
        hits = [any(math.dist(point, site) < R for site in shifted) for point in draws]
        batches = [sum(hits[:10000]), sum(hits[10000:])]
        wrapped = [(x - 5, y, z) for x, y, z in draws]
        original = replay(args.binary.resolve(), args.work, "uniform", SITES, compact,
                          batches, wrapped, capped=capped)
        translated = replay(args.binary.resolve(), args.work, "uniform-translated", shifted,
                            compact, batches, draws, capped=capped)
        assert original == translated
        return

    # Binomial probability for independent uniform draws in the split box.
    # At 20k, passing the relative change test at 208 hits requires 208 more.
    def probability(n, k):
        return math.exp(math.log(math.comb(n, k)) + k * math.log(p) + (n-k) * math.log1p(-p))

    k = math.floor(20000 * BOUND / box) + 1
    print("Expected hits per batch", 10000 * p)
    print("P(above bound at fixed 20k)", 1 - math.fsum(probability(20000, i) for i in range(k)))
    print("P(416 or more hits at fixed 20k)",
          1 - math.fsum(probability(20000, i) for i in range(416)))
    print("P(208 then 208)", probability(10000, 208)**2)
    for name, batches in [("equal", [208, 208]), ("unequal", [207, 209]),
                          ("initial", [100])]:
        replay(args.binary.resolve(), args.work, name, SITES, box, batches)
    replay(args.binary.resolve(), args.work, "translated", shifted, compact, [round(10000 * q)] * 2)
    # One possible set of hidden digits, chosen to illustrate rounding
    # ambiguity. These are not claimed to be the original coordinates.
    example = [(x, y + dy, z) for (x, y, z), dy in zip(SITES, (0.000044, 0, -0.000044))]
    assert [[round(v, 4) for v in point] for point in example] == [list(p) for p in SITES]
    example_box, _ = geometry(example)
    volume = replay(args.binary.resolve(), args.work, "rounding", example, example_box, [208, 208])
    assert volume == 6.3262


if __name__ == "__main__":
    main()
