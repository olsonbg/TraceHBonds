"""Replay explicit draws against hand-derived groups and independent distance checks."""
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

binary, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()


def distance(a, b, cell):
    # Enumerate the 27 images independently of Point::minimumImage.
    b = [x % side for x, side in zip(b, cell)]
    return min(math.dist(a, [x + shift * side for x, shift, side in zip(b, image, cell)])
               for image in itertools.product((-1, 0, 1), repeat=3))


def run(name, cell, radius, atoms, draws, groups, integration=(), box=None):
    directory = work / name
    directory.mkdir()
    lines = [(*cell, radius, len(draws), len(atoms))]
    lines.extend((r, *xyz) for r, xyz in atoms)
    lines.extend(("A", *xyz) for xyz in draws)
    lines.extend(("I", *xyz) for xyz in integration)
    fixture = "".join(" ".join(map(str, line)) + "\n" for line in lines)
    (directory / "input").write_text(fixture)
    with (directory / "log").open("w") as log:
        result = subprocess.run([binary], cwd=directory, text=True, input=fixture,
                                stdout=log, stderr=subprocess.STDOUT, timeout=10)
    trace = iter((directory / "trace").read_text().splitlines())
    free = []
    for index, point in enumerate(draws):
        blocked = any(distance(point, xyz, cell) < r + radius for r, xyz in atoms)
        assert int(next(trace)) == blocked, (name, "atom", index)
        if not blocked:
            free.append(index)
    # A changed occupancy decision can leave integration draws unused.
    # Diagnose the first differing point before reporting leftover input.
    result.check_returncode()
    assert sorted(itertools.chain.from_iterable(groups)) == free, name

    data, = json.loads((directory / "fv-FreeVolume1.json").read_text())
    assert data["sampling"]["hits"] == len(free)
    assert len(data["freevolume"]) == len(groups)
    sphere = 4 * math.pi * radius**3 / 3
    for gid, indices in enumerate(groups):
        points = [draws[i] for i in indices]
        group = data["freevolume"][gid]
        volume = sphere
        if len(points) == 2:
            d = distance(*points, cell)
            cap = radius - d / 2
            volume = 2 * sphere - 2 * math.pi * cap**2 * (radius - cap / 3)
        elif len(points) > 2:
            assert gid == 0 and len(integration) == len(draws)
            hits = 0
            for i, point in enumerate(integration):
                hit = any(distance(point, site, cell) < radius for site in points)
                assert int(next(trace)) == hit, (name, "integration", i)
                hits += hit
            assert group["sampling"]["hits"] == hits
            if box is None:
                box = math.prod(max(axis) - min(axis) + 2 * radius for axis in zip(*points))
            volume = box * (hits / len(integration))
        actual_id, actual_volume, count = next(trace).split()
        assert int(actual_id) == group["id"] == gid
        assert int(count) == group["count"] == len(points)
        assert math.isclose(float(actual_volume), volume, rel_tol=2e-15), (name, gid)
        assert group["volume"] == float(format(volume, ".6g"))
        for i, point in enumerate(points):
            assert tuple(map(float, next(trace).split())) == point, (name, gid, i)
            assert group["locations"][i] == [round(x, 4) for x in point]
    assert next(trace, None) is None
    # When built with profiling, check work as well as the overlap result.
    for line in (directory / "log").read_text().splitlines():
        if line.startswith("FV_PROFILE "):
            counters = dict(item.split("=") for item in line.split()[1:])
            checks = int(counters["atom_checks"])
            assert checks <= len(atoms) * len(draws), name
            if name.startswith("cutoff-") or name == "mixed":
                # All bins are adjacent, with one atom and no duplicate visits.
                assert checks == len(draws), name
            if name == "packed":
                # First hit, second hit, wrapped hit, then three tangencies/misses.
                assert checks == 1 + 2 + 1 + 3, name
            if name == "lattice":
                assert checks < len(atoms) * len(free), name
    print(name, "passed")


origin = (0, 0, 0)
# Face, edge and corner overlaps, two atom radii, and a chain visited 1,2,3
# despite the input order 1,3,2. Tangency is free but connects adjacent sites.
run("periodic", (12, 10, 8), 0.5, [(0.5, origin), (1, (8, 6, 4))],
    [(11.75, 0, 0), (11.75, 9.75, 0), (11.75, 9.75, 7.75),
     (1, 0, 0), (3, 0, 0), (2, 0, 0), (6.5, 6, 4), (9, 6, 4),
     (0.25, 5, 4), (11.75, 5, 4)], [[3, 5, 4], [6], [8, 9]],
    [(x, 0, 0) for x in (0.5, 1, 1.25, 1.5, 1.75, 2, 2.5, 2.75, 3, 3.25)])

# Interleaved bins with different cutoffs. The first and third atoms
# share a bin, and the last draw is tangent to both large and small atoms.
run("packed", (12, 12, 12), 0.25,
    [(0.25, (6.125, 0, 0)), (0.25, origin), (1.25, (5.25, 0, 0)), (0.25, (7.25, 0, 0))],
    [(6.125, 0, 0), (6.6875, 0, 0), (11.875, 0, 0), (6.75, 0, 0)], [[3]])

# With cutoff 1.5 these dimensions give one, two and three cells respectively.
run("mixed", (2, 3, 4.5), 0.75, [(0.75, origin)],
    [(0, 1.5, 0), (0, 1.5, 1.5), (1, 0, 0), (1.75, 2.75, 4.25)], [[0, 1]])
run("one-cell", (1, 1, 1), 0.75, [(0.75, origin)],
    [origin, (0.5, 0.5, 0.5), (0.875, 0.875, 0.875)], [])
# Two cells per axis. Adjacent doubles round to the same printed coordinate.
for radius in (0.25, 0.5):
    cutoff = 0.5 + radius
    side = 2.5 * cutoff
    run(f"cutoff-{radius}", (side,) * 3, radius, [(0.5, origin)],
        [(x, 0, 0) for x in (math.nextafter(cutoff, 0), cutoff,
                             math.nextafter(cutoff, math.inf))], [[1, 2]])

# Keep draws fixed as the probe grows. The last pair wraps around a corner.
for radius, groups in [(0.25, [[0], [1, 2]]), (0.75, [[1, 2]])]:
    run(f"probe-{radius}", (8, 8, 8), radius, [(0.5, (4, 4, 4))],
        [(5, 4, 4), (0.125, 0.125, 0.125), (7.875, 7.875, 7.875)], groups)

# Neighboring cells in all directions, including coordinate wrapping at a
# face. For each lattice site, sample just inside and exactly at its cutoff.
# Keep sites far enough apart that each free point forms a singleton.
atoms = []
draws = []
for i, xyz in enumerate(itertools.product((0, 4, 8, 12), repeat=3)):
    r = (0.25, 0.5, 0.75)[i % 3]
    atoms.append((r, xyz))
    direction = 1 if i % 2 else -1
    for delta in (r + 0.375, r + 0.5):
        point = list(xyz)
        axis = i % 3
        point[axis] = (point[axis] + direction * delta) % 16
        draws.append(tuple(point))
run("lattice", (16,) * 3, 0.5, atoms, draws, [[i] for i in range(1, len(draws), 2)])
run("outside", (12,) * 3, 0.5, [(0.5, (-0.25, 12, 12.25))],
    [(0, 0, 0), (0.75, 0, 0.25), (11.75, 11.75, 0.25)], [[1]])
run("sparse", (1e6,) * 3, 0.25, [(0.25, origin)],
    [(999999.75, 0, 0), (500000, 500000, 500000)], [[1]])
# Coordinates multiple images away must still use the original overlap rule.
run("unwrapped", (12,) * 3, 0.5, [(0.5, (36, -24, 48))],
    [origin, (11.75, 0, 0), (1, 0, 0)], [[2]])

# Larger groups exercise the nonperiodic integration index. Probe the
# strict boundary and empty bins on all three axes of a diagonal chain.
chain = [(i / 2,) * 3 for i in range(32)]
run("diagonal", (40,) * 3, 0.5, [(0.5, (25,) * 3)], chain, [list(range(32))],
    [(x, 0, 0) for x in (math.nextafter(0.5, 0), 0.5, math.nextafter(0.5, 1), 15)]
    + chain[4:18] + [(15, 1, i) for i in range(14)])

# Tangent spheres tile a segment across the seam. Preserve the overlap
# test at x=0 and exclude both exact tangencies at x=0.5.
seam = [(x, 1, 1) for x in [19, *range(15)]]
run("seam", (20,) * 3, 0.5, [(0.5, (10, 10, 10))], seam, [list(range(16))],
    [(x, 1, 1) for x in (0, 0.5, 1, 2, 3, 4, 8, 12, 14, 14.5, -1, -0.5, 0, 1, 2, 3)],
    box=16)

# DFS backtracks between leaves that are not neighbors. Two axes need
# independent image shifts. The four sphere centers span 0.875 per axis.
branch = [(0.25, 0.25, 5), (9.375, 0.25, 5), (0.25, 9.375, 5), (0.25, 0.25, 5.875)]
run("branch", (10,) * 3, 0.5, [(0.5, origin)], branch, [[0, 1, 2, 3]],
    [(-0.625, 0.25, 5), (0.25, -0.625, 5), (-0.625, -0.625, 5), branch[-1]],
    box=1.875**3)

# A winding cycle has no x gap. Test a hit from the opposite face and
# a miss at exact radius, both through the integration grid.
ring = [(0.75*i, 2, 2) for i in range(16)]
run("ring", (12, 8, 8), 0.5, [(0.5, origin)], ring, [list(range(16))],
    [(11.875, 2, 2), (0, 2.5, 2), (11.875, 2.49, 2)] + ring[:13], box=12)

# Both short axes require a full period. Only a diagonal image covers
# the first draw. This three-site group uses the direct scan.
corner = [(0.125, 0.125, 3), (0.875, 0.125, 3), (0.125, 0.875, 3)]
run("corner", (1.5, 1.5, 8), 0.5, [(0.5, origin)], corner, [[0, 1, 2]],
    [(1.4375, 1.4375, 3), (0.875, 0.875, 3), corner[0]], box=1.5**2)
run("opposite-corner", (1.5, 1.5, 8), 0.5, [(0.5, origin)],
    [(1.5-x, 1.5-y, z) for x, y, z in corner], [[0, 1, 2]],
    [(0.0625, 0.0625, 3), (0.625, 0.625, 3), (1.375, 1.375, 3)], box=1.5**2)
