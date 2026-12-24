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
    return min(math.dist(a, [x + shift * side for x, shift, side in zip(b, image, cell)])
               for image in itertools.product((-1, 0, 1), repeat=3))


def run(name, cell, radius, atoms, draws, groups, integration=()):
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
            # The sole integrated group is a straight chain away from the seam.
            assert gid == 0 and len(integration) == len(draws)
            hits = 0
            for i, point in enumerate(integration):
                hit = any(math.dist(point, site) < radius for site in points)
                assert int(next(trace)) == hit, (name, "integration", i)
                hits += hit
            assert group["sampling"]["hits"] == hits
            volume = 3 * (hits / len(integration))  # 3 x 1 x 1 integration box
        actual_id, actual_volume, count = next(trace).split()
        assert int(actual_id) == group["id"] == gid
        assert int(count) == group["count"] == len(points)
        assert math.isclose(float(actual_volume), volume, rel_tol=2e-15), (name, gid)
        assert group["volume"] == float(format(volume, ".6g"))
        for i, point in enumerate(points):
            assert tuple(map(float, next(trace).split())) == point, (name, gid, i)
            assert group["locations"][i] == [round(x, 4) for x in point]
    assert next(trace, None) is None
    print(name, "passed")


origin = (0, 0, 0)
# Face, edge and corner overlaps, two atom radii, and a chain visited 1,2,3
# despite the input order 1,3,2. Tangency is free but connects adjacent sites.
run("periodic", (12, 10, 8), 0.5, [(0.5, origin), (1, (8, 6, 4))],
    [(11.75, 0, 0), (11.75, 9.75, 0), (11.75, 9.75, 7.75),
     (1, 0, 0), (3, 0, 0), (2, 0, 0), (6.5, 6, 4), (9, 6, 4),
     (0.25, 5, 4), (11.75, 5, 4)], [[3, 5, 4], [6], [8, 9]],
    [(x, 0, 0) for x in (0.5, 1, 1.25, 1.5, 1.75, 2, 2.5, 2.75, 3, 3.25)])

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
