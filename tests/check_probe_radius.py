"""Replay two sparse frames using the Linux/libstdc++ test seed shim."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys

build, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
seed = work / "seed.so"
# Override only the test children's random_device draws, leaving both
# production engines, distributions and convergence criteria intact.
subprocess.run(["c++", "-shared", "-fPIC", "-x", "c++", "-", "-o", seed],
               input=b'extern "C" unsigned _ZNSt13random_device9_M_getvalEv(void*) { return 2; }\n',
               check=True)
(work / "atom.data").write_text("""Single sphere

1 atoms
1 atom types
0 bonds

Masses

1 1 # test

Atoms # full

1 1 1 0 0 0 0

""")
(work / "mol").write_text("1 1 1\n")


def frame(index, side):
    return (f"ITEM: TIMESTEP\n{index}\nITEM: NUMBER OF ATOMS\n1\n"
            "ITEM: BOX BOUNDS pp pp pp\n" + f"0 {side}\n" * 3 +
            "ITEM: ATOMS id mol x y z\n1 1 0 0 0\n")


def run(n, name, radius, args):
    directory = work / f"{name}-{n}"
    directory.mkdir()
    # With seed 2, each batch of 10,000 has one point beyond 0.844
    # cell widths from the origin and two beyond 0.835 (minimum image).
    sides = [(1.02975 + radius) / cutoff for cutoff in (0.844, 0.835)]
    (directory / "dump").write_text(frame(0, sides[0]) + frame(1, sides[1]))
    binary = "TraceHBondsLegacy" if name == "legacy" else "FreeVolume"
    with (directory / "log").open("w") as log:
        subprocess.run([build / "src" / binary, "--verbose", "-i", "../atom.data",
                        "-m", "../mol", "-t", "dump", *args], cwd=directory,
                       env=dict(os.environ, SLURM_CPUS_PER_TASK=str(n), LD_PRELOAD=str(seed)),
                       timeout=15, check=True, stdout=log, stderr=subprocess.STDOUT)
    assert f"Starting {n} threads." in (directory / "log").read_text()
    results = []
    for i, side in enumerate(sides, 1):
        raw = (directory / f"fv-FreeVolume{i}.json").read_bytes()
        results.append(raw)
        data, = json.loads(raw)
        assert data["probe"]["size"] == radius
        assert data["fractional free volume"] == i / 10000
        groups = data["freevolume"]
        assert sum(g["count"] for g in groups) == 2*i
        sphere = 4 * math.pi * radius**3 / 3
        if radius == 0.001 and n == 1:
            # Concurrent frames can interleave their console output.
            log = (directory / "log").read_text()
            total = float(log.split(f"Volume of all groups in {i}: ")[1].split()[0])
            assert math.isclose(total, sphere*2*i, rel_tol=1e-5)
        for index, g in enumerate(groups):
            sites = g["locations"]
            assert len(sites) == g["count"]
            for site in sites:
                distance = math.sqrt(sum(min(x, side-x)**2 for x in site))
                assert distance >= 1.02975 + radius - 0.0001
            volume = g["volume"]
            if len(sites) == 1:
                # After the first group OFmt leaves four decimal places active.
                tolerance = 0.00005 if index else 0
                assert math.isclose(volume, sphere, rel_tol=1e-5, abs_tol=tolerance)
            elif len(sites) == 2:
                d = math.dist(*sites)
                expected = 2*sphere - math.pi*(4*radius+d)*(2*radius-d)**2/12
                assert abs(volume-expected) < 0.001*sphere
            else:
                assert 0.95*sphere < volume < 1.5*sphere
        assert len(groups) == (2*i if radius == 0.001 else 1)
    return results


for workers in (1, 4):
    default = run(workers, "default", 0.75, [])
    explicit = run(workers, "explicit", 0.75, ["--probe-radius", "0.75"])
    legacy = run(workers, "legacy", 0.75, ["--freevolume"])
    assert explicit == legacy == default
    for r in (0.001, 0.5, 1.123456789):
        run(workers, str(r), r, [f"--probe-radius={r}"])
    print(f"Probe radius checks passed with {workers} workers")
