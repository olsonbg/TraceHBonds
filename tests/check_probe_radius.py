"""Replay two sparse frames using the Linux/libstdc++ test seed shim."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys

build, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
pib = Path(__file__).resolve().parents[1] / "examples" / "PIB.radii"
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


def run(n, name, radius, args, limit=None, blocked=False, pockets=True):
    directory = work / f"{name}-{n}"
    directory.mkdir()
    # With seed 2, each batch of 10,000 has one point beyond 0.844
    # cell widths from the origin and two beyond 0.835 (minimum image).
    sides = [(1.02975 + radius) / cutoff for cutoff in (0.844, 0.835)]
    if blocked:
        sides = [1.0, 1.0]
    if name == "open":
        sides = [10000.0, 10000.0]  # All first-batch draws accessible with seed 2.
    if limit is not None:
        args = [*args, "--max-samples", str(limit)]
    (directory / "dump").write_text(frame(0, sides[0]) + frame(1, sides[1]))
    binary = "TraceHBondsLegacy" if name == "legacy" else "FreeVolume"
    if binary == "FreeVolume":
        args = [*args, "--atom-radii", pib]
        if pockets:
            args.append("--analyze-pockets")
    with (directory / "log").open("w") as log:
        subprocess.run([build / "src" / binary, "--verbose", "-i", "../atom.data",
                        "-m", "../mol", "-t", "dump", *args], cwd=directory,
                       env=dict(os.environ, SLURM_CPUS_PER_TASK=str(n), LD_PRELOAD=str(seed)),
                       timeout=15, check=True, stdout=log, stderr=subprocess.STDOUT)
    log = (directory / "log").read_text()
    assert f"Starting {n} threads." in log
    assert ("outside the suggested range" in log) == (radius < 0.1 or radius > 3)
    assert ("without convergence" in log) == (blocked or limit is not None)
    rule = "confidence" if "confidence" in args else "legacy"
    # In the integration case the cell converges on its last full batch
    # while a pocket independently exhausts its draw budget.
    status = "capped" if blocked or limit in (10001, 20001) else "converged"
    if binary == "FreeVolume":
        suffix = ", pocket resolution unverified" if pockets else ""
        for i in (1, 2):
            assert log.count(f"Frame {i}: FFV {status} ({rule}){suffix}\n") == 1
    else:
        assert ": FFV " not in log
    if not pockets:
        assert "pocket resolution" not in log
        assert not list(directory.glob("*.json"))
        assert "Groups found" not in log and "Volume of all groups" not in log
        for frame_id in (1, 2):
            draws = limit or (10000 if name == "open" else 20000)
            hits = draws if name == "open" else frame_id * (draws // 10000)
            assert (f"Frame {frame_id}: Free-volume found {hits} times out of "
                    f"{draws} samples -- {100*(hits/draws):g}%") in log
            if limit:
                assert log.count(f"Warning: frame {frame_id} reached --max-samples {limit} ") == 1
        return
    results = []
    for i, side in enumerate(sides, 1):
        raw = (directory / f"fv-FreeVolume{i}.json").read_bytes()
        results.append(raw)
        data, = json.loads(raw)
        if binary == "FreeVolume":
            assert data["cell stopping"] == rule
            assert data["cell status"] == status
            assert data["pocket resolution"] == "unverified"
        else:
            assert not {"cell stopping", "cell status", "pocket resolution"} & data.keys()
        assert data["probe"]["size"] == radius
        if blocked or limit == 10001 or name == "sparse":
            hits = 0 if blocked else i * (limit // 10000)
            count = limit or 10000000
            assert data["sampling"] == {"samples": count, "hits": hits, "converged": False}
            assert math.isclose(data["fractional free volume"], hits/count, rel_tol=1e-5)
            assert sum(g["count"] for g in data["freevolume"]) == hits
            if not hits:
                assert data["freevolume"] == []
            continue
        assert "sampling" not in data
        assert data["fractional free volume"] == i / 10000
        groups = data["freevolume"]
        assert sum(g["count"] for g in groups) == 2*i
        sphere = 4 * math.pi * radius**3 / 3
        if radius == 0.001 and n == 1:
            # Concurrent frames can interleave their console output.
            total = float(log.split(f"Volume of all groups in {i}: ")[1].split()[0])
            assert math.isclose(total, sphere*2*i, rel_tol=1e-5)
        for g in groups:
            sites = g["locations"]
            assert len(sites) == g["count"]
            for site in sites:
                distance = math.sqrt(sum(min(x, side-x)**2 for x in site))
                assert distance >= 1.02975 + radius - 0.0001
            if limit == 20000 and i == 2:
                info = g["sampling"]
                assert info["samples"] == limit and info["converged"] is False
                assert 0 < info["hits"] < limit
            else:
                assert "sampling" not in g
            volume = g["volume"]
            if len(sites) == 1:
                assert math.isclose(volume, sphere, rel_tol=1e-5)
            elif len(sites) == 2:
                d = math.dist(*sites)
                expected = 2*sphere - math.pi*(4*radius+d)*(2*radius-d)**2/12
                assert abs(volume-expected) < 0.001*sphere
            else:
                assert 0.95*sphere < volume < 1.5*sphere
        assert len(groups) == (2*i if radius == 0.001 else 1)
    return results


for workers in (1, 4):
    run(workers, "cell", 0.75, [], pockets=False)
    run(workers, "cell-partial", 0.75, [], limit=10001, pockets=False)
    default = run(workers, "default", 0.75, [])
    explicit = run(workers, "explicit", 0.75, ["--probe-radius", "0.75"])
    legacy = run(workers, "legacy", 0.75, ["--freevolume"])
    assert run(workers, "legacy-rule", 0.75, ["--cell-stopping=legacy"]) == default
    confidence = ["--cell-stopping", "confidence"]
    run(workers, "open", 0.75, confidence, pockets=False)
    run(workers, "sparse-cell", 0.75, confidence, limit=20001, pockets=False)
    run(workers, "sparse", 0.75, confidence, limit=20001)
    run(workers, "blocked-confidence", 0.75, confidence, limit=20001, blocked=True)
    assert explicit == default
    def without_status(raw):
        frame, = json.loads(raw)
        for key in ("cell stopping", "cell status", "pocket resolution"):
            del frame[key]
        return frame

    assert json.loads(legacy[0]) == [without_status(default[0])]
    # Frame two integrates four sites. Only its stopping rule differs.
    old, = json.loads(legacy[1])
    new = without_status(default[1])
    assert old["freevolume"][0].pop("volume") == 2.00443
    assert new["freevolume"][0].pop("volume") == 1.99914
    assert old == new
    for r in (0.001, 0.5, 1.123456789):
        run(workers, str(r), r, [f"--probe-radius={r}"])
    run(workers, "partial", 0.75, [], limit=10001)
    run(workers, "integration", 0.75, [], limit=20000)
    for r, limit in ((0.1, 1), (3, 10000), (3.1, 20001)):
        run(workers, f"blocked-{r}", r, ["--probe-radius", str(r)], limit, blocked=True)
    run(workers, "blocked-default", 0.75, [], blocked=True)
    print(f"Probe and sampling checks passed with {workers} worker(s)")
