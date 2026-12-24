"""FV08: compare matched draw densities in the PIB cell and its x replica."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import math
import os
import subprocess
import sys

if len(sys.argv) != 3 or sys.flags.optimize:
    sys.exit("Run without -O: check_pocket_density.py OBSERVER_OR_--report RUN_DIRECTORY")
report_only = sys.argv[1] == "--report"
exe = Path(sys.argv[1]).resolve()
out = Path(sys.argv[2]).resolve()
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
radii = ("0.6", "0.75", "0.9")
seeds = (47, 73, 101)
volume = (2 * 27.47454579634347)**3  # Both frames of this fixture, Å³.
draws = (200000, 400000, 800000, 1600000, 3200000, 6400000)


def run(case):
    radius, copies, seed, workers = case
    work = out / f"{radius}-{copies}-{seed}-{workers}"
    work.mkdir()
    env = dict(os.environ, TEST_SEED=str(seed), SLURM_CPUS_PER_TASK=str(workers))
    env.pop("TEST_DOUBLE_X", None)
    if copies == 2:
        env["TEST_DOUBLE_X"] = "1"
    with (work / "log").open("w") as log:
        subprocess.run([exe, "--verbose", "--analyze-pockets", "--max-samples",
                        str(draws[-1] * copies), "--probe-radius", radius,
                        "--atom-radii", root / "examples/PIB.radii",
                        "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
                        "-t", pib / "dump-000000-2timesteps.lammpstrj.gz"],
                       cwd=work, env=env, timeout=1200, check=True,
                       stdout=log, stderr=subprocess.STDOUT)
    assert f"Starting {workers} threads" in (work / "log").read_text()
    print(work.name, flush=True)


def check_tile():
    # Compare the folded query with explicit copies at x=0 and x=25.
    results = []
    for count in (1, 2):
        work = out / f"tile-{count}"
        work.mkdir()
        env = dict(os.environ, SLURM_CPUS_PER_TASK="1", TEST_SEED="47")
        env.pop("TEST_DOUBLE_X", None)
        if count == 1:
            env["TEST_DOUBLE_X"] = "1"
        (work / "mol").write_text(f"1 1 {count}\n")
        (work / "map").write_text("1 4\n")
        (work / "data").write_text(
            f"Tile control\n\n{count} atoms\n1 atom types\n0 bonds\n\nMasses\n\n"
            "1 1 # test\n\nAtoms # full\n\n" +
            "".join(f"{i+1} 1 1 0 {25*i} 0 0\n" for i in range(count)) + "\n")
        (work / "dump").write_text(
            f"ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n{count}\n"
            f"ITEM: BOX BOUNDS pp pp pp\n0 {25*count}\n0 25\n0 25\n"
            "ITEM: ATOMS id mol x y z\n" +
            "".join(f"{i+1} 1 {25*i} 0 0\n" for i in range(count)))
        with (work / "log").open("w") as log:
            subprocess.run([exe, "--max-samples", "80000", "--atom-radii", "map",
                            "-i", "data", "-m", "mol", "-t", "dump", "--analyze-pockets"],
                           env=env, cwd=work, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=120)
        results.append((work / "frame-1").read_bytes())
    assert results[0] == results[1]
    assert 0 < int(results[0].splitlines()[1].split()[1]) < 80000


if not report_only:
    out.mkdir()
    check_tile()
    control = subprocess.check_output([exe], cwd=out, text=True).splitlines()
    assert control[-1].split()[3:] == ["2", "1", "5", "1", "1", "0.666667"]
    with ThreadPoolExecutor(max_workers=3) as pool:
        list(pool.map(run, product(radii, (1, 2), seeds, (4,))))
    for copies in (1, 2):
        run(("0.75", copies, seeds[0], 1))


# A single, specified region of accessible center positions. This controls
# detection only. It says nothing about the topology of the sampled graph.
feature = 4 * math.pi * 0.60**3 / 3
for copies in (1, 2):
    for frame in (1, 2):
        files = [out / f"0.75-{copies}-{seeds[0]}-{n}/frame-{frame}" for n in (1, 4)]
        assert files[0].read_bytes() == files[1].read_bytes()
    budget = math.ceil(math.log(0.05) / math.log1p(-feature / (volume * copies)))
    print(copies, "cell(s), minimum draws for 95% detection:", budget)


def changes(path, copies):
    rows = [line.split() for line in path.read_text().splitlines()[1:]]
    assert [int(r[0]) for r in rows] == [80000] + [d * copies for d in draws]
    previous = 0
    old_share = 0.0
    for row in rows:
        n, sites = map(int, row[:2])
        groups, singletons, largest, merges, new = map(int, row[3:8])
        joined = float(row[8])
        assert math.isclose(float(row[2]), sites / (volume * copies), rel_tol=6e-6)
        assert 1 <= largest <= sites <= n and 0 <= singletons <= groups <= sites
        assert previous - merges + new == groups and 0 <= joined <= 1
        share = largest / sites
        if n >= 2 * draws[0] * copies:
            yield (joined, abs(share - old_share), merges / previous, new / previous,
                   merges, new, float(row[2]))
        previous, old_share = groups, share


# Preselected screening tolerances. Require both final doublings to pass
# for every frame and seed at both volumes before flagging a plateau.
for radius in radii:
    final_steps = []
    stable = True
    quiet = True
    for copies in (1, 2):
        series = [list(changes(out / f"{radius}-{copies}-{seed}-4/frame-{frame}", copies))
                  for seed, frame in product(seeds, (1, 2))]
        for d, step in zip(draws[1:], zip(*series), strict=True):
            pairs, share, mergers, discoveries, lost, new, density = zip(*step)
            bulk = max(pairs) <= 0.01 and max(share) <= 0.005
            turnover = max(mergers) <= 0.05 and max(discoveries) <= 0.05
            if d >= draws[-2]:
                final_steps.extend(step)
                stable &= bulk
                quiet &= turnover
            print(radius, copies, d * copies, f"sites/A3={min(density):.3f}-{max(density):.3f}",
                  f"joined={max(pairs):.6f} share_delta={max(share):.6f}",
                  f"lost={min(lost)}-{max(lost)} new={min(new)}-{max(new)}",
                  f"max_lost_rate={max(mergers):.4f} max_new_rate={max(discoveries):.4f}",
                  f"bulk={bulk} turnover={turnover}")
    print(radius, "bulk plateau:", stable, "low turnover:", quiet)
    pairs, share, mergers, discoveries, *_ = zip(*final_steps)
    print(radius, f"max pairs {max(pairs):.2%}, max share change {100*max(share):.2f} pp,",
          f"mergers {min(mergers):.1%}-{max(mergers):.1%},",
          f"discoveries {min(discoveries):.1%}-{max(discoveries):.1%}")
