"""Optional PD10 comparison on the two local PIB and BigTest dumps. See TESTING.md."""
import argparse
import gzip
import lzma
import os
from pathlib import Path
import subprocess

import numpy as np
from scipy.spatial import cKDTree

parser = argparse.ArgumentParser(description=__doc__)
for name in ("binary", "debyer", "root", "work"):
    parser.add_argument(name, type=Path)
parser.add_argument("--exclude-types", help="Comma-separated data-file types present in both fixtures")
args = parser.parse_args()
binary, debyer, root, work = (path.resolve() for path in (args.binary, args.debyer, args.root, args.work))
filters = ["--exclude-types", args.exclude_types] if args.exclude_types else []
work.mkdir()
width, cutoff = 0.125, 4
shells = int(cutoff / width)
r = (np.arange(shells) + 0.5) * width


def topology(data, ranges):
    types, molecules = {}, {}
    with data.open() as stream:
        for line in stream:
            if line.startswith("Atoms # full"):
                break
        next(stream)
        for line in stream:
            if not line.strip():
                break
            atom, _, kind = map(int, line.split()[:3])
            types[atom] = kind
    for line in ranges.read_text().splitlines():
        molecule, first, last = map(int, line.split())
        for atom in range(first, last + 1):
            molecules[atom] = molecule
    assert types.keys() == molecules.keys()
    return types, molecules


def snapshot(stream, types, molecules):
    assert next(stream).strip() == "ITEM: TIMESTEP"
    next(stream)
    assert next(stream).strip() == "ITEM: NUMBER OF ATOMS"
    n = int(next(stream))
    assert n == len(types) and next(stream).strip() == "ITEM: BOX BOUNDS pp pp pp"
    lo, hi = np.array([next(stream).split() for _ in range(3)], float).T
    box = hi - lo
    columns = next(stream).split()[2:7]
    assert columns in (["id", "mol", "xs", "ys", "zs"], ["id", "mol", "x", "y", "z"])
    rows = np.array([next(stream).split()[:5] for _ in range(n)], float)
    ids = rows[:, 0].astype(int)
    assert set(ids) == types.keys()
    xyz = rows[:, 2:] * box if columns[2] == "xs" else rows[:, 2:] - lo
    return box, xyz % box, np.array([types[i] for i in ids]), np.array([molecules[i] for i in ids])


def check_counts(rows, box, xyz, types, molecules):
    # Independent periodic search. Recompute distances to exclude cutoff equality.
    i, j = cKDTree(xyz, boxsize=box).query_pairs(cutoff, output_type="ndarray").T
    delta = abs(xyz[i] - xyz[j])
    distance = np.linalg.norm(np.minimum(delta, box - delta), axis=1)
    k = np.floor(distance / width).astype(int)
    intra = molecules[i] == molecules[j]
    low, high = np.minimum(types[i], types[j]), np.maximum(types[i], types[j])
    n = len(types)
    rho = n / np.prod(box)
    labels, populations = np.unique(types, return_counts=True)
    fractions = dict(zip(labels, populations / n))
    pairs = [(a, b) for b in labels for a in labels if a <= b]
    assert rows.shape == (1 + len(pairs), shells, 10)
    for table, pair in zip(rows, [None, *pairs], strict=True):
        mask = k < shells
        share = 1
        if pair:
            a, b = pair
            mask &= (low == a) & (high == b)
            share = fractions[a] * fractions[b] * (1 if a == b else 2)
        np.testing.assert_array_equal(table[:, 0], r)
        for col, chosen, bg in [(1, mask, share), (4, mask & intra, 0), (7, mask & ~intra, share)]:
            counts = 2 * np.bincount(k[chosen], minlength=shells)
            radial = counts / (n * width)
            g = radial / (4 * np.pi * rho * (r**2 + width**2 / 12))
            G = 4 * np.pi * r * rho * (g - bg)
            np.testing.assert_array_equal(np.rint(table[:, col] * n * width), counts)
            np.testing.assert_allclose(table[:, col:col+3], np.column_stack((radial, g, G)),
                                       rtol=1e-12, atol=1e-12)
    print(len(pairs), "type tables,", np.sum(k < shells), "unordered pairs")


def compare(folder, table, box, xyz):
    # CONFIG carries double precision box lengths. All atoms have weight one.
    with (folder / "CONFIG").open("w") as out:
        out.write("PD10\n0 2\n")
        np.savetxt(out, np.diag(box), fmt="%.17g")
        for x, y, z in xyz:
            out.write(f"C\n{x:.17g} {y:.17g} {z:.17g}\n")
    rho = len(xyz) / np.prod(box)
    factor = 1 + width**2 / (12 * r**2)
    midpoint = table[:, 2] * factor
    reduced = table[:, 3] + 4 * np.pi * r * rho * (midpoint - table[:, 2])
    for flag, expected in zip("RgG", (table[:, 1], midpoint, reduced)):
        with (folder / (flag + ".log")).open("w") as log:
            subprocess.run([debyer, "-" + flag, "-w1", f"-r{cutoff}", "-f0",
                            f"-t{cutoff}", f"-s{width}",
                            "-o", flag, "CONFIG"], cwd=folder, stdout=log, stderr=log, check=True)
        centers, values = np.loadtxt(folder / flag).T
        np.testing.assert_array_equal(centers, r)
        np.testing.assert_allclose(values, expected, rtol=5e-6, atol=1e-12)
        print(flag, "max absolute error", max(abs(values - expected)))


for name, data, ranges, dump, opener in [
    ("PIB", "4000000-final.data", "molecules.txt", "dump-000000-2timesteps.lammpstrj.gz", gzip.open),
    ("BigTest", "S0002.data", "Large-molecules.txt", "S0002-nve-fixed2.lammpstrj-2frames.xz", lzma.open),
]:
    data, ranges, dump = (root / name / file for file in (data, ranges, dump))
    types, molecules = topology(data, ranges)
    with opener(dump, "rt") as stream:
        for frame in (1, 2):
            folder = work / f"{name}-{frame}"
            folder.mkdir()
            print(folder.name)
            box, xyz, kinds, membership = snapshot(stream, types, molecules)
            if args.exclude_types:
                keep = ~np.isin(kinds, list(map(int, args.exclude_types.split(","))))
                xyz, kinds, membership = xyz[keep], kinds[keep], membership[keep]
                print(len(xyz), "retained atoms")
            with (folder / "tables").open("w") as out:
                subprocess.run([binary, "-i", data, "-t", dump, "-m", ranges, "--frames", str(frame),
                                *filters, "--type-partials", "--bin-width", str(width), "--rmax", str(cutoff)],
                               stdout=out, check=True, env=dict(os.environ, SLURM_CPUS_PER_TASK="1"))
            labels = sorted(set(kinds))
            headers = [line for line in (folder / "tables").read_text().splitlines()
                       if line.startswith("# Types ")]
            assert headers == [f"# Types {a} {b}" for b in labels for a in labels if a <= b]
            rows = np.loadtxt(folder / "tables").reshape(-1, shells, 10)
            check_counts(rows, box, xyz, kinds, membership)
            compare(folder, rows[0], box, xyz)
