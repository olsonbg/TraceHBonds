"""Compare temporary and retained LAMMPS jobs. Run with core dumps disabled."""
import os
from pathlib import Path
import subprocess
import sys

if len(sys.argv) != 4:
    sys.exit("Usage: audit_lammps_indexing.py BUILD CHECK_LAMMPS NEW_DIRECTORY")
build, probe, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
# Donor, hydrogen, acceptor, unselected spectator. Only frame zero bonds.
positions = [(1, 2, 4, 5), (1, 2, 7, 8)]
ordered = (0, 1, 2, 3)
cases = {
    "zero-control": ((0, 1, 2, 3), ordered),
    "zero-shuffled": ((0, 1, 2, 3), (0, 2, 1, 3)),
    "one-ordered": ((1, 2, 3, 4), ordered),
    "one-shuffled": ((1, 2, 3, 4), (0, 2, 1, 3)),
    "one-last": ((1, 2, 3), (0, 1, 2)),
    "sparse": ((11, 29, 51), (1, 2, 0)),
}


def fixture(folder, ids, order):
    folder.mkdir()
    topology = list(reversed(range(len(ids))))
    atoms = "".join(f"{ids[i]} 1 {i+1} 0 0 0 0\n" for i in topology)
    masses = ["16 # donor", "1 # hydrogen", "16 # acceptor", "12 # spectator"]
    types = "".join(f"{i+1} {masses[i]}\n" for i in range(len(ids)))
    (folder / "data").write_text(
        f"R08\n\n{len(ids)} atoms\n{len(ids)} atom types\n1 bonds\n\nMasses\n\n{types}"
        f"\nAtoms # full\n\n{atoms}\nBonds\n\n1 1 {ids[0]} {ids[1]}\n\n")
    (folder / "mol").write_text("".join(f"{i+1} {a} {a}\n" for i, a in enumerate(ids)))
    with (folder / "dump").open("w") as dump:
        for f, x in enumerate(positions):
            dump.write(f"ITEM: TIMESTEP\n{f}\nITEM: NUMBER OF ATOMS\n{len(ids)}\n"
                       "ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\nITEM: ATOMS id mol x y z\n")
            for i in order:
                dump.write(f"{ids[i]} 1 {x[i]} 0 0\n")


def run(folder, binary, workers, mode, diagnostic=None):
    out = folder / f"{binary}-{workers}-{mode}"
    out.mkdir()
    args = ["-i", "../data", "-m", "../mol", "-t", "../dump", "--verbose",
            "-H", "hydrogen", "-A", "acceptor", "-r", "2.5", "-a", "90",
            "-p", "hb", "-s", ".dat", "--list", "--angles", "--lengths"]
    if mode == "retained":
        args.append("--sizehist")
    result = subprocess.run([build / "src" / binary, *args], cwd=out, timeout=15,
                            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                            capture_output=True, text=True)
    (out / "stdout").write_text(result.stdout)
    (out / "stderr").write_text(result.stderr)
    if diagnostic:
        # R17 preserves hydrogen-bond CLI status. Reject crashes and partial output.
        if (result.returncode not in (0, 1) or diagnostic not in result.stderr
                or any(out.glob("hb*.dat"))):
            sys.exit(f"Unexpected reader failure behavior in {out}")
        return
    if result.returncode or result.stderr:
        return f"exit {result.returncode}: {result.stderr.strip()}"
    if f"Starting {workers} threads." not in result.stdout.splitlines():
        sys.exit(f"Unexpected worker count in {out}")
    if f"SaveMemory: {int(mode == 'temporary')}" not in result.stdout:
        sys.exit(f"Unexpected storage policy in {out}")
    if not (out / "hb-list.dat").exists():
        return []
    tables = [(out / f"hb-{name}.dat").read_text().splitlines()
              for name in ("list", "lengths", "angles")]
    return sorted((row.split(), float(length), float(angle))
                  for row, length, angle in zip(*tables, strict=True))


failures = 0
for name, (ids, order) in cases.items():
    folder = work / name
    fixture(folder, ids, order)
    for mode in ("retained", "temporary"):
        text = subprocess.check_output([probe, mode, folder / "dump", *map(str, reversed(ids))],
                                       timeout=15, text=True)
        (folder / mode).write_text(text)
        actual = [(int(f), int(atom), x) for f, atom, slot, x in
                  (line.split() for line in text.splitlines())]
        expected = [(f, ids[i], str(x[i])) for f, x in enumerate(positions)
                    for i in reversed(range(len(ids)))]
        if actual != expected:
            print(name, mode, "coordinate mismatch", actual)
            failures += 1
    expected_row = f"0 Molecule1 Atom{ids[0]} Molecule2 Atom{ids[1]} Molecule3 Atom{ids[2]}"
    for binary in ("TraceHBonds", "TraceHBondsLegacy"):
        for workers in (1, 4):
            retained = run(folder, binary, workers, "retained")
            temporary = run(folder, binary, workers, "temporary")
            if retained != [(expected_row.split(), 2, 180)] or temporary != retained:
                failures += 1
                print(name, binary, workers, "retained", retained, "temporary", temporary)
print(f"{failures} failed comparisons across {len(cases)} fixtures")
if failures:
    sys.exit(1)

# Check that a rejected frame never enters the queue, even after a valid job.
ids, order = cases["sparse"]
dump = (work / "sparse" / "dump").read_text()
first = dump[:dump.index("ITEM: TIMESTEP", 1)]
errors = {
    "unknown": (first.replace("51 1 4", "52 1 4"), "Unknown LAMMPS atom ID 52"),
    "duplicate": (first.replace("51 1 4", "29 1 4"), "Duplicate LAMMPS atom ID 29"),
    "missing": (first.replace("ATOMS\n3\n", "ATOMS\n2\n"), "atom count does not match"),
    "truncated": (first.rsplit("11 1 1", 1)[0], "Incomplete LAMMPS coordinate row"),
}
for error, (bad, diagnostic) in errors.items():
    for complete in (0, 1):
        folder = work / f"{error}-{complete}"
        fixture(folder, ids, order)
        (folder / "dump").write_text(first * complete + bad)
        for mode in ("temporary", "retained"):
            command = "reject" if mode == "temporary" else "reject-retained"
            result = subprocess.run([probe, command, str(complete), folder / "dump",
                                     *map(str, reversed(ids))], capture_output=True, text=True, timeout=15)
            (folder / f"probe-{mode}.log").write_text(result.stdout + result.stderr)
            if result.returncode or diagnostic not in result.stderr:
                sys.exit(f"Failed {mode} queue or frame metadata check in {folder}")
            for binary in ("TraceHBonds", "TraceHBondsLegacy"):
                for workers in (1, 4):
                    run(folder, binary, workers, mode, diagnostic)
print("Malformed first and second frames rejected without publishing incomplete jobs")
