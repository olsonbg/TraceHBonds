"""Run after the CI seed shim, sparse fixtures and topology driver are built."""
import os
from pathlib import Path
import subprocess
import sys

build, run = (Path(arg).resolve() for arg in sys.argv[1:])
ids = run / "ids"
work = run / "molecules"
work.mkdir()
base = (ids / "atoms").read_text()
prefix = base.split("51 1 3")[0].replace("3 atoms", "5 atoms").replace("1 bonds", "2 bonds")
atoms = ["51 1 3", "90 0 3", "11 1 1", "29 4000000000 2", "73 0 3"]
bonds = ["1 1 11 29", "2 1 51 73"]
expected = {11: 1, 29: 4000000000, 51: 1, 73: 2, 90: 3}
ranges = work / "topology-ranges"
ranges.write_text("".join(f"{m} {a} {a}\n" for a, m in expected.items()))


def execute(label, args, workers=1, status=0):
    folder = work / label
    folder.mkdir()
    result = subprocess.run(args, cwd=folder, capture_output=True, text=True, timeout=15,
                            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers),
                                     LD_PRELOAD=str(run / "probes/seed.so")))
    (folder / "log").write_text(result.stdout + result.stderr)
    assert result.returncode == status, folder
    return result


for step in (1, -1):
    data = work / f"data{step}"
    data.write_text(prefix + "".join(row + " 0 0 0 0\n" for row in atoms[::step]) +
                    "\nBonds\n\n" + "\n".join(bonds[::step]) + "\n\n")
    for extra in ([], [ranges]):
        result = execute(f"map-{step}-{len(extra)}", [run / "lammps_molecules", data, *extra])
        rows = [line.split() for line in result.stdout.splitlines() if line.startswith("MAP ")]
        assert {int(a): int(m) for _, a, m in rows} == expected

for n, text in enumerate(["-1 11 11", "1 29 11", "1 11 11\n2 11 11", "1 11 11"]):
    bad = work / f"ranges{n}"
    bad.write_text(text + "\n")
    result = execute(f"range-error{n}", [run / "lammps_molecules", data, bad], status=1)
    assert str(bad if n != 3 else data) in result.stderr

duplicate = work / "duplicate"
duplicate.write_text(base.replace("51 1 3", "11 1 3"))
result = execute("duplicate-error", [run / "lammps_molecules", duplicate], status=1)
assert f"{duplicate}:16: Duplicate atom ID 11" in result.stderr

# Dump molecule IDs are all 1. The data file assigns two independent zero IDs.
data = work / "sparse"
data.write_text(base.replace("51 1 3", "51 37 3").replace("11 1 1", "11 0 1")
                .replace("29 1 2", "29 0 2"))
ranges = work / "ranges"
ranges.write_text("1 11 11\n2 29 29\n37 51 51\n")
from_data = ["--use-molecule-ids"]
from_file = ["--molecules", ranges]
dump = ["-t", ids / "crossing"]
hb = ["-H", "hydrogen", "-A", "acceptor", "-r", "2.5", "-a", "90",
      "-p", "hb", "-s", ".dat", "--list", "--angles", "--lengths"]
for binary, options in [("TraceHBonds", hb),
                        ("FreeVolume", ["--atom-radii", ids / "map", "--max-samples", "10000"])]:
    command = [build / "src" / binary, *options, "-i", data]
    reference = None
    for workers in (1, 4):
        for mode, source in [("file", from_file), ("data", from_data)]:
            name = f"{binary}-{workers}-{mode}"
            result = execute(name, [*command, *dump, *source], workers)
            if binary == "TraceHBonds":
                output = {p.name: sorted(p.read_text().splitlines())
                          for p in (work / name).glob("hb*.dat")}
                assert [row.split() for row in output["hb-list.dat"]] == [
                    [str(f), "Molecule1", "Atom11", "Molecule2", "Atom29", "Molecule37", "Atom51"]
                    for f in (0, 1)]
            else:
                output = sorted(line for line in result.stdout.splitlines() if line.startswith("Frame "))
                assert [line.split()[1] for line in output if "Free-volume found" in line] == ["1:", "2:"]
            if reference is None:
                reference = output
            assert output == reference, name
    for n, args in enumerate([dump, from_data, dump + from_file + from_data,
                              dump + from_data + from_file]):
        result = execute(f"{binary}-options{n}", [*command, *args, "--verbose"], status=1)
        assert "exactly one" in result.stderr and "Starting " not in result.stdout
    for n, token in enumerate(["-1", "1.2", "7x", "4294967296", "bad", ""]):
        path = work / f"{binary}-bad{n}"
        path.write_text(base.replace("51 1 3 0 0 0 0", f"51 {token} 3"))
        result = execute(f"{binary}-id{n}", [*command[:-1], path, *dump, *from_data], status=1)
        assert f"{path}: Error on line 15." in result.stderr and "molecule ID" in result.stderr

execute("legacy", [build / "src/TraceHBondsLegacy", "-i", data, *dump, *from_file,
                   *from_data, *hb], status=1)
print("Topology maps, molecule sources, reader errors and one/four-worker comparisons passed")
