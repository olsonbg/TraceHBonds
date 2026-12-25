"""Run after the CI seed shim, sparse fixtures and topology driver are built."""
from itertools import permutations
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

for n, text in enumerate(["-1 11 11", "1 29 11", "1 11 11\n2 11 11", "1 11 11",
                          "+4294967296 11 11", "+ 11 11", "1 11 11x"]):
    bad = work / f"ranges{n}"
    bad.write_text(text + "\n")
    result = execute(f"range-error{n}", [run / "lammps_molecules", data, bad], status=1)
    assert str(bad if n != 3 else data) in result.stderr

duplicate = work / "duplicate"
duplicate.write_text(base.replace("51 1 3", "11 1 3"))
result = execute("duplicate-error", [run / "lammps_molecules", duplicate], status=1)
assert f"{duplicate}:16: Duplicate atom ID 11" in result.stderr

# A ring with a branch, a separate pair, an isolated atom and a chain.
# A single crosslink joins the chain to the ring, changing later IDs.
from_bonds = ["--molecules-from-bonds"]
edges = [(51, 11), (73, 51), (11, 73), (51, 90), (100, 105), (88, 34)]
groups = {90: 1, 29: 2, 105: 4, 51: 1, 88: 3, 73: 1, 34: 3, 100: 4, 11: 1}
for case, links, mapping in [
    ("ring", edges, groups),
    ("joined", edges + [(100, 90)], {a: 1 if m == 4 else m for a, m in groups.items()}),
    ("isolated", [], {a: i for i, a in enumerate(sorted(groups), 1)}),
]:
    definitions = work / f"{case}-ranges"
    definitions.write_text("".join(f"{m} {a} {a}\n" for a, m in mapping.items()))
    header = prefix.replace("5 atoms", f"{len(mapping)} atoms").replace("2 bonds", f"{len(links)} bonds")
    rows = [f"{a} {mapping[a]} 1 0 0 0 0\n" for a in groups]
    pairs = [f"{i} 1 {a} {b}\n" for i, (a, b) in enumerate(links, 1)]
    for step in (1, -1):
        path = work / f"{case}{step}"
        path.write_text(header + "".join(rows[::step]) +
                        ("\nBonds\n\n" + "".join(pairs[::step]) if pairs else "") + "\n")
        for mode, extra in [("file", [definitions]), ("data", []), ("bonds", from_bonds)]:
            result = execute(f"{case}{step}-{mode}", [run / "lammps_molecules", path, *extra])
            actual = [line for line in result.stdout.splitlines() if line.startswith("MAP ")]
            assert actual == [f"MAP {a} {mapping[a]}" for a in sorted(mapping)]
            if not links and mode == "bonds":
                assert f"{path}: Warning: no bonds found" in result.stderr
            else:
                assert not result.stderr, result.stderr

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
    # v3.0.0 accepted --molecule and shorter unique prefixes. Only
    # FreeVolume already had a second --m option (--max-samples).
    signed = work / f"{binary}-signed"
    signed.write_text("+1 +11 +11# donor\n2 29 29\n37 51 51\n")
    for length in range(1, len("molecules")):
        option = "--" + "molecules"[:length]
        ambiguous = binary == "FreeVolume" and length == 1
        execute(f"{binary}-prefix-{length}", [*command, *dump, option, signed],
                status=1 if ambiguous else 0)
    # The original topology and dump both say 1 for every atom. Only
    # the 11-29 bond should group atoms, even when a hydrogen bond forms.
    linked = work / f"{binary}-linked"
    linked.write_text(base.replace("51 1 3", "51 2 3"))
    linked_ranges = work / f"{binary}-linked-ranges"
    linked_ranges.write_text("1 11 11\n1 29 29\n2 51 51\n")
    for case, hydrogen, acceptor, sources in [
        ("zero", "Molecule2", "Molecule37", [("file", data, from_file), ("data", data, from_data)]),
        ("linked", "Molecule1", "Molecule2", [("file", linked, ["-m", linked_ranges]),
                                             ("data", linked, from_data), ("bonds", ids / "atoms", from_bonds)]),
    ]:
        reference = None
        for workers in (1, 4):
            for mode, topology, source in sources:
                name = f"{case}-{binary}-{workers}-{mode}"
                result = execute(name, [*command[:-1], topology, *dump, *source], workers)
                if binary == "TraceHBonds":
                    output = {p.name: sorted(p.read_text().splitlines())
                              for p in (work / name).glob("hb*.dat")}
                    assert [row.split() for row in output["hb-list.dat"]] == [
                        [str(f), "Molecule1", "Atom11", hydrogen, "Atom29", acceptor, "Atom51"]
                        for f in (0, 1)]
                else:
                    output = sorted(line for line in result.stdout.splitlines() if line.startswith("Frame "))
                    assert [line.split()[1] for line in output if "Free-volume found" in line] == ["1:", "2:"]
                if reference is None:
                    reference = output
                assert output == reference, name
    conflicts = [dump + a + b for a, b in permutations([from_file, from_data, from_bonds], 2)]
    for n, args in enumerate([dump, from_data, from_bonds, *conflicts]):
        result = execute(f"{binary}-options{n}", [*command, *args, "--verbose"], status=1)
        assert "exactly one" in result.stderr and "Starting " not in result.stdout
    for n, token in enumerate(["-1", "1.2", "7x", "4294967296", "bad", ""]):
        path = work / f"{binary}-bad{n}"
        path.write_text(base.replace("51 1 3 0 0 0 0", f"51 {token} 3"))
        result = execute(f"{binary}-id{n}", [*command[:-1], path, *dump, *from_data], status=1)
        assert f"{path}: Error on line 15." in result.stderr and "molecule ID" in result.stderr

# Equal IDs on separate rows now represent one molecule in the dedicated
# tools. Legacy still counts a switch between the two row objects.
repeated = work / "repeated"
repeated.write_text("1 11 11\n1 29 29\n1 51 51\n")
for binary, switches in [("TraceHBonds", 0), ("TraceHBondsLegacy", 1)]:
    label = f"{binary}-switches"
    execute(label, [build / "src" / binary, "-i", data, *dump, "-m", repeated, *hb, "--sizehist"])
    # The second frame crosses the boundary and only the dedicated
    # periodic angle policy finds that bond. Compare the shared first frame.
    report = (work / label / "hb1.dat").read_text()
    assert f"(switching) : {switches}\n" in report, label

# The combined parser keeps the last filename, even after an empty one.
execute("legacy-last", [build / "src/TraceHBondsLegacy", "-i", data, *dump,
                        "-m", "", "--molecule", repeated, *hb, "--sizehist"])
assert (work / "legacy-last/hb1.dat").read_bytes() == (
    work / "TraceHBondsLegacy-switches/hb1.dat").read_bytes()

execute("legacy", [build / "src/TraceHBondsLegacy", "-i", data, *dump, *from_file,
                   *from_data, *hb], status=1)
execute("legacy-bonds", [build / "src/TraceHBondsLegacy", "-i", data, *dump, *from_file,
                         *from_bonds, *hb], status=1)
print("Topology maps, molecule sources, reader errors and one/four-worker comparisons passed")
