"""Check standalone export against the R19 and R20 fixtures generated in CI."""
import bz2
import gzip
import lzma
from itertools import permutations
from pathlib import Path
import resource
import signal
import subprocess
import sys

build, run = (Path(arg).resolve() for arg in sys.argv[1:])
binary = build / "src/MolAssign"
fixtures = run / "molecules"
work = run / "molassign"
work.mkdir()


def invoke(label, args, status):
    result = subprocess.run([binary, "--verbose", *args], cwd=work, text=True,
                            capture_output=True, timeout=15)
    (work / f"{label}.log").write_text(result.stdout + result.stderr)
    assert result.returncode == status and "Starting " not in result.stdout, label
    return result


data = fixtures / "ring1"
ranges = fixtures / "ring-ranges"
sources = [["--molecules", ranges], ["--use-molecule-ids"], ["--molecules-from-bonds"]]
original = {p: p.read_bytes() for p in (data, ranges, fixtures / "ring-1")}
for n, source in enumerate(sources):
    for step in (1, -1):
        label = f"ring-{n}-{step}"
        dest = work / f"{label}.map"
        invoke(label, ["--input", fixtures / f"ring{step}", *source, "--output-map", dest], 0)
        assert dest.read_bytes() == (b"# AtomID MoleculeID\n11 1\n29 2\n34 3\n51 1\n73 1\n"
                                     b"88 3\n90 1\n100 4\n105 4\n"), label

invoke("sparse", ["-i", fixtures / "data1", *sources[1], "--output-map", "sparse.map"], 0)
assert (work / "sparse.map").read_bytes() == (
    b"# AtomID MoleculeID\n11 1\n29 4000000000\n51 1\n73 2\n90 3\n")

# Even aliases to the data and ranges must be safe.
alias = work / "alias"
alias.symlink_to(data)
for n, path in enumerate([data, ranges, alias, work / "sparse.map", work / "missing/output"]):
    result = invoke(f"unsafe-{n}", ["-i", data, "-m", ranges, "--output-map", path], 1)
    assert str(path) in result.stderr
assert all(path.read_bytes() == content for path, content in original.items())

out = work / "invalid.map"
base = ["-i", data, "--output-map", out]
for n, args in enumerate([base, ["-i", data, *sources[1]], ["--output-map", out, *sources[2]],
                          [*base, *sources[1], "-t", "dump"], [*base, *sources[2], "extra"],
                          [*base, *sources[1], "--output-map", out],
                          *[base + a + b for a, b in permutations(sources, 2)]]):
    invoke(f"invalid-{n}", args, 1)
    assert not out.exists()

bad = fixtures / "duplicate"
result = invoke("duplicate", ["-i", bad, *sources[1], "--output-map", out], 1)
assert f"{bad}:16: Duplicate atom ID" in result.stderr and not out.exists()
print("MolAssign maps, input protection and error checks passed")

# Independent expected bytes, including mixed line endings, trailing spaces,
# image flags, a comment between rows and a final line with no newline.
header = (b"Rewrite example\r\n\r\n3 atoms\n1 atom types\n1 bonds\n\n"
          b"Masses\n\n1 12.010 # carbon\n\nAtoms # full\r\n\r\n")
tail = (b"\r\nBonds\n\n1 1 29 11 # keep this bond\n\nVelocities\n\n"
        b"51 3.000 0 0\n11 2.5 -1 0\n29 0 0 0")


def document(a, b, c):
    return (header + b"  51\t " + a + b" 1 -0.00300 1.0e-6 2 3 1 -1 0  # keep 0\r\n"
            b"  # 11 888 1\n\t11   " + b + b"\t1 +0.10 -0.0 0 2   \n"
            b"29 " + c + b"  1 0 3.45 6 7 # last\r\n" + tail)


raw = document(b"0", b"888", b"0")
custom = work / "custom-ranges"
custom.write_bytes(b"42 51 51\n4000000000 11 11\n42 29 29\n")
for label, source, expected in [
    ("ranges", ["-m", custom], document(b"42", b"4000000000", b"42")),
    ("ids", sources[1], document(b"2", b"888", b"1")),
    ("bonds", sources[2], document(b"2", b"1", b"1")),
]:
    original_data = work / f"{label}.input"
    original_data.write_bytes(raw)
    rewritten = work / f"{label}.data"
    mapping = work / f"{label}.map"
    readback = work / f"{label}.readback"
    invoke(label, ["-i", original_data, *source, "--output-data", rewritten, "--output-map", mapping], 0)
    assert original_data.read_bytes() == raw and rewritten.read_bytes() == expected, label
    invoke(label + "-read", ["-i", rewritten, *sources[1], "--output-map", readback], 0)
    assert readback.read_bytes() == mapping.read_bytes(), label

# A final atom row without an LF must stay unterminated.
final = work / "final.input"
final.write_bytes(raw[:-len(tail)].rstrip().replace(b"1 bonds", b"0 bonds"))
invoke("final", ["-i", final, *sources[1], "--output-data", "final.data"], 0)
assert (work / "final.data").read_bytes() == document(b"2", b"888", b"1")[:-len(tail)].rstrip().replace(
    b"1 bonds", b"0 bonds")

zero = work / "zero-ranges"
zero.write_bytes(b"0 51 51\n1 11 11\n2 29 29\n")
args = ["-i", original_data, "--output-data", out]
for n, extra in enumerate([["-m", zero], [*sources[1], "--output-data", out],
                           [*sources[1], "--output-map", out]]):
    invoke(f"data-error-{n}", [*args, *extra], 1)
    assert not out.exists()
invoke("protect", ["-i", original_data, *sources[1], "--output-data", original_data], 1)
assert original_data.read_bytes() == raw
print("MolAssign byte preservation, map readback and data output protection passed")

# Change column positions, precision, atom order and box style between frames.
first = (b"ITEM: TIMESTEP\r\n-10\r\nITEM: NUMBER OF ATOMS\n3\nITEM: BOX BOUNDS pp pp pp\n"
         b"-1.000 2\n0 20\n0 3\nITEM: ATOMS type mol xs id tag \r\n")
second = (b"ITEM: TIMESTEP\n22222222222\nITEM: NUMBER OF ATOMS\n3\n"
          b"ITEM: BOX BOUNDS xy xz yz pp pp pp\n0 5 .1\n0 5 .2\n0 5 .3\n"
          b"ITEM: ATOMS\tid x ix mol\n")


def dump(a, b, c):
    return (first + b"1\t" + a + b"  .4000000 51 A\r\n1 " + b + b" -1e-12 11 B\n"
            b"1 " + c + b" 0 29 C  \n" + second + b"29 0.00 -1 " + c + b"\n"
            b"51 3.2 1 " + a + b" \n 11 -0.000 0\t" + b)


trajectory = work / "original.dump"
original_dump = dump(b"888", b"0", b"1111")
trajectory.write_bytes(original_dump)
base = ["-i", original_data, *sources[2]]
dest = work / "assigned.dump"
invoke("combined", [*base, "--trajectory", trajectory, "--output-trajectory", dest,
                    "--output-data", "combined.data", "--output-map", "combined.map"], 0)
assert dest.read_bytes() == dump(b"2", b"1", b"1")
for ext in ("data", "map"):
    assert (work / f"combined.{ext}").read_bytes() == (work / f"bonds.{ext}").read_bytes()
for name, options, expected in [("ranges", ["-m", custom], dump(b"42", b"4000000000", b"42")),
                                ("ids", sources[1], dump(b"2", b"888", b"1"))]:
    invoke(name + "-dump", ["-i", original_data, *options, "-t", trajectory,
                            "--output-trajectory", name + ".dump"], 0)
    assert (work / (name + ".dump")).read_bytes() == expected

for n, args in enumerate([["-t", trajectory], ["--output-trajectory", out],
                          ["-t", trajectory, "--output-trajectory", trajectory],
                          ["-t", trajectory, "--output-trajectory", dest],
                          ["-t", trajectory, "--output-trajectory", out, "--output-map", out],
                          ["-t", trajectory, "--output-trajectory", out, "-t", trajectory]]):
    invoke(f"dump-options-{n}", [*base, *args], 1)
    assert not out.exists()
assert trajectory.read_bytes() == original_dump and dest.read_bytes() == dump(b"2", b"1", b"1")

for n, (content, frame, line, reason) in enumerate([
    (b"", 1, 1, "empty"),
    (original_dump.replace(b"xs id", b"xs z"), 1, 9, "missing id"),
    (original_dump.replace(b"ix mol", b"ix mass"), 2, 9, "missing mol"),
    (original_dump.replace(b"ix mol", b"mol mol"), 2, 9, "duplicate mol"),
    (original_dump.replace(b"ix mol", b"id mol"), 2, 9, "duplicate id"),
    (original_dump.replace(b"51 3.2", b"99 3.2"), 2, 11, "unknown atom ID 99"),
    (original_dump.replace(b"51 3.2", b"29 3.2"), 2, 11, "duplicate atom ID 29"),
    (original_dump.replace(b"51 3.2", b"51x 3.2"), 2, 11, "invalid atom ID"),
    (original_dump.replace(b"3\nITEM:", b"2\nITEM:", 1), 1, 4, "frame atom count"),
    (original_dump.rsplit(b"\n", 1)[0], 2, 12, "missing atom"),
    (original_dump.rsplit(b"\t", 1)[0], 2, 12, "column count"),
    (original_dump.split(b"0 5 .2")[0], 2, 7, "missing or invalid box bounds"),
]):
    bad = work / f"broken-{n}.dump"
    bad.write_bytes(content)
    result = invoke(f"dump-error-{n}", [*base, "-t", bad, "--output-trajectory", f"partial-{n}",
                                        "--output-map", out], 1)
    assert f"{bad}, frame {frame}, frame line {line}: " in result.stderr, result.stderr
    assert reason in result.stderr, result.stderr
    assert f"(file line {(frame - 1) * 12 + line})" in result.stderr and not out.exists()
# Force a short write on close without filling the disk.
def limit_output():
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (64, 64))


result = subprocess.run([binary, *base, "-t", trajectory, "--output-trajectory", "short.dump"],
                        cwd=work, text=True, capture_output=True, timeout=15, preexec_fn=limit_output)
assert result.returncode == 1 and "short.dump" in result.stderr and "incomplete" in result.stderr
assert (work / "short.dump").stat().st_size == 64
print("MolAssign trajectory bytes, combined outputs and frame diagnostics passed")


# Compare with the unfiltered output for each source. The field order and
# positions of the same atoms change between frames.
padded = work / "padded.dump"
padded.write_bytes(original_dump.replace(b"\n3\n", b"\n\t003  \r\n"))
for label, options, selection, keep in [
    ("bonds", sources[2], "1", {11, 29}),
    ("ids", sources[1], "888,1", {11, 29}),
    ("ids", sources[1], "1-2", {29, 51}),
    ("ids", sources[1], "1-2,2,888", {11, 29, 51}),
    ("ranges", ["-m", custom], "4000000000", {11}),
]:
    name = f"selected-{label}-{selection}"
    invoke(name, ["-i", original_data, *options, "-t", padded, "--select-molecule", selection,
                  "--output-trajectory", name + ".dump", "--output-map", name + ".map"], 0)
    full = dest if label == "bonds" else work / (label + ".dump")
    rows = full.read_bytes().splitlines(keepends=True)
    expected = bytearray()
    for offset, column in [(0, 3), (12, 0)]:
        expected.extend(b"".join(rows[offset:offset + 9]).replace(
            b"\n3\n", b"\n\t" + (b"003" if len(keep) == 3 else str(len(keep)).encode()) + b"  \r\n"))
        for row in rows[offset + 9:offset + 12]:
            if int(row.split()[column]) in keep:
                expected.extend(row)
    assert (work / (name + ".dump")).read_bytes() == expected, name
    full_map = (work / (label + ".map")).read_bytes().splitlines(keepends=True)
    assert (work / (name + ".map")).read_bytes() == full_map[0] + b"".join(
        row for row in full_map[1:] if int(row.split()[0]) in keep)

# No output for invalid selections, including a gap in an otherwise valid range.
select = [*base, "-t", trajectory, "--output-trajectory", out, "--select-molecule"]
for n, spec in enumerate(["", ",", "1,", ",1", "1,,2", "2-1", "1-", "-1", "+1", "1.0",
                          "1-2-3", "1, 2", "0", "1,3", "4294967296", "1-4294967295"]):
    result = invoke(f"invalid-selection-{n}", [*select, spec], 1)
    assert "--select-molecule" in result.stderr and not out.exists()
gap = invoke("gap", ["-i", original_data, *sources[1], "-t", trajectory,
                     "--output-trajectory", out, "--select-molecule", "2-888"], 1)
assert "Unknown molecule ID 3" in gap.stderr and not out.exists()
for n, args in enumerate([[*select, "1", "--select-molecule", "2"],
                          [*base, "--select-molecule", "1", "--output-map", out]]):
    invoke(f"selection-options-{n}", args, 1)
    assert not out.exists() and not (work / "subset.data").exists()

# Atom 51 is excluded. Repeating it must still fail on the second frame.
excluded = work / "excluded.dump"
excluded.write_bytes(original_dump.replace(b"29 0.00", b"51 0.00"))
result = invoke("excluded-duplicate", [*base, "-t", excluded, "--output-trajectory", "excluded.partial",
                                       "--select-molecule", "1"], 1)
assert f"{excluded}, frame 2, frame line 11: duplicate atom ID 51 (file line 23)" in result.stderr
print("MolAssign molecule selections, filtered bytes, counts and full input validation passed")

# The same assigned IDs must survive in all three outputs.
invoke("combined-subset", [*base, "-t", padded, "--select-molecule", "1",
                            "--output-trajectory", "subset.dump", "--output-data", "subset.data",
                            "--output-map", "subset.map"], 0)
for ext in ("dump", "map"):
    assert (work / f"subset.{ext}").read_bytes() == (work / f"selected-bonds-1.{ext}").read_bytes()
invoke("read-subset", ["-i", "subset.data", "--use-molecule-ids", "--output-map", "subset.read"], 0)
assert (work / "subset.read").read_bytes() == (work / "subset.map").read_bytes()
assert b"51 3.000" not in (work / "subset.data").read_bytes()

# Keep the second interaction in every section, including its original ID.
types = (b"1 atom types\n1 bond types\n1 angle types\n1 dihedral types\n1 improper types\n\n"
         b"0 10 xlo xhi\n0 10 ylo yhi\n0 10 zlo zhi\n\nMasses\n\n1 12.01 # carbon\n\n"
         b"Pair Coeffs\n\n1 0.021 3.2\n\nBondBond Coeffs\n\n1 0 1 1\n\n")
atoms = (b"Atoms # full\n\n51 7 1 -0.0 0 1 2 0 0 0 # keep\n11 7 1 0 0 2 2 0 0 0\n"
         b"29 7 1 0 0 3 2 0 0 0\n73 7 1 0 0 4 2 0 0 0\n")
vels = b"Velocities\n\n11 0 1 2\n51 0 1 0\n73 2 1 2\n29 0 2 3\n"
links = [(b"Bonds", b"11 29"), (b"Angles", b"11 29 51"),
         (b"Dihedrals", b"11 29 51 73"), (b"Impropers", b"29 51 73 11")]
full = b"Subset\n\n 5\tatoms # total\r\n"
subset = b"Subset\n\n 4\tatoms # total\r\n"
for section, refs in links:
    full += b"2 " + section.lower() + b"\n"
    subset += b"1 " + section.lower() + b"\n"
full += types + atoms + b"91 9 1 0 0 5 2 0 0 0\n\n" + vels + b"91 1 1 2\n"
subset += types + atoms + b"\n" + vels
for section, refs in links:
    title = b"\n" + section + b"\n\n"
    kept = b"2 1 " + refs + b" # preserve\n"
    full += title + b"1 1 91 " + refs.split(b" ", 1)[1] + b"\n" + kept
    subset += title + kept
top = work / "full.data"
top.write_bytes(full)
for number in ("7", "9"):
    invoke("filter-" + number, ["-i", top, "--use-molecule-ids", "--select-molecule", number,
                               "--output-data", number + ".data"], 0)
assert (work / "7.data").read_bytes() == subset and top.read_bytes() == full
isolated = (work / "9.data").read_bytes()
assert b" 1\tatoms" in isolated and b"91 1 1 2" in isolated and types in isolated
for section, refs in links:
    assert b"0 " + section.lower() + b"\n" in isolated and b"\n" + section + b"\n" not in isolated

for n, (before, after, reason) in enumerate([
    (b"1 1 91 29 51 73", b"1 1 91 29 51 999", "Unknown atom ID 999"),
    (b"91 1 1 2", b"11 1 1 2", "Duplicate velocity"),
    (b"91 1 1 2", b"91 1 1", "Invalid field count"),
    (b"2 angles", b"3 angles", "inconsistent count"),
    (b"1 1 91 51 73 11", b"1 1 91 51 73", "Invalid atom ID"),
    (b"Velocities", b"CustomSection", "Unsupported section"),
]):
    assert full.count(before) == 1
    broken = work / f"bad-subset-{n}"
    broken.write_bytes(full.replace(before, after))
    result = invoke(f"bad-subset-{n}", ["-i", broken, "--use-molecule-ids", "--select-molecule", "7",
                                        "--output-data", out, "--output-map", "invalid-subset.map",
                                        "-t", trajectory, "--output-trajectory", "invalid-subset.dump"], 1)
    location = full[:full.index(before)].count(b"\n") + 1
    assert f"{broken}:{location}:" in result.stderr and reason in result.stderr, result.stderr
    assert not out.exists() and not list(work.glob("invalid-subset.*"))
print("MolAssign data subsets, interaction counts, retained references and preflight errors passed")

# Request all three outputs together, then reconstruct the map from data alone.
for codec, encode in [("plain", bytes), ("gz", gzip.compress), ("bz2", bz2.compress),
                      ("xz", lzma.compress)]:
    topology, frames, assignments = [work / f"input.{kind}.{codec}"
                                     for kind in ("data", "dump", "ranges")]
    inputs = {topology: encode(raw), frames: encode(original_dump), assignments: encode(custom.read_bytes())}
    for path, content in inputs.items():
        path.write_bytes(content)
    for label, options, selection in [("bonds", sources[2], "1"), ("ids", sources[1], "888,1"),
                                      ("ranges", ["-m", assignments], "4000000000")]:
        for filtered in (False, True):
            ref = f"selected-{label}-{selection}" if filtered else label
            name = f"{codec}-{ref}"
            extra = ["--select-molecule", selection] if filtered else []
            invoke(name, ["-i", topology, *options, "-t", frames, *extra,
                          "--output-data", name + ".data", "--output-map", name + ".map",
                          "--output-trajectory", name + ".dump"], 0)
            invoke(name + "-read", ["-i", name + ".data", *sources[1], "--output-map", name + ".read"], 0)
            expected_map = (work / (ref + ".map")).read_bytes()
            for ext in (".map", ".read"):
                assert (work / (name + ext)).read_bytes() == expected_map, name
            expected_dump = dest if ref == "bonds" else work / (ref + ".dump")
            content = expected_dump.read_bytes()
            if filtered:
                # The selection fixture used a padded count, this input uses plain digits.
                count = str(len(expected_map.splitlines()) - 1).encode()
                content = content.replace(b"\n\t" + count + b"  \r\n", b"\n" + count + b"\n")
            assert (work / (name + ".dump")).read_bytes() == content, name
            if not filtered or codec != "plain":
                expected_data = work / (("plain-" if filtered else "") + ref + ".data")
                assert (work / (name + ".data")).read_bytes() == expected_data.read_bytes(), name
    assert all(path.read_bytes() == content for path, content in inputs.items())
    if codec == "plain":
        continue
    for path in (topology, frames, assignments):
        broken = work / ("truncated-" + path.name)
        broken.write_bytes(inputs[path][:-6])
        data_in, dump_in, ranges_in = [broken if p == path else p for p in inputs]
        name = "fail-" + path.name
        result = invoke(name, ["-i", data_in, "-t", dump_in, "-m", ranges_in,
                               "--output-trajectory", name + ".dump", "--output-map", name + ".map",
                               "--output-data", name + ".data"], 1)
        assert str(broken) in result.stderr, result.stderr
        if path == frames:
            assert "frame line" in result.stderr and "file line" in result.stderr, result.stderr
        assert not (work / (name + ".map")).exists() and not (work / (name + ".data")).exists()
print("MolAssign combined rewrites, selections, readback and compressed input checks passed")
