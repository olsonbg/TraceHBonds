"""Check standalone export against the R19 and R20 fixtures generated in CI."""
from itertools import permutations
from pathlib import Path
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
