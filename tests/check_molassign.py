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
