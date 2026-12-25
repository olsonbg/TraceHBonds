"""Check molecule option conflicts before file I/O, optionally against a prior build."""
from itertools import product
from pathlib import Path
import re
import subprocess
import sys
import tempfile

build, *references = [Path(path).resolve() for path in sys.argv[1:]]
ranges = ["--molecules", "ranges"]
ids = ["--use-molecule-ids"]
bonds = ["--molecules-from-bonds"]
empty = ["-m", ""]
choices = [ranges, ids, bonds]
invalid = [[], empty, ["--molecules="], *[a + b for a, b in product(choices, repeat=2)],
           ids + empty, empty + bonds, ranges + bonds + ["-m", "other"]]
count = 0


def check(args, expected="", *, stdout=False):
    global count
    baseline = None
    for root in [build, *references]:
        # Keep argv[0] identical for help wrapping and getopt diagnostics.
        result = subprocess.run([tool, *args], executable=root / "src" / tool,
                                cwd=work, capture_output=True, timeout=10)
        # The legacy help footer includes the build date and time.
        stderr = re.sub(rb"(?m)^Compiled on .* at .*\.$", b"Compiled on <timestamp>.", result.stderr)
        response = result.returncode, result.stdout, stderr
        assert result.returncode == int(args != ["--version"]), (tool, args, response)
        assert expected.encode() in (result.stdout if stdout else stderr), (tool, args, response)
        assert b"Starting " not in result.stdout and not any(work.iterdir()), (tool, args)
        if baseline is not None:
            assert response == baseline, (tool, args, baseline, response)
        baseline = response
    count += 1


with tempfile.TemporaryDirectory(dir=build) as folder:
    work = Path(folder)
    for tool in ("MolAssign", "PairDist", "TraceHBonds", "FreeVolume", "TraceHBondsLegacy"):
        check(["--help"])
        check(["--version"])
        base = ["-i", "atoms", "--verbose"]
        if tool == "TraceHBondsLegacy":
            check(base + ["-H", "H", "-A", "O", "-t", "dump"],
                  "must also specify a molecule file", stdout=True)
            for source in [ids, bonds]:
                check(base + source, source[0])
            continue
        base += ["--output-map", "out"] if tool == "MolAssign" else ["-t", "dump"]
        early = tool in ("FreeVolume", "TraceHBonds")
        for source in invalid:
            bad_file = ("" in source or "--molecules=" in source or
                        source.count("--molecules") + source.count("-m") > 1)
            check(base + source, "Specify only one nonempty" if early and bad_file else "exactly one of")
        # Only the dedicated analysis tools reject an empty file before help.
        check(base + empty + ["--help"], "Specify only one nonempty" if early else "")
print(f"Verified {count} molecule source, help and version cases across five tools")
