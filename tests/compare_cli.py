"""Compare the Linux TraceHBonds CLI with a reference build."""
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile


def run(binary, args, expected, workers=1):
    with tempfile.TemporaryDirectory(dir=build) as work:
        # Give both programs the same argv[0] to preserve help line wrapping.
        result = subprocess.run(
            ["TraceHBonds", *args], executable=binary, cwd=work,
            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
            capture_output=True, timeout=30)
        if result.returncode != expected:
            raise SystemExit(f"{binary} {args} exited {result.returncode}, expected {expected}")
        stderr = re.sub(rb"(?m)^Compiled on .{11} at [0-9:]{8}\.$",
                        b"Compiled on <timestamp>.", result.stderr)
        return {"stdout": result.stdout, "stderr": stderr,
                "files": {p.name: p.read_bytes() for p in Path(work).iterdir()}}


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: compare_cli.py REFERENCE CANDIDATE")
    reference, candidate = map(Path.resolve, map(Path, sys.argv[1:]))
    root = Path(__file__).resolve().parents[1]
    build = root / "build"
    arc = root / "datafiles/KnownGoodResults/data/D4out-NPT331-singleframe.arc.xz"
    if not arc.is_file() or not arc.with_suffix("").with_suffix(".mdf.xz").is_file():
        sys.exit("Missing single-frame ARC or MDF fixture")
    hb = ["-H", "h1o", "-A", "o2h", "-A", "o1="]
    source = ["-i", str(arc)]
    invalid = [
        ["-h"], ["--help"], ["--unknown"], ["--input"], ["-f", "1"], ["-l", "1"],
        [], ["--verbose", "-H", "h1o"], hb, ["--freevolume"],
        [*source, *hb, "--trajectory", "dump"],
        [*source, "--freevolume", "--molecules", "mols"],
        [*source, *hb, "--sizehist"], [*source, *hb, "--all"],
        [*source, "--freevolume", "--all"],
    ]
    valid = [
        [*source, *hb],
        [*source, *hb, "--verbose", "--brief"],
        [*source, *hb, "--brief", "--verbose", "-H", "h1o", "-A", "o2h"],
        [*source, "--verbose", "--freevolume", "--all", "-p", "mixed"],
        ["--verbose", "--input", str(arc), "--hydrogen", "h1o",
         "--acceptor", "o2h", "--acceptor", "o1=", "--outprefix", "test",
         "--outsuffix", ".dat", "--rcutoff", "2.5", "--anglecutoff", "90",
         "--bins", "20", "--lengths", "--angles", "--list", "--sizehist"],
    ]
    for expected, cases in [(1, invalid), (0, valid)]:
        for args in cases:
            before = run(reference, args, expected)
            after = run(candidate, args, expected)
            for key in before:
                if before[key] != after[key]:
                    sys.exit(f"{key} differs for {args}")
    # Exercise shutdown after an early return and after a queued frame.
    worker_cases = [
        ["--verbose", *source, *hb],
        ["--verbose", *source, *hb, "-p", "hb", "-s", ".dat",
         "-r", "2.5", "-a", "90", "--list"],
    ]
    for workers in (1, 4):
        for args in worker_cases:
            before = run(reference, args, 0, workers)
            after = run(candidate, args, 0, workers)
            banner = f"Starting {workers} threads.".encode()
            if after["stdout"].splitlines().count(banner) != 1 or before != after:
                sys.exit(f"Worker startup or output differs with {workers} workers for {args}")
    print(f"Matched {len(invalid) + len(valid)} CLI cases and {2 * len(worker_cases)} worker cases")
