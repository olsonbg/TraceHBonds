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
    if len(sys.argv) not in (3, 4, 5):
        sys.exit("Usage: compare_cli.py REFERENCE COMBINED [HYDROGEN_BONDS [PERIODIC_REFERENCE]]")
    reference, candidate = map(Path.resolve, map(Path, sys.argv[1:3]))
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
            # M13 adds one help entry and a patch component to the 2.2 banner.
            # check_version.py verifies the configured version independently.
            if (b"\nTraceHBonds Version 2.2\n" in before["stderr"] and
                    b"        --version\n" in after["stderr"]):
                after["stderr"] = re.sub(rb"(?m)^TraceHBonds Version [0-9]+\.[0-9]+\.[0-9]+$",
                                         b"TraceHBonds Version 2.2", after["stderr"], count=1)
                after["stderr"] = after["stderr"].replace(
                    b"        --version\n                Show the version and exit. Use alone.\n\n",
                    b"", 1)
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
    # Check each output branch independently, including the coordinate policy.
    modes = {
        "lifetime": {"hb-lifetimes.dat"},
        "lengths": {"hb-lengths.dat"},
        "angles": {"hb-angles.dat"},
        "list": {"hb-list.dat"},
        "sizehist": {"hb1.dat"},
        "neighborhist": {"hb-NN-AllFrames.dat", "hb-NN-Combined.dat", "hb-NN-only.dat"},
    }
    for mode, files in modes.items():
        args = ["--verbose", *source, *hb, "-p", "hb", "-s", ".dat",
                "-r", "2.5", "-a", "90", "--" + mode]
        before = run(reference, args, 0)
        after = run(candidate, args, 0)
        policy = b"SaveMemory: 0" if mode in ("sizehist", "neighborhist") else b"SaveMemory: 1"
        if before != after or set(after["files"]) != files or policy not in after["stdout"].splitlines():
            sys.exit(f"Calculation output or coordinate storage differs for {mode}")

    # Only the combined CLI retains the original exit status on input failures.
    early_returns = [
        ["--verbose", *source, *hb, "-r", "0", "--list", "-p", "empty"],
        ["--verbose", "-i", "missing.arc", *hb, "--list"],
        ["--verbose", "-i", "missing.data", "-m", "missing.mols",
         "-t", "missing.dump", "--freevolume"],
    ]
    for args in early_returns:
        before = run(reference, args, 0)
        after = run(candidate, args, 0)
        if before != after or after["files"]:
            sys.exit(f"Early return differs for {args}")
    print(f"Matched {len(invalid) + len(valid)} CLI, {2 * len(worker_cases)} worker, "
          f"{len(modes)} mode and {len(early_returns)} early return cases")

    if len(sys.argv) >= 4:
        # Pre-R14 builds used the same raw-angle reference for both tools.
        hb_reference = Path(sys.argv[4]).resolve() if len(sys.argv) == 5 else reference
        dedicated = Path(sys.argv[3]).resolve()
        for args, expected in zip(early_returns[:2], (0, 1)):
            result = run(dedicated, args, expected)
            if result["files"] or (b"No hydrogen bonds found." in result["stdout"]) != (expected == 0):
                sys.exit(f"Unexpected dedicated early return for {args}")
        for arg in ("-h", "--help"):
            result = run(dedicated, [arg], 1)
            help_text = result["stderr"]
            if (result["files"] or b"--freevolume" in help_text
                    or any(word not in help_text for word in
                           (b"--molecules", b"EXAMPLE:", b"--all", b"<mode>"))):
                sys.exit("Unexpected hydrogen-bond help")

        for args, message in [
            ([], b"Select at least one"),
            (["--json", "--incell"], b"Select at least one"),
            (["--freevolume"], b"Use FreeVolume"),
            (["--all", "--freevolume"], b"Use FreeVolume"),
            (["--freevolume", "--list"], b"Use FreeVolume"),
        ]:
            result = run(dedicated, ["--verbose", *source, *hb, *args], 1)
            if (result["files"] or b"Starting " in result["stdout"]
                    or message not in result["stderr"]):
                sys.exit(f"Unexpected dedicated CLI response for {args}")

        base = ["--verbose", *source, *hb, "-p", "hb", "-s", ".dat",
                "-r", "2.5", "-a", "90"]
        selections = [["--" + name] for name in modes] + [
            ["--all"], ["--sizehist", "--json"], ["--sizehist", "--povray"],
            ["--sizehist", "--json", "--jsonall", "--incell", "--bins", "20"],
            ["--lengths", "--angles", "--list", "-A", "o2h", "--brief"],
        ]
        for selection in selections:
            args = [*base, *selection]
            expected = run(hb_reference, args, 0)
            if not expected["files"] or run(dedicated, args, 0) != expected:
                sys.exit(f"Dedicated hydrogen-bond output differs for {selection}")
        print(f"Verified dedicated help, five rejected cases and {len(selections)} output comparisons")
