"""Check standalone version and help output in a fresh CMake build."""
from pathlib import Path
import subprocess
import sys
import tempfile

if len(sys.argv) != 3:
    sys.exit("Usage: check_version.py BUILD_DIRECTORY EXPECTED_VERSION")
build = Path(sys.argv[1]).resolve()
version = sys.argv[2]
header = (build / "TraceHBondsConfig.h").read_text().splitlines()
for field, value in zip(("MAJOR", "MINOR", "PATCH"), version.split("."), strict=True):
    if f"#define TraceHBonds_VERSION_{field} {value}" not in header:
        sys.exit(f"Incorrect {field} in TraceHBondsConfig.h")

for name in ("TraceHBonds", "TraceHBondsLegacy", "FreeVolume", "MolAssign"):
    binary = build / "src" / name
    banner = f"{name} Version {version}"
    with tempfile.TemporaryDirectory(dir=build) as work:
        # Registering --version with getopt_long would make --v ambiguous.
        short, full = [subprocess.run([binary, option], cwd=work, capture_output=True,
                                      timeout=10) for option in ("--v", "--verbose")]
        if (short.returncode, short.stdout, short.stderr) != (full.returncode, full.stdout, full.stderr):
            sys.exit(f"{name} --v no longer matches --verbose")
        for option in ("--version", "--help", "-h"):
            result = subprocess.run([binary, option], cwd=work, text=True,
                                    capture_output=True, timeout=10)
            if any(Path(work).iterdir()):
                sys.exit(f"{name} {option} created output files")
            if option == "--version":
                if result.returncode or result.stderr or result.stdout != banner + "\n":
                    sys.exit(f"Unexpected version response: {result}")
            else:
                help_text, other = result.stderr, result.stdout
                if name in ("FreeVolume", "MolAssign"):
                    help_text, other = result.stdout, result.stderr
                if (result.returncode != 1 or other or
                        Path(help_text.lstrip().split("\n", 1)[0]).name != banner or
                        help_text.splitlines().count("        --version") != 1):
                    sys.exit(f"Unexpected help response: {result}")
    print(f"{banner} passed version and help checks")
