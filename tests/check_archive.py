"""Check a Linux pthread build generated with CMake Unix Makefiles."""
from pathlib import Path
import shlex
import subprocess
import sys


def definitions(path):
    output = subprocess.check_output(["nm", "--defined-only", path], text=True)
    return [line.split()[-1] for line in output.splitlines() if line.strip()]


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("Usage: check_archive.py BUILD_DIRECTORY")
    src = Path(sys.argv[1]) / "src"
    archive = src / "libTraceCore.a"
    executable = src / "TraceHBonds"
    link = src / "CMakeFiles/TraceHBonds.dir/link.txt"
    inputs = [Path(arg).name for arg in shlex.split(link.read_text())]
    if inputs.count(archive.name) != 1 or [x for x in inputs if x.endswith(".o")] != ["main.cpp.o"]:
        sys.exit(f"Expected only main.cpp.o and one TraceCore archive in {link}")

    members = subprocess.check_output(["ar", "t", archive], text=True).splitlines()
    if len(set(members)) != len(members):
        sys.exit("Duplicate object in TraceCore")
    for obj in ("TraceHBonds", "WorkerThreads", "freeVolume", "HydrogenBonds", "CommandLine"):
        if obj + ".cpp.o" not in members:
            sys.exit(f"Missing {obj} implementation in TraceCore")

    for path, mains in ((archive, 0), (executable, 1)):
        symbols = definitions(path)
        for name, count in (("main", mains), ("THB_VERBOSE", 1), ("inQueue", 1), ("outQueue", 1)):
            if symbols.count(name) != count:
                sys.exit(f"{path} defines {name} {symbols.count(name)} times, expected {count}")
    print(f"Verified {len(members)} archive members, TraceHBonds linkage and shared state")
