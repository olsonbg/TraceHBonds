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
    if (src / "TraceHBondsLegacy").exists() or (src / "CMakeFiles/TraceHBondsLegacy.dir/link.txt").exists():
        sys.exit("Unexpected TraceHBondsLegacy executable or link rule. Use a fresh build directory.")
    targets = {"TraceHBonds": "main.cpp.o",
               "FreeVolume": "freeVolumeMain.cpp.o", "MolAssign": "molAssignMain.cpp.o",
               "PairDist": "pairDistMain.cpp.o"}
    for target, entry in targets.items():
        link = src / "CMakeFiles" / (target + ".dir") / "link.txt"
        inputs = [Path(arg).name for arg in shlex.split(link.read_text())]
        if inputs.count(archive.name) != 1 or [x for x in inputs if x.endswith(".o")] != [entry]:
            sys.exit(f"Expected only {entry} and one TraceCore archive in {link}")
        if not any(arg.startswith(("libboost_iostreams", "-lboost_iostreams")) for arg in inputs):
            sys.exit(f"Missing Boost.Iostreams dependency in {link}")

    members = subprocess.check_output(["ar", "t", archive], text=True).splitlines()
    if len(set(members)) != len(members):
        sys.exit("Duplicate object in TraceCore")
    for obj in ("TraceHBonds", "WorkerThreads", "freeVolume", "HydrogenBonds", "CommandLine"):
        if obj + ".cpp.o" not in members:
            sys.exit(f"Missing {obj} implementation in TraceCore")

    for path in [archive, *(src / name for name in targets)]:
        mains = 0 if path == archive else 1
        symbols = definitions(path)
        for name, count in (("main", mains), ("THB_VERBOSE", 1), ("inQueue", 1), ("outQueue", 1)):
            if symbols.count(name) != count:
                sys.exit(f"{path} defines {name} {symbols.count(name)} times, expected {count}")
    print(f"Verified {len(members)} archive members, {len(targets)} executables for linkage and shared state")
