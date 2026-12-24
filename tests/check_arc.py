"""Compare full ARC --all data with an ordered, one-worker reference."""
from collections import Counter
from pathlib import Path
import re
import sys

PAIRED = {"HBonds-" + key + ".dat" for key in ("list", "lengths", "angles")}


def bonds(path):
    # Preserve duplicate rows and keep lengths and angles attached to identities.
    with (path / "HBonds-list.dat").open("rb") as ids, \
            (path / "HBonds-lengths.dat").open("rb") as lengths, \
            (path / "HBonds-angles.dat").open("rb") as angles:
        return Counter(zip(ids, lengths, angles, strict=True))


def contents(path):
    data = path.read_bytes()
    if re.fullmatch(r"HBonds\d+\.dat", path.name):
        data = re.sub(rb"(?m)^# Current Element : [0-9]+$", b"", data)
    return data


def compare(reference, candidate):
    files = {p.name for p in reference.glob("HBonds*.dat")}
    if len(files) != 1007 or files != {p.name for p in candidate.glob("HBonds*.dat")}:
        sys.exit(f"{candidate}: unexpected ARC file set")
    expected = bonds(reference)
    actual = bonds(candidate)
    if expected != actual:
        print("First missing rows", (expected - actual).most_common(3))
        print("First extra rows", (actual - expected).most_common(3))
        sys.exit(f"{candidate}: bond rows differ")
    for name in sorted(files - PAIRED):
        if contents(reference / name) != contents(candidate / name):
            sys.exit(f"{candidate}: {name} differs")
    print(f"{candidate}: matched {sum(actual.values())} bonds and all other tables")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit("Usage: check_arc.py REFERENCE_DIRECTORY CANDIDATE_DIRECTORY ...")
    for directory in sys.argv[2:]:
        compare(Path(sys.argv[1]), Path(directory))
