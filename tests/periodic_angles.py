"""Generate an experimental HBs translation unit for R07 in a scratch build."""
from pathlib import Path

source = (Path(__file__).resolve().parents[1] / "src/HydrogenBonds.cpp").read_text()
original = "double angle = H.angle(A,D);"
if source.count(original) != 1:
    raise SystemExit("Expected exactly one raw angle calculation in HBs")
# Reuse the H-to-A displacement already used by the distance cutoff.
experiment = r"""
                const double raw = H.angle(A,D);
                const Point donor = H.minimumImage(D, cell);
                const double angle = Point().angle(r, donor);
                std::fprintf(stderr, "R07 %.0f %u %u %s %s %s %.17g %.17g\n",
                             TrjIdx, (*it_h)->snapshotIndex, (*it_a)->snapshotIndex,
                             donors.at(0)->Name.c_str(), (*it_h)->Name.c_str(),
                             (*it_a)->Name.c_str(), raw, angle);
"""
print("#include <cstdio>")
print(source.replace(original, experiment))
