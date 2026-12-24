"""Reject incomplete CAR/ARC frames without publishing partial bond tables."""
import lzma
import os
from pathlib import Path
import subprocess
import sys

build, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
tests = Path(__file__).resolve().parent
base = tests.parent / "datafiles/KnownGoodResults/data/D4out-NPT331-singleframe"
arc = lzma.decompress(base.with_suffix(".arc.xz").read_bytes())
mdf = lzma.decompress(base.with_suffix(".mdf.xz").read_bytes())
box = b"PBC 20 20 20 90 90 90\n"
short = box + b"C1 1 2 3\nend\nend\n"
(work / "third.arc").write_bytes((tests / "arc_snapshot.arc").read_bytes() + short)
cases = {
    "bad-box": b"PBC bad\n",
    "zero-box": b"PBC 20 0 20 90 90 90\n",
    "duplicate": box + box,
    "missing-box": b"C1 1 2 3\nend\nend\n",
    "bad-row": box + b"C1 bad\n",
    "nonfinite": box + b"C1 nan 1 2\n",
    "truncated": box,
    "short": short,
    "single-end": arc[:arc.rindex(b"end")],
    "extra": arc[:arc.rindex(b"end")].rstrip() + b"\nC1 1 2 3\nend\nend\n",
}


def check(path, frame, binary, workers, retained):
    folder = work / f"{path.name}-{binary}-{workers}-{retained}"
    folder.mkdir()
    args = [build / "src" / binary, "--verbose", "-i", path, "-p", "hb", "-s", ".dat",
            "--list", "-a", "90", "-r", "2.5", "-H", "h1o", "-A", "o2h", "-A", "o1="]
    if retained:
        args.append("--sizehist")
    with (folder / "stdout").open("w") as out, (folder / "stderr").open("w") as err:
        subprocess.run(args, cwd=folder, env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                       stdout=out, stderr=err, timeout=10, check=True)
    # R16 preserves CLI status. Reader failure must suppress postprocessing.
    if (f"Error reading {path}, frame {frame}," not in (folder / "stderr").read_text()
            or f"SaveMemory: {int(not retained)}" not in (folder / "stdout").read_text()
            or list(folder.glob("hb*"))):
        sys.exit(f"Unexpected diagnostic, memory mode or output in {folder}")


for name, invalid in cases.items():
    for frame, prefix in enumerate((b"", arc), 1):
        path = work / f"{name}-{frame}.{'car' if frame == 1 else 'arc'}"
        path.write_bytes(prefix + invalid)
        path.with_suffix(".mdf").write_bytes(mdf)
        for tool in ("TraceHBonds", "TraceHBondsLegacy"):
            for count in (1, 4):
                for retain in (False, True):
                    check(path, frame, tool, count, retain)
print(f"Passed {len(cases) * 16} malformed CAR/ARC checks")
