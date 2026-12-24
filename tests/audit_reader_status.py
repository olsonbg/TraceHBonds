"""R13 observation matrix. Use a fresh directory and disable core dumps."""
import csv
import lzma
import os
from pathlib import Path
import re
import subprocess
import sys

if len(sys.argv) != 4:
    sys.exit("Usage: audit_reader_status.py BUILD CHECK_LAMMPS_IDS_DIRECTORY NEW_DIRECTORY")
build, ids, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
source = Path(__file__).resolve().parents[1] / "datafiles/KnownGoodResults/data"
base = source / "D4out-NPT331-singleframe"
arc = lzma.decompress(base.with_suffix(".arc.xz").read_bytes())
mdf = lzma.decompress(base.with_suffix(".mdf.xz").read_bytes())
dump = (ids / "valid").read_bytes()
second = dump.index(b"ITEM: TIMESTEP", 1)
bad_header = b"ITEM: TIMESTEP\nbad\n"
bad_box = b"PBC bad\n"
bad_row = b"PBC 20 20 20 90 90 90\nC1 bad\n"
cases = {
    "lammps": {
        "unknown-later": (ids / "unknown").read_bytes(),
        "unknown-first": dump.replace(b"51 1 -6", b"52 1 -6"),
        "header-first": bad_header,
        "header-later": dump[:second] + bad_header,
        "missing-topology": dump, "missing-input": None,
        "normal": dump, "zero": dump,
    },
    "arc": {
        "box-first": bad_box, "box-later": arc + bad_box,
        "row-first": bad_row, "row-later": arc + bad_row,
        "truncated": arc.split(b"C1 ", 1)[0],
        "short": b"PBC 20 20 20 90 90 90\nC1 1 2 3\nend\nend\n",
        "missing-topology": arc, "missing-input": None,
        "normal": arc, "zero": arc,
    },
}


def run(binary, workers, kind, case, path):
    folder = work / f"{kind}-{case}-{binary}-{workers}"
    folder.mkdir()
    args = ["--verbose", "-i", path]
    if kind == "lammps":
        data = "absent" if case == "missing-topology" else ids / "atoms"
        args = ["--verbose", "-i", data, "-m", ids / "mol", "-t", path]
    if binary == "FreeVolume":
        args += ["--atom-radii", ids / "map", "--max-samples", "10000"]
    else:
        args += ["--list", "-p", "hb", "-s", ".dat", "-a", "90",
                 "-r", "0" if case == "zero" else "2.5"]
        args += (["-H", "h1o", "-A", "o2h", "-A", "o1="] if kind == "arc"
                 else ["-H", "hydrogen", "-A", "acceptor"])
    with (folder / "stdout").open("w") as out, (folder / "stderr").open("w") as err:
        try:
            status = subprocess.run([build / "src" / binary, *args], cwd=folder,
                                    env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                                    stdout=out, stderr=err, timeout=3).returncode
        except subprocess.TimeoutExpired:
            status = "timeout"
    stdout, stderr = ((folder / name).read_text() for name in ("stdout", "stderr"))
    bonds = folder / "hb-list.dat"
    output = len(bonds.read_text().splitlines()) if bonds.exists() else "-"
    if binary == "FreeVolume":
        output = stdout.count("Free-volume found")
    trace = [line for line in stderr.splitlines() if line.startswith("R13 ")]
    messages = [line for line in (stdout + "\n" + stderr).splitlines()
                if re.search(r"Error|Unknown|No hydrogen|out_of_range", line)]
    return [kind, case, binary, workers, status, output, " | ".join(messages), " | ".join(trace)]


with (work / "results.tsv").open("w") as table:
    writer = csv.writer(table, delimiter="\t", lineterminator="\n")
    writer.writerow(["reader", "case", "binary", "workers", "exit", "rows_or_reports",
                     "diagnostics", "trace"])
    for kind, inputs in cases.items():
        for case, content in inputs.items():
            path = work / (case + (".arc" if kind == "arc" else ".dump"))
            if content is not None:
                path.write_bytes(content)
            if kind == "arc" and case != "missing-topology":
                path.with_suffix(".mdf").write_bytes(mdf)
            for binary in ("TraceHBonds", "TraceHBondsLegacy", "FreeVolume"):
                if binary == "FreeVolume" and (kind == "arc" or case == "zero"):
                    continue
                for workers in (1, 4):
                    writer.writerow(run(binary, workers, kind, case, path))
                    table.flush()
