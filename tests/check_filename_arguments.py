"""UX04. A recognized switch cannot silently become a path."""
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

build, ids, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()


def run(tool, args, missing=None):
    proc = subprocess.run([build / "src" / tool, *args], cwd=work, capture_output=True,
                          env=dict(os.environ, SLURM_CPUS_PER_TASK="1"), text=True, timeout=15)
    assert proc.returncode == int(missing is not None), proc
    if missing:
        assert f"{missing} requires a filename before {args[-1]}" in proc.stderr, proc
        assert "Starting " not in proc.stdout and not list(work.iterdir()), proc
    return proc


paths = ["-i", "--input", "-t", "--trajectory", "-m", "--molecules"]
for tool, extra, switch in [
    ("TraceHBonds", ["-p", "-s", "--outprefix", "--outsuffix"], "--list"),
    ("FreeVolume", ["--json", "--atom-radii"], "--analyze-pockets"),
    ("MolAssign", ["--output-data", "--output-map", "--output-trajectory"], "--output-map"),
    ("PairDist", [], "--per-frame"),
]:
    for path in paths + extra:
        for token in (switch, "-t", "--version"):
            run(tool, [path, token], path)

inputs = ["-i", ids / "atoms", "-t", ids / "valid", "-m", ids / "mol"]
fv = [*inputs, "--atom-radii", ids / "map", "--max-samples", "17"]
for token in ("--analyze-pockets", "--analyze", "--frames=1", "--v", "-iDATA", "--"):
    run("FreeVolume", [*fv, "--json", token], "--json")
run("MolAssign", ["-i", ids / "atoms", "--use-molecule-ids", "--output-map", "--verbose"],
    "--output-map")

for path in ("results.json", "my results.json.gz", "./--analyze-pockets", "--custom-name"):
    run("FreeVolume", [*fv, "--json", path, "--analyze-pockets"])
    raw = (work / path).read_bytes()
    frames = json.loads(gzip.decompress(raw) if path.endswith(".gz") else raw)
    assert len(frames) == 2 and all("freevolume" in frame for frame in frames)
assert not list(work.glob("fv-FreeVolume*"))
run("FreeVolume", [*fv, "--json=--help"])
assert all("freevolume" not in frame for frame in json.loads((work / "--help").read_bytes()))

data = work / "data file"
data.write_bytes((ids / "atoms").read_bytes())
run("MolAssign", ["-i", data.name, "--use-molecule-ids", "--output-map", "./--verbose"])
assert (work / "--verbose").read_text().startswith("# AtomID")
run("PairDist", ["-i", data.name, "-t", ids / "valid", "--use-molecule-ids"])
hb = [*inputs, "-H", "hydrogen", "-A", "acceptor", "-r", "2.5", "-a", "90", "--list"]
run("TraceHBonds", [*hb, "-p", "my prefix", "-s", ".dat"])
assert (work / "my prefix-list.dat").stat().st_size
run("TraceHBonds", [*hb, "-p", "hb", "-s--list"])
assert (work / "hb-list--list").stat().st_size
run("TraceHBondsLegacy", [*hb, "-p", "--list", "-s", ".dat"])
assert (work / "--list-list.dat").stat().st_size
print("Dedicated filename checks, literal paths, pocket JSON and legacy parsing passed")
