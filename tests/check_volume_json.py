"""Compare trajectory JSON with seeded stdout and the original per-frame files."""
import bz2
import gzip
import json
import lzma
import math
import os
from pathlib import Path
import re
import resource
import signal
import subprocess
import sys

build, probes, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
decoders = {".gz": gzip.decompress, ".bz2": bz2.decompress, ".xz": lzma.decompress}
if "TRACE_ZSTD:INTERNAL=ON" in (build / "CMakeCache.txt").read_text().splitlines():
    decoders[".zst"] = lambda raw: subprocess.run(
        ["zstd", "-dc"], input=raw, stdout=subprocess.PIPE, check=True, timeout=30).stdout
radii = Path(__file__).resolve().parents[1] / "examples/PIB.radii"
args = [build / "src/FreeVolume", "-i", probes / "atom.data", "-m", probes / "mol",
        "--atom-radii", radii, "-t", work / "dump"]
sides = [10000, 1, 10, 20, 1, 7, 8, 6, 5]
dump = "".join(f"ITEM: TIMESTEP\n{100*i}\nITEM: NUMBER OF ATOMS\n1\n"
               "ITEM: BOX BOUNDS pp pp pp\n" + f"0 {side}\n" * 3 +
               "ITEM: ATOMS id mol x y z\n1 1 0 0 0\n" for i, side in enumerate(sides))


def short_write():
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (100, 100))


def run(name, options, error=None, path="frames.json", lengths=sides):
    suffix = Path(path).suffix if path else ""
    decoder = decoders.get(suffix)
    folder = work / (f"{name}-{workers}" + (suffix if decoder else ""))
    folder.mkdir()
    dest = folder / path if path else None
    if name == "existing":
        dest.write_text("keep")
    cmd = [*args, *options]
    if path:
        cmd += ["--json", path]
    result = subprocess.run(cmd, cwd=folder, capture_output=True, text=True, timeout=30,
                            env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers),
                                     LD_PRELOAD=str(probes / "seed.so")),
                            preexec_fn=short_write if name.startswith("short") else None)
    (folder / "stdout").write_text(result.stdout)
    (folder / "stderr").write_text(result.stderr)
    assert result.returncode == int(error is not None), (folder, result.stderr)
    assert not list(folder.glob(".tracecore-*")), folder
    if not path:
        return folder
    assert not list(folder.glob("fv-FreeVolume*.json"))
    if error:
        assert error in result.stderr, (folder, result.stderr)
        if name == "existing":
            assert dest.read_text() == "keep"
        else:
            assert not dest.exists()
        return
    raw = dest.read_bytes()
    frames = json.loads(decoder(raw) if decoder else raw)
    data = {obj["frame"]: obj for obj in frames}
    counts = re.findall(r"Frame (\d+): Free-volume found (\d+) times out of (\d+) samples", result.stdout)
    assert len(frames) == len(data) == len(counts)
    for number, hits, draws in counts:
        i = int(number)
        obj = data[i]
        assert obj["PBC"]["angles"] == [90] * 3
        assert obj["PBC"]["xyz"] == [float(format(lengths[i-1], ".6g"))] * 3
        assert obj["probe"]["size"] == 0.75
        assert obj["cell stopping"] == ("confidence" if "confidence" in options else "legacy")
        assert obj["sampling"] == {"samples": int(draws), "hits": int(hits),
                                   "converged": obj["cell status"] == "converged"}
        assert math.isclose(obj["fractional free volume"], int(hits)/int(draws), rel_tol=5e-6)
        fields = {"frame", "PBC", "probe", "fractional free volume",
                  "cell stopping", "cell status", "sampling"}
        if "--analyze-pockets" in options:
            fields.update(("freevolume", "pocket resolution"))
        assert set(obj) == fields, (folder, obj.keys())
    return data


for workers in (1, 4):
    (work / "dump").write_text(dump)
    limit = ["--max-samples", "17"]
    if ".zst" not in decoders:
        run("disabled", limit, "lacks .zst compression", "frames.json.zst")
    cells = run("cells", limit)
    assert set(cells) == set(range(1, 10))
    assert all(obj["cell status"] == "capped" for obj in cells.values())
    assert cells[2]["sampling"]["hits"] == 0
    converged = run("converged", ["--frames", "1", "--max-samples", "20000"])
    assert converged[1]["sampling"] == {"hits": 20000, "samples": 20000, "converged": True}
    pockets = [*limit, "--frames", "9,2-8:2,4", "--cell-stopping", "confidence", "--analyze-pockets"]
    reference = run("separate", pockets, path=None)
    combined = run("pockets", pockets)
    assert set(combined) == {2, 4, 6, 8, 9}
    for i, obj in combined.items():
        original, = json.loads((reference / f"fv-FreeVolume{i}.json").read_text())
        assert obj == dict(original, frame=i)
    # Small accessible regions let the cell converge with few sites per group.
    sparse = probes / f"default-{workers}"
    (work / "dump").write_bytes((sparse / "dump").read_bytes())
    sparse_data = run("sparse", ["--analyze-pockets"],
                      lengths=[1.77975 / cutoff for cutoff in (0.844, 0.835)])
    for i in (1, 2):
        original, = json.loads((sparse / f"fv-FreeVolume{i}.json").read_text())
        assert sparse_data[i]["sampling"]["converged"]
        assert sparse_data[i] == dict(original, frame=i, sampling=sparse_data[i]["sampling"])
    (work / "dump").write_text(dump)
    if workers == 1:
        baseline = cells, combined
    else:
        assert (cells, combined) == baseline
    for suffix in decoders:
        path = "frames.json" + suffix
        assert run("cells", limit, path=path) == cells
        assert run("pockets", pockets, path=path) == combined
        assert run("converged", ["--frames", "1", "--max-samples", "20000"], path=path) == converged
        run("existing", limit, "--json", path)
        # Small output stays buffered until compressor finalization and file close.
        run("short", limit, "Failed writing --json", path)
        # Force a full filter buffer to spill into the failing output file.
        run("short-pockets", ["--frames", "1", "--analyze-pockets", "--max-samples", "1500"],
            "Failed writing --json", path)
        run("unavailable", [*limit, "--frames", "2,10"], "requested frame 10", path)
    run("existing", limit, "--json")
    run("missing", limit, "--json", "missing/result.json")
    run("short", limit, "Failed writing --json")
    run("unavailable", [*limit, "--frames", "2,10"], "requested frame 10")
    (work / "dump").write_text(dump + "ITEM: TIMESTEP\nbad\n")
    run("corrupt", pockets, "results are partial")
    for suffix in decoders:
        run("corrupt", pockets, "results are partial", "frames.json" + suffix)
print("Verified plain and compressed cell and pocket JSON, selected frames, sampling and output failures",
      *decoders)
