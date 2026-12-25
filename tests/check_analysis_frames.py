"""R23 and UX01. Run after check_lammps_ids and check_probe_radius in the same CI directory."""
import gzip
import os
from pathlib import Path
import re
import subprocess
import sys

build, run, work = (Path(arg).resolve() for arg in sys.argv[1:4])
work.mkdir()
ids = run / "ids"
lam = ["-i", ids / "atoms", "-m", ids / "mol"]
hb = ["--list", "-p", "hb", "-s", ".dat"]
cutoffs = ["-a", "90", "-r", "2.5"]
extra = ["--neighborhist", "--sizehist", "--jsonall"]
volume = ["--atom-radii", ids / "map", "--max-samples", "10", "--analyze-pockets"]
dump = (ids / "valid").read_bytes()
bond, empty = dump[:dump.index(b"ITEM: TIMESTEP", 1)], dump[dump.index(b"ITEM: TIMESTEP", 1):]
arc = Path(__file__).with_name("arc_snapshot.arc").read_bytes()
split = arc.index(b"PBC ", arc.index(b"PBC ") + 1)
box, far = arc[arc.index(b"PBC "):split], arc[split:]
mdf = """@molecule Molecule
XXXX_1:D O don ? 0 0 0 1 0 8 1 0 H A
XXXX_1:H H hyd ? 0 0 0 1 0 8 1 0 D
XXXX_1:A O acc ? 0 0 0 1 0 8 1 0 D
"""


def invoke(name, args=(), error=None, root=build, *, binary=None, limits=cutoffs):
    folder = work / f"{mode}-{workers}-{name}"
    folder.mkdir()
    if binary is None:
        binary = "FreeVolume" if mode == "fv" else "TraceHBonds"
    if mode != "fv":
        args = [*limits, *args]
    env = dict(os.environ, SLURM_CPUS_PER_TASK=str(workers), LD_PRELOAD=str(run / "probes/seed.so"))
    result = subprocess.run([root / "src" / binary, *inputs, *args], env=env, cwd=folder,
                            capture_output=True, timeout=15, text=True)
    (folder / "stdout").write_text(result.stdout)
    (folder / "stderr").write_text(result.stderr)
    assert result.returncode == int(error is not None), (folder, result.stderr)
    if error:
        assert error in result.stderr and not list(folder.glob("hb*")), (folder, result.stderr)
    return folder


def outputs(folder):
    files = {p.name: p.read_bytes() for p in folder.glob("*.dat")}
    # Match check_arc.py. This chain index depends on worker completion order.
    for name, data in files.items():
        if re.fullmatch(r"hb\d+\.dat", name):
            files[name] = re.sub(rb"(?m)^# Current Element : [0-9]+$", b"", data)
    if "hb-list.dat" in files:
        files["hb-list.dat"] = sorted(files["hb-list.dat"].splitlines())
    for p in folder.glob("*.json"):
        files[p.name] = p.read_bytes()
    files["cells"] = sorted(re.findall(r"Frame [0-9]+: .*", (folder / "stdout").read_text(), re.M))
    return files


def check_arguments():
    invalid = [
        (["-a", "90"], "Missing -r", "angstroms"),
        (["-r", "2.5"], "Missing -a", "degrees"),
        ([], "Missing -r", "Missing -a"),
        ([*cutoffs, "--frames", "2", "5"], "Unexpected argument '5'", "--frames 2,5"),
        ([*cutoffs, "--", "extra.dat"], "Unexpected argument 'extra.dat'", "positional"),
    ]
    for flag, units, values in [("-r", "angstroms", ["0", "-1", "2,5"]),
                                ("-a", "degrees", ["-1", "180", "181", "oops"])]:
        for value in [*values, "", "nan", "inf", "1e999", "1e-999", "2x"]:
            invalid.append(([flag, value, *cutoffs], f"Invalid {flag} value '{value}'", units))
    for index, (args, message, hint) in enumerate(invalid):
        failed = invoke(f"reject{index}", ["--verbose", *args], message, limits=[])
        assert hint in (failed / "stderr").read_text(), failed
        assert "Starting " not in (failed / "stdout").read_text(), failed
    for index, angle in enumerate(("0", "179.99")):
        valid = invoke(f"limits{index}", ["--frames", "2,5"],
                       limits=["--rcutoff=2.5e0", "--anglecutoff", angle])
        assert [row.split()[0] for row in outputs(valid)["hb-list.dat"]] == [b"1", b"4"]
    for name, binary, args in [
        ("small", "TraceHBonds", ["-r", "0.1", "-a", "90"]),
        ("legacy", "TraceHBondsLegacy", ["-r", "oops", "extra"]),
    ]:
        empty_run = invoke(name, binary=binary, limits=args)
        assert "No hydrogen bonds found" in (empty_run / "stdout").read_text(), empty_run
        assert not (empty_run / "hb-list.dat").exists()


for mode in ("hb", "arc", "fv"):
    path = work / (mode + (".arc" if mode == "arc" else ".gz"))
    if mode == "arc":
        path.with_suffix(".mdf").write_text(mdf)
        inputs = ["-i", path, "-H", "hyd", "-A", "acc", *hb]
        frames = [far, box, box, far, box, box, far]
    else:
        inputs = [*lam, "-t", path, *(volume if mode == "fv" else ["-H", "hydrogen", "-A", "acceptor", *hb])]
        frames = [empty, bond, bond, empty, bond, bond, empty]

    def write(data):
        path.write_bytes(data if mode == "arc" else gzip.compress(data))

    for workers in (1, 4):
        write(b"".join(frames))
        if mode != "fv":
            check_arguments()
        options = [] if mode == "fv" else extra
        full = outputs(invoke("default", options))
        assert full == outputs(invoke("all", [*options, "--frames", "all"]))
        if len(sys.argv) > 4:
            assert full == outputs(invoke("baseline", options, root=Path(sys.argv[4]).resolve()))
        chosen = outputs(invoke("filtered", [*options, "--frames", "5,2-7:3,2"]))
        if mode == "fv":
            assert set(chosen) == {"fv-FreeVolume2.json", "fv-FreeVolume5.json", "cells"}
            assert chosen["cells"] == [s for s in full["cells"] if s.startswith(("Frame 2:", "Frame 5:"))]
            for i in (2, 5):
                key = f"fv-FreeVolume{i}.json"
                assert chosen[key] == full[key]
        else:
            assert [row.split()[0] for row in chosen["hb-list.dat"]] == [b"1", b"4"]
            assert chosen["hb-NN-AllFrames.dat"].splitlines()[0].split() == b"Frame 2 Frame 5".split()
            # Histogram counts and element indices span the selected trajectory.
            write(frames[1] + frames[4])
            compact = outputs(invoke("compact", options))
            write(b"".join(frames))
            for prefix in ("hb", "hb-Structure"):
                for slot, i in enumerate((2, 5), 1):
                    assert chosen[f"{prefix}{i}.dat"] == compact[f"{prefix}{slot}.dat"]
            for option in ("--all", "--lifetime"):
                failed = invoke(option, ["--verbose", option, "--frames", "2-3,5"], "contiguous")
                assert "Starting " not in (failed / "stdout").read_text()
            for i, selection in enumerate(("2-7", "5-7,2-4", "2-6:2,3-7:2")):
                result = invoke(f"life{i}", ["--lifetime", "--frames", selection])
                assert (result / "hb-lifetimes.dat").read_text().splitlines()[-1].split() == ["2", "0", "0.5"]
            zero = invoke("zero", ["--lifetime", "--frames", "4-7"])
            assert not (zero / "hb-lifetimes.dat").exists()
        for i, invalid in enumerate((["0"], ["2-4:0"], ["all", "--frames", "2"])):
            invoke(f"invalid{i}", ["--frames", *invalid], "--frames")
        invoke("missing", ["--frames", "9"], "requested frame 9")
        partial = invoke("partial", ["--frames", "2,9"], "requested frame 9")
        if mode == "fv":
            assert "results are partial" in (partial / "stderr").read_text()
        write(b"".join(frames[:3]) + (b"PBC bad\n" if mode == "arc" else b"ITEM: TIMESTEP\nbad\n"))
        invoke("skipped", ["--frames", "2"], "frame 4,")
        if mode != "arc":
            path.write_bytes(gzip.compress(b"".join(frames))[:-5])
            invoke("compressed", ["--frames", "2"], "Error reading")
print("LAMMPS and ARC selection, lifetime origins and seeded pocket checks passed")
