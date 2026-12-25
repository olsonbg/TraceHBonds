"""PD08. Compare ordered output and failures across multiple turns of the slot ring."""
import os
from pathlib import Path
import subprocess
import sys

binary, reordered, ids, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()


def frame(n, side):
    return f"""ITEM: TIMESTEP
{99 - n}
ITEM: NUMBER OF ATOMS
3
ITEM: BOX BOUNDS pp pp pp
0 {side}
0 {side}
0 {side}
ITEM: ATOMS id mol x y z
11 1 0 0 0
51 1 {side - 0.25} 0 0
29 1 {n % 7 / 4} 0 0
"""


frames = [frame(n, 10 + n % 5) for n in range(1, 34)]
(work / "good").write_text("".join(frames))
(work / "reader").write_text("".join(frames[:7]) + "ITEM: TIMESTEP\nbad\n")
(work / "cutoff").write_text(frames[0] + frame(2, 6) + "".join(frames[2:]))


def run(program, workers, dump, *options):
    cmd = [program, "-i", ids / "atoms", "-t", dump, "--molecules-from-bonds",
           "--bin-width", "0.3", "--rmax", "4", "--verbose", *options]
    p = subprocess.run(cmd, cwd=work, env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers)),
                       capture_output=True, timeout=20, text=True)
    assert p.returncode == int(dump != "good"), p
    assert f"Starting {workers} threads." in p.stderr, p
    if program == reordered:
        assert "Returning frame 1 after frame 2" in p.stderr, p
    if dump == "good":
        assert "# Selected " in p.stdout, p
    else:
        message = "reader" if dump == "reader" else "cutoff, frame 2: --rmax exceeds"
        assert message in p.stderr and "# Selected" not in p.stdout and "# Mean" not in p.stdout, p
        if dump == "reader":
            assert "frame 8, frame line 2" in p.stderr, p
    return p.stdout


for dump in ("good", "reader", "cutoff"):
    for mode in ([], ["--per-frame"]):
        options = mode + (["--frames", "1-2,4-33:2,32"] if dump == "good" else [])
        expected = run(binary, 1, dump, *options)
        numbers = [int(line.split()[2]) for line in expected.splitlines() if line.startswith("# Frame ")]
        assert numbers == {"good": [1, 2, *range(4, 33, 2)], "reader": list(range(1, 8)),
                           "cutoff": [1]}[dump], numbers
        for program in (binary, reordered):
            assert run(program, 4, dump, *options) == expected, (program, dump, options)
print("PairDist worker order, snapshot release, selection and failure checks passed")
