"""Run the shell examples printed by all five tools on CI fixtures."""
from concurrent.futures import ThreadPoolExecutor
import errno
import fcntl
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import termios

build, fixtures, work = (Path(arg).resolve() for arg in sys.argv[1:])
work.mkdir()
root = Path(__file__).resolve().parents[1]
probes = fixtures / "probes"
env = dict(os.environ, PATH=str(build / "src") + os.pathsep + os.environ["PATH"],
           SLURM_CPUS_PER_TASK="1", LD_PRELOAD=str(probes / "seed.so"))
names = ["TraceHBonds", "TraceHBondsLegacy", "FreeVolume", "MolAssign", "PairDist"]


def drain(fd):
    chunks = []
    while True:
        try:
            data = os.read(fd, 8192)
        except OSError as error:
            if error.errno != errno.EIO:
                raise
            break
        if not data:
            break
        chunks.append(data)
    return b"".join(chunks).decode().replace("\r\n", "\n")


def capture(name, terminal):
    stream = "stderr" if name.startswith("TraceHBonds") else "stdout"
    pipes = dict(stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    args = [name, "--help" if terminal else "-h"]
    if terminal:
        master, slave = os.openpty()
        with os.fdopen(master, "rb"), ThreadPoolExecutor(1) as pool:
            with os.fdopen(slave, "wb"):
                fcntl.ioctl(slave, termios.TIOCSWINSZ, struct.pack("HHHH", 24, 80, 0, 0))
                pipes[stream] = slave
                reader = pool.submit(drain, master)
                result = subprocess.run(args, cwd=work, env=env, timeout=10, **pipes)
            output = reader.result()
    else:
        result = subprocess.run(args, cwd=work, env=env, timeout=10, **pipes)
        output = getattr(result, stream).decode()
    assert result.returncode == 1 and output, args
    assert not (result.stdout if stream == "stderr" else result.stderr), args
    assert all(len(line) <= 80 for line in output.splitlines()), args
    return output


def exercise(folder, command):
    folder.mkdir()
    shutil.copy(root / "tests/arc_snapshot.arc", folder / "molecule.arc")
    (folder / "molecule.mdf").write_text("""@molecule Molecule
XXXX_1:D O don ? 0 0 0 1 0 8 1 0 H A
XXXX_1:H H h1o ? 0 0 0 1 0 8 1 0 D
XXXX_1:A O o2h ? 0 0 0 1 0 8 1 0 D
""")
    shutil.copy(fixtures / "ids/atoms", folder / "system.data")
    shutil.copy(fixtures / "ids/valid", folder / "run.dump")
    shutil.copy(probes / "atom.data", folder / "PIB.data")
    shutil.copy(probes / "mol", folder / "molecules.txt")
    (folder / "dump.lammpstrj.gz").write_bytes(gzip.compress((probes / "legacy-1/dump").read_bytes()))
    (folder / "examples").mkdir()
    shutil.copy(root / "examples/PIB.radii", folder / "examples")
    assert re.fullmatch(r"[a-zA-Z0-9 ./\\\n-]+", command), command
    with (folder / "stdout").open("w") as out, (folder / "stderr").open("w") as err:
        subprocess.run(["/bin/sh", "-ec", command], cwd=folder, env=env, timeout=15,
                       stdout=out, stderr=err, check=True)
    name = command.split()[0]
    if name == "PairDist":
        table = (folder / "stdout").read_text()
        assert "# Mean of 2 equally weighted frames" in table
        rows = [line.split() for line in table.splitlines() if line and not line.startswith("#")]
        assert len(rows) == 50 and all(len(row) == 10 for row in rows)
        assert any(float(row[1]) > 0 for row in rows)
    elif name == "MolAssign":
        assert "2 atoms" in (folder / "first.data").read_text()
        dump = (folder / "first.dump").read_text()
        assert dump.count("ITEM: NUMBER OF ATOMS\n2\n") == 2 and "\n51 " not in dump
    elif name == "FreeVolume" or "--freevolume" in command:
        for frame in (1, 2):
            cell, = json.loads((folder / f"fv-FreeVolume{frame}.json").read_text())
            assert cell["fractional free volume"] == frame / 10000
            assert sum(group["count"] for group in cell["freevolume"]) == 2 * frame
    else:
        prefix = "old" if name.endswith("Legacy") else "HBonds"
        assert (folder / f"{prefix}-list.dat").read_text().split() == "0 Molecule D Molecule H Molecule A".split()


for name in names:
    redirected = capture(name, False)
    for mode, output in (("redirect", redirected), ("tty", capture(name, True))):
        (work / f"{name}-{mode}.txt").write_text(output)
        assert output == redirected, name
        lines = iter(output.splitlines())
        found = []
        for line in lines:
            if not line.startswith(tuple("    " + tool + " " for tool in names)):
                continue
            command = line
            while line.endswith("\\"):
                line = next(lines)
                assert line.startswith("      ")
                command += "\n" + line
            found.append(command.split()[0])
            exercise(work / f"{name}-{mode}-{len(found)}", command)
        assert found == ([name, names[0], name, "FreeVolume"] if name.endswith("Legacy") else [name]), found
print("Passed 16 shell examples from redirected and 80-column terminal help")
