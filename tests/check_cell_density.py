"""R11 only. Instrument a private copy of the sampling loop, leaving production intact."""
import argparse
from pathlib import Path
import os
import subprocess

parser = argparse.ArgumentParser()
parser.add_argument("release", type=Path)
parser.add_argument("work", type=Path)
args = parser.parse_args()
root = Path(__file__).resolve().parents[1]
pib = root / "datafiles/PIB"
work = args.work.resolve()
work.mkdir()
source = (root / "src/freeVolume.cpp").read_text()
start = source.index("bool freeVolume(")
prefix, loop = source[:start], source[start:]


def replace(old, new):
    global loop
    assert loop.count(old) == 1, old
    loop = loop.replace(old, new)


replace("std::mt19937 gen(rd());", """
    const unsigned seed = std::stoul(std::getenv("TEST_SEED"));
    std::mt19937 gen(seed);
    unsigned current = 0, candidate = 0;
    std::ofstream log("frame-" + std::to_string(TrjIdx + 1));
    log << "draws hits density groups singletons largest current candidate\\n";
""")
# Keep a common prefix of uniform draws. Continue the loop after either
# stopping time to measure grouping at twice the candidate sample count.
replace("""if (options.cellConfidence)
		goodEnough = sampling.confidenceFinished(throwsPerCheck, options.maxSamples);
	else
		goodEnough = sampling.finished(throwsPerCheck, options.maxSamples, freeVolumePrevious, 0.00001);""",
        r"""
    const bool stop = sampling.finished(throwsPerCheck, options.maxSamples, freeVolumePrevious, 0.00001);
    const unsigned n = sampling.total;
    if (!current && stop && !sampling.capped)
        current = n;
    if (!candidate && freevolume::integrationConverged(sampling.hits, n))
        candidate = n;
    goodEnough = n == options.maxSamples || (current && candidate && n >= 2 * candidate);
    if (n == 80000 || n == current || n == candidate || n == 2 * candidate || goodEnough) {
        std::vector<std::vector<Point>> groups;
        groupFreeVolume(Cell, rProbe, &freeVolumeCoord, &groups, true);
        size_t largest = 0, singles = 0, count = 0;
        for (const auto &group : groups) {
            largest = std::max(largest, group.size());
            singles += group.size() == 1;
            count += group.size();
        }
        if (count != sampling.hits)
            throw std::runtime_error("Sites lost during grouping");
        log << n << ' ' << count << ' ' << count / (Cell.x()*Cell.y()*Cell.z())
            << ' ' << groups.size() << ' ' << singles << ' ' << largest
            << ' ' << current << ' ' << candidate << '\n';
    }
    if (goodEnough)
        return true; // No integration or output of group volumes in this experiment.
""")
copy = work / "observed.cpp"
copy.write_text(prefix + loop)
exe = work / "observe"
cache = (args.release / "CMakeCache.txt").read_text().splitlines()
zstd = ["-lzstd"] if "TRACE_ZSTD:INTERNAL=ON" in cache else []
subprocess.run(["c++", "-O3", "-march=native", "-flto=auto", "-DPTHREADS",
                "-I", root / "src", "-I", args.release, copy, root / "src/freeVolumeMain.cpp",
                args.release / "src/libTraceCore.a", "-pthread", "-lboost_iostreams",
                "-lboost_random", "-lboost_regex", "-lbz2", "-llzma", "-lz", *zstd, "-o", exe], check=True)
for seed, workers in [(2, 1), (2, 4), (11, 1), (29, 1)]:
    run = work / f"{seed}-{workers}"
    run.mkdir()
    with (run / "log").open("w") as output:
        subprocess.run([exe, "--verbose", "--analyze-pockets", "--max-samples", "10000000",
                        "--atom-radii", root / "examples/PIB.radii",
                        "-i", pib / "4000000-final.data", "-m", pib / "molecules.txt",
                        "-t", pib / "dump-000000-2timesteps.lammpstrj.gz"],
                       cwd=run, env=dict(os.environ, SLURM_CPUS_PER_TASK=str(workers),
                                         TEST_SEED=str(seed)), timeout=180,
                       stdout=output, stderr=subprocess.STDOUT, check=True)
    assert f"Starting {workers} threads" in (run / "log").read_text()
    for frame in (1, 2):
        path = run / f"frame-{frame}"
        print(path, path.read_text(), flush=True)
        if workers == 4:
            assert path.read_bytes() == (work / "2-1" / path.name).read_bytes()
        rows = [line.split() for line in path.read_text().splitlines()[1:]]
        current, candidate = map(int, rows[-1][-2:])
        assert current and candidate
        assert {80000, current, candidate, 2*candidate} <= {int(row[0]) for row in rows}
        if seed == 2:
            # Original R10 Release JSON at the common 80k prefix (GCC/libstdc++).
            expected = {1: (5974, 1709, 870, 84), 2: (6172, 1694, 869, 74)}
            prefix80 = next(row for row in rows if int(row[0]) == 80000)
            assert tuple(int(prefix80[i]) for i in (1, 3, 4, 5)) == expected[frame]
