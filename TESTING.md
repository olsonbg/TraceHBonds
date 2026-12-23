# Regression and timing plan

These are proposed Linux checks for [M01](TASKS.md#m01-baseline). They have
not been run. Obtain approval before configuring, compiling or executing.
The repository has no registered CTest suite. Travis describes compilation only.

## Reference

From the repository root, confirm the tag resolves to 2fb1d1a and the diff
below is empty. If build inputs differ, use a detached reference worktree
as described in [maintenance](MAINTENANCE.md). Keep DATA pointed to the
original external inputs. Use an unused build directory.

```bash
git rev-parse --short pre-split-baseline
git diff pre-split-baseline -- CMakeLists.txt config src docs
ROOT="$PWD"
DATA="$ROOT/datafiles"
mkdir build/baseline
(cd build/baseline && cmake -DCMAKE_BUILD_TYPE=Release ../.. && cmake --build .)
EXE="$ROOT/build/baseline/src/TraceHBonds"
export SLURM_CPUS_PER_TASK=4
```

Stop on failure. Record compiler, CMake cache, effective compile and link
flags, compression support, input checksums, affinity and worker count.
Use the same host and configuration for candidate builds. The local datafiles
symlink is outside Git. If missing, record the gap and obtain equivalent
approved fixtures. Never write into input or historical result directories.

## Focused cases

Use Bash and GNU time. Each invocation creates a unique working directory
and records logs, status and timing alongside the generated files.

```bash
run_trace_case() (
  work=$(mktemp -d "$ROOT/build/trace-case.XXXXXX") || exit 1
  echo "$work"
  cd "$work" || exit 1
  /usr/bin/time -f 'wall=%e user=%U system=%S maxrss_kib=%M' -o timing.txt \
    "$EXE" --verbose "$@" >stdout.log 2>stderr.log
  result=$?
  echo "$result" >exit.txt
  exit "$result"
)

pib="$DATA/PIB"
run_trace_case --freevolume -i "$pib/4000000-final.data" \
  -m "$pib/molecules.txt" -t "$pib/dump-000000-2timesteps.lammpstrj.gz"

arc="$DATA/KnownGoodResults/data/D4out-NPT331"
hb=(-p HBonds -s .dat -r 2.5 -a 90.0 -H h1o -A o2h -A o1=)
run_trace_case -i "${arc}-singleframe.arc.xz" "${hb[@]}" --lengths --angles --list
run_trace_case -i "${arc}-singleframe.arc.xz" "${hb[@]}" --sizehist --neighborhist

big="$DATA/BigTest"
run_trace_case -i "$big/S0002.data" -m "$big/Large-molecules.txt" \
  -t "$big/S0002-nve-fixed2.lammpstrj-2frames.xz" \
  -p HBonds -s .dat -r 2.5 -a 90 -H ho -A oh -A o --all
```

The PIB gzip file has two scaled-coordinate frames. The similarly named
PIB XZ dump uses an unsupported column layout. Confirm the proposed BigTest
force-field selection finds bonds before adopting it as a reference.

## Broader checks and acceptance

- Run `run_trace_case -i "${arc}.arc.xz" "${hb[@]}" --all` for multi-frame
  lifetimes and histograms. Compare with the current baseline first. Treat
  historical KnownGoodResults as secondary evidence.
- Exercise individual modes, repeated acceptor types, size histograms with
  JSON, JSONALL and INCELL, and a separate POV-Ray case. Check help, missing
  arguments, no calculation, mixed flags and CAR/ARC with --freevolume.
  Record diagnostics and missing files even on a zero exit.
- For hydrogen bonds compare filenames and bytes first. Check frame counts,
  bins, chains, lifetime columns and structures. If frame completion order
  differs, pair list rows with corresponding lengths and angles before
  sorting by frame and atom identities. Preserve duplicates and investigate
  differences at printed precision. Keep raw outputs.
- For PIB expect fv-FreeVolume1.json and fv-FreeVolume2.json. Parse each,
  check cell dimensions and probe radius, count locations per group, check
  finite nonnegative volumes and a fraction in [0,1]. Compare per-frame
  fractions, summed volumes and group distributions across repeated trials.
  Both sampling stages use random_device. Establish variability with the
  reference before judging candidate differences.
- Manually inspect representative output and diagnostic logs. Record any
  hang, crash or invalid output as a finding. Bound expensive cases using
  the available machine budget. A timeout cannot count as a pass.

## Timing

For each executable repeat the same PIB and multi-frame ARC workloads with
SLURM_CPUS_PER_TASK set to 1 and then 4 where resources permit. Verify the
reported count. Use one warm-up and at least five measured runs per case,
adding trials for stochastic variation. Alternate reference and candidate.
Report medians and spread of wall time, CPU time and peak RSS with sample
counts for free volume. Keep verbosity and output storage consistent.
