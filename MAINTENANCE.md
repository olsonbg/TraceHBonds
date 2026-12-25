# Maintaining TraceHBonds

## Build and routine checks

See [installation](README.md#installation) and the [baseline procedure](TESTING.md).
Use separate out-of-source directories under the ignored build directory.
Record the compiler and native CPU because CMake enables native optimization
and LTO. The project leaves the C++ dialect to the toolchain. Preserve its
extensions, the generated TraceHBondsConfig.h and feature definitions.

TraceHBonds, FreeVolume, MolAssign and PairDist link TraceCore. The
[shared code audit](docs/SharedCodeAudit.md) describes the pre-retirement
entry points, reader policies, ownership and output differences.

List implementation sources in TRACE_CORE_SOURCES in
[src/CMakeLists.txt](src/CMakeLists.txt). Keep each main function in its
executable target and link that target privately to TraceCore. Declare
external libraries on TraceCore so CMake passes them to consumers.
Reconfigure after source changes and run the [archive check](TESTING.md#m10-final-validation).

Keep Boost.Iostreams public on TraceCore through `Boost::iostreams`.
Prefer BoostConfig.cmake. Reserve FindBoost and its scoped CMP0167
compatibility setting for installations without a usable package.
Check [both discovery paths](TESTING.md#r21d-boost-discovery) after
changing dependencies. Verify Threads and optional BZip2, LibLZMA and ZLIB
in the configure output and effective compiler flags. Linux pthread builds
are the reference. The serial fallback and Windows cross-build are unverified.
When Doxygen is detected, the optional docs target builds API documentation.
Maintain the shared [main page](docs/include/mainpage.dox) for HTML and
LaTeX. The historical README.md.html snapshot is unused. Keep file comments
on implementations referenced by call graphs. Run the [documentation
checks](TESTING.md#m12-api-documentation) in a fresh directory so stale
files cannot mask missing pages.

Before handing off, inspect Git status, staged and unstaged diffs and new
files. Check Markdown links and anchors, run applicable regression checks
and record skipped checks in [project status](PROJECT_STATUS.md).

For FreeVolume performance work, follow the [FV02 benchmark](TESTING.md#fv02-freevolume-profiling).
Keep THB_PROFILE_FREEVOLUME confined to a separate build.
Run [FV03 replay](TESTING.md#fv03-deterministic-freevolume-replay) before
and after changing either search or integration. Keep the replay macro
out of regular and timing builds.

The [FV04 grid](TESTING.md#fv04-periodic-atom-grid) belongs to one frame.
PeriodicGrid stores snapshot indices and applies the original minimum-image
test to each candidate. Each bin spans at least the largest used cutoff
unless the whole axis fits in a single bin. A conservative rounding margin
and a cap on bins per axis may widen bins. The cap keeps storage proportional
to atom count even in sparse boxes. Near-boundary atoms wrap for indexing
only. Coordinates outside [−L, 2L) on any axis trigger an exhaustive frame
scan to avoid reducing distant images inconsistently.

[FV05 grouping](TESTING.md#fv05-site-grid) builds a separate PeriodicGrid
over free sites with a cutoff of twice the probe radius. The bin cap
uses the number of sites. Each site checks only earlier indices and
includes exact cutoff matches. If the squared cutoff is outside the
normal floating-point range, check every unordered pair. Sort earlier
neighbors before appending later ones in index order. This preserves
the first visits of the exhaustive DFS and the inputs to groupBox.

[FV06 integration](TESTING.md#fv06-integration-grid) uses a nonperiodic
IntegrationGrid for at least 16 placed centers in dedicated groups with normal
squared probe radii. Smaller groups use the direct scan.
Each axis uses the box span divided by the probe diameter, rounded down
with at least one bin and capped at the ceiling of the cube root of
eight times the site count. Each sphere goes into every bin intersecting
its Cartesian bounds in site order. A draw searches just its own bin
and tests squared distance strictly below the squared probe radius.

[R09 placement](TESTING.md#r09-periodic-placement) handles each axis
independently in groupBox for dedicated Monte Carlo groups. If the
padded bounds fit within one period, keep the compact interval. Otherwise
look for the widest gap between sorted coordinates. A gap at least one
diameter wide permits a cut with no lost overlap. If none exists, sample
one full period and include neighboring images that reach into the box.
Combine the axis choices at edges and corners. The ordinary distance test
stops at the first hit, so extra images cannot multiply the hit count.
Keep the original sites for JSON and the volume bound.
Use the current replay commands in R09 when
checking new work against a historical binary.

[R10 stopping](TESTING.md#r10-integration-stopping) uses cumulative
hits in src/IntegrationStopping.h for dedicated group integration and
optional whole-cell confidence stopping. Sampling::confidenceFinished
applies the cap even on partial batches. Sampling::finished retains the
default cell comparison. Changes to
batch size must update the checkpoint number and the tests together.

## Troubleshooting

- [MolAssign](src/molAssignMain.cpp) calls ReadLAMMPSConnections directly.
  Use distinct new paths. Output order is trajectory, data, then map.
  Exit 1 can leave earlier files and part of the current file. Check
  stderr for the frame and line, and retain failed attempts separately.
  For an unknown selection, export the full map with the same assignment
  method. Every ID in a range must appear in the second column.
  A selected data file requires an extra input pass before output. If
  PlanLAMMPSSubset rejects a section, check for atom references before
  considering support. See the [LAMMPS load checks](TESTING.md#ma05-molassign-data-selection).

- Missing frames or files can indicate unsupported compression, a missing
  matching MDF file, a trajectory header mismatch or an unwritable directory.
  Check stderr, stdout and the expected file set. TraceHBonds and FreeVolume
  call RunCommandLine in [CommandLine.cpp](src/CommandLine.cpp) and propagate
  input failures. For valid zero-bond runs expect exit 0 and no
  list. See the [status regression](TESTING.md#r18-reader-exit-status).
- For unexpected worker counts inspect SLURM_CPUS_PER_TASK, then
  SLURM_CPUS_ON_NODE and Linux affinity. The reader uses the worker pool.
  If completion stalls, compare frames declared with jobs returned.
- For FreeVolume check the [required type mapping](README.md#free-volume).
  RunCommandLine owns the table through worker shutdown. Before dispatch
  doArcFile prepares squared cutoffs in topology order. Use maxCutoff for
  future grid sizing. It excludes unused types and includes the probe.
  FreeVolume reports FFV on stdout. Use `--analyze-pockets` for per-frame
  JSON and `--json FILE` for a trajectory array.
  Check stderr for caps and inspect both JSON levels when available.
  The frame's `cell status` describes only its FFV stopping rule. Keep
  `pocket resolution` independent of this and of group integration caps.
  [Sampling checks](TESTING.md#freevolume-sampling-limits) cover zero hits.
  The output prefix is fixed. Start each run in a fresh directory.

## Recovery

Inspect `git show --stat pre-split-baseline`. To recover the exact build inputs
without replacing working files, use `git worktree add --detach ../TraceHBonds-reference pre-split-baseline`
in an authorized session with an unused sibling path. Point tests to the
original external datasets. Keep the reference build separate from candidate
builds. The tag is local and will be absent in other clones unless shared.

## Versioning and release preparation

Set the shared version once in the top-level CMake `PROJECT` declaration.
Use a major increment for incompatible CLI changes, a minor increment for
compatible features and a patch increment for compatible fixes. Reconfigure
to regenerate TraceHBondsConfig.h and the Doxygen project number.
Update the README and changelog, then run
`python3 -B tests/check_version.py "$B" MAJOR.MINOR.PATCH` with the Release
build directory and expected version. Check the generated manual too.

Record the exact tested commit and validation results before requesting
tag approval. Verify the approved signed annotated tag with `git verify-tag`
and compare its peeled commit to the tested commit. Keep local integration,
tagging, publication and release approvals separate.

## Historical combined tool

Use a separate source tree and build directory for the signed 3.2.0 release.
From the repository root, verify the tag and export its sources locally.

```bash
(
  set -eo pipefail
  git verify-tag v3.2.0
  test "$(git rev-parse 'v3.2.0^{commit}')" = a0c87905e87e938d9c3daeb7c3d528433d1d48f1
  mkdir -p build/work
  old=$(mktemp -d build/work/v3.2.0.XXXXXX)
  mkdir "$old/source"
  git archive v3.2.0 | tar -x -C "$old/source"
  cmake -S "$old/source" -B "$old/build" -DCMAKE_BUILD_TYPE=Release
  cmake --build "$old/build" --target TraceHBondsLegacy
  "$old/build/src/TraceHBondsLegacy" --version
)
```

Keep the original command, compiler and inputs for reproducibility. Check
range coverage before using this tool. The [audit](docs/LegacyRetirement.md)
documents a crash with incomplete assignments and differences in exit status.
