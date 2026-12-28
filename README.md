TraceHBonds
=====

A toolkit for analyzing molecular structure and dynamics in molecular simulations.

[![Linux CI](https://github.com/olsonbg/TraceHBonds/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/olsonbg/TraceHBonds/actions/workflows/ci.yml)

![Hydrogen bond strings, colored by chain length](/images/HydrogenBondStringsB.png?raw=true "Hydrogen Bond strings")

TraceHBonds is a collection of four command-line tools for analyzing
molecular dynamics simulations.

- **[TraceHBonds](#usage)** — Analyze hydrogen bonds, chains, geometries, and lifetimes.
- **[FreeVolume](#free-volume)** — Estimate fractional free volume and characterize free-volume pockets.
- **[MolAssign](#molassign)** — Identify molecules, assign molecule IDs, and extract selected molecules.
- **[PairDist](#pairdist)** — Calculate total, intramolecular, and intermolecular pair distribution functions.

All four tools support [LAMMPS](#lammps) data files and trajectories.
TraceHBonds additionally supports [Discover](#discover) CAR/ARC and MDF files.

[Version 4.1.0](RELEASE_NOTES_4.1.0.md) adds Blender 5 visualization,
PairDist plots and LAMMPS molecule totals.

[Version 4.0.0](RELEASE_NOTES_4.0.0.md) removed TraceHBondsLegacy.
See [migration examples](#migrating-from-22) for TraceHBonds and FreeVolume.
All dedicated tools support the same [LAMMPS molecule sources](#molecule).
Check the migration notes there before comparing switch counts with 3.0.0.
All executables use the configured project version. Run any
executable with `--version` alone to print its name and version to stdout
and exit successfully without input files. Use `--v` for `--verbose`.

For scripts, `-h` and `--help` exit with status 1 on all four tools.
TraceHBonds prints help to stderr. FreeVolume,
MolAssign and PairDist print it to stdout. To capture TraceHBonds help,
use `TraceHBonds --help 2>help.txt` and account for the exit status.

Developers can start with the [project handoff](PROJECT_STATUS.md),
[roadmap](TASKS.md), [testing guide](TESTING.md) and
[maintenance guide](MAINTENANCE.md).

# Contents

  * [Installation](#installation)
  * [Migrating from 2.2](#migrating-from-22)
  * [Usage](#usage)
      * [Free volume](#free-volume)
      * [PairDist](#pairdist)
      * [MolAssign](#molassign)
  * [Input](#input)
      * [Discover](#discover)
      * [LAMMPS](#lammps)
  * [Output](#output)
      * [Hydrogen bond strings](#sizehist)
          * [Generating Images](#generating-images)
      * [Neighbor distance in chains](#neighborhist)
      * [Hydrogen bond lengths](#lengths)
      * [Hydrogen bond angles](#angles)
      * [Hydrogen bond list](#list)
      * [Hydrogen bond lifetime correlations](#lifetime)

# Installation

Use CMake 3.10 or later, a C++ compiler, pthreads and Boost.Iostreams.
For compressed input or FreeVolume JSON output, install the corresponding
zlib, BZip2 or LibLZMA development libraries and Boost.Iostreams with
support for the chosen codec. For Zstd input and FreeVolume JSON output, install the Zstd
development library and Boost.Iostreams with Zstd support. CMake checks
for both automatically. Use `-DENABLE_ZSTD=OFF` to disable this check
and both Zstd features. Doxygen is optional.

To compile the program in a fresh checkout

```bash
mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=release ..
make
src/TraceHBonds --help
src/FreeVolume --help
src/MolAssign --help
src/PairDist --help
```

For API documentation, install Doxygen, Graphviz and a TeX toolchain
before configuring. From the build directory, run

```bash
make docs
```

Open `docs/html/index.html` for the command lines, frame ownership,
hydrogen-bond geometry, free-volume sampling and pair distributions. LaTeX sources are in
`docs/latex`. See [documentation checks](TESTING.md#m12-api-documentation)
for PDF generation and link validation.

To cross-compile, use your toolchain cmake file as:

```bash
cmake -DCMAKE_BUILD_TYPE=release -DCMAKE_TOOLCHAIN_FILE=<Toolchain cmake file> ..
```

# Migrating from 2.2

The combined program was called `TraceHBonds` in 2.2 and
`TraceHBondsLegacy` in 3.x. Version 4.x provides four tools. Use a fresh build directory to avoid
leftover executables. For historical reproduction, use the original revision
and inputs. The signed tag `v3.2.0` is the last release with `TraceHBondsLegacy`.
Build it separately using [these instructions](MAINTENANCE.md#historical-combined-tool).
See the [compatibility audit](docs/LegacyRetirement.md) for numerical differences.

The following combined command uses the 3.2.0 executable.

```bash
TraceHBondsLegacy --freevolume -i PIB.data \
  -m molecules.txt -t dump.lammpstrj.gz
```

For dedicated FreeVolume, supply a radius for every atom type. Verify
that the example mapping matches your PIB data. Use a fresh output
directory for each run because both commands write pocket JSON with
the same filenames. Adjust input paths accordingly.

```bash
FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz \
  --atom-radii examples/PIB.radii --analyze-pockets
```

Omit `--analyze-pockets` for whole-cell FFV only.
The default `--cell-stopping legacy` retains the whole-cell stability
test. Both cell stopping modes enforce a sample cap. Pocket integration
uses periodic placement and a separate confidence rule. Check warnings
for capped estimates before comparing volumes with older runs.

For hydrogen bonds, use the full ARC filename and keep `molecule.mdf`
beside `molecule.arc`. These examples use the hydrogen and acceptor
types from the MDF and write lists with different prefixes.

```bash
# Historical 3.2.0 build
TraceHBondsLegacy -i molecule.arc -p old -s .dat \
  -r 2.5 -a 90 -H h1o -A o2h --list
# Current build
TraceHBonds -i molecule.arc -p HBonds -s .dat \
  -r 2.5 -a 90 -H h1o -A o2h --list
```

Supply a positive H–A cutoff in angstroms (`-r`), a D–H–A cutoff (`-a`)
from 0 inclusive to 180 exclusive in degrees and an analysis such as `--list` or `--all`.
Unlike the combined program, `TraceHBonds` uses periodic angles, so results can change near cell
boundaries. Use the historical build for raw-coordinate angles. Check exit
status in scripts. TraceHBonds and FreeVolume return 1 for input or output
failures. Check stderr for the affected file and, for per-frame files, its
one-based source frame. Other frames can finish and leave a partial set of results.
Discard incomplete results and retry in a fresh directory after correcting
the path, permissions or available space.

## Reusing output paths

TraceHBonds and FreeVolume now reject existing result files by default.
For scripts that rerun an analysis, use a fresh directory, change the
TraceHBonds prefix or choose a new FreeVolume `--json FILE`. To deliberately
replace results, spell `--overwrite` in full. This covers all requested
files, including per-frame pocket JSON. Check those names before running.

Each file is published separately after it closes successfully. New files
require hard-link support in the destination directory. Replacement requires
a writable regular file with a single link. Inputs, symbolic links and
directories are protected. Avoid concurrent writers to the same paths.
If one file fails, other files may already have been published.

If TraceHBonds has no new result for a requested path, it leaves any old
file there and reports stale output with exit status 1, even with
`--overwrite`. Move the old file or change the prefix before retrying.

MolAssign always requires new paths. PairDist writes to stdout, so the
shell controls replacement with `>`. This also applies to redirected
FreeVolume tables.

# Usage

The examples assume the executables are on PATH. With `TraceHBonds`, select
one or more of `--lifetime`, `--lengths`, `--angles`, `--list`, `--sizehist`
and `--neighborhist`, or use `--all` for all six. Output modifiers alone
do not select a calculation.

**Filename arguments.** TraceHBonds, FreeVolume, MolAssign and PairDist
report a missing filename when the next argument is a recognized option.
For example, use `--json results.json --analyze-pockets` to include pockets
in one FreeVolume file. Omitting `results.json` would leave `--json`
without a filename.

Quote paths with spaces, such as `--json "my results.json.gz"`. For a
literal filename that looks like an option, use `--json ./--analyze-pockets`
or `--json=--analyze-pockets`. Quoting alone leaves the same argument
for the parser. This check also covers TraceHBonds output prefixes and
suffixes. Use `--outsuffix=--list` for a literal `--list` suffix.

TraceHBonds uses the nearest periodic images of both donor and acceptor
relative to the hydrogen in an orthorhombic cell. The H–A distance must
be strictly below `-r` and the D–H–A angle strictly above `-a` in degrees.
This applies to every hydrogen-bond mode, even without `--angles`.
For comparisons with results from before [R14](TESTING.md#r14-periodic-hydrogen-bond-angles),
use the historical combined tool to retain raw-coordinate angles. Use the same angle
convention throughout a comparison of bond counts, chains or lifetimes.

**Select frames** in TraceHBonds, FreeVolume and PairDist with `--frames`.
Omit the option or pass `--frames all` for the entire trajectory. Positions
start at 1 in file order, independent of the LAMMPS timestep. For example,
`--frames 2,5-12:3` selects 2, 5, 8 and 11. Ranges include the upper bound
when the stride reaches it. Overlapping terms count once.

TraceHBonds requires a contiguous selection for `--lifetime` and `--all`.
Use `--frames 100-500` to start lifetime analysis at frame 100. Gaps can
hide bond breaks. Other analyses allow gaps. Output filenames and neighbor
headings retain source numbers. The bond list remains zero-based, so
`--frames 2,5` gives list labels 1 and 4.

Readers validate skipped frames through EOF. An unavailable frame causes
failure and earlier FreeVolume results may be partial.

**Compressed inputs.** All four tools recognize plain text, gzip, bzip2,
XZ and Zstd by file contents for LAMMPS data, molecule ranges and dumps.
For example, pass `--trajectory dump.lammpstrj.zst`. The same detection
applies to CAR/ARC and MDF. Keep the matching filenames, for example
`molecule.arc.zst` and `molecule.mdf.zst`. Each codec requires build
support. Keep the FreeVolume atom radii file in plain text.

For a Discover ARC file and matching MDF file, use

```bash
TraceHBonds --input molecule.arc -p HBonds -s .dat -H h1o -A o2h -r 2.5 -a 90.0 --verbose --all
```

or this when using _LAMMPS_ trajectory files:

```bash
TraceHBonds --input molecule.data --trajectory molecule.lammpstrj --molecules-from-file molecule.dat -p HBonds -s .dat -H h1o -A o2h -r 2.5 -a 90.0 --verbose --all
```

**Recheck older LAMMPS hydrogen-bond results.** Before [R15](TESTING.md#r15-lammps-snapshot-indexing),
runs without `--sizehist`, `--neighborhist` or `--all` could assign coordinates
to the wrong atoms or abort, even with sorted one-based IDs. Rerun those
analyses with a corrected build. TraceHBonds now matches
coordinates by atom ID regardless of dump order.

**Check input status.** TraceHBonds and FreeVolume exit 1 on topology
or trajectory failure. TraceHBonds exits 0 for a valid run with zero bonds and no stale output,
prints `No hydrogen bonds found.` and writes no bond list. TraceHBonds
writes no partial bond tables on reader failure. Check stderr and
the expected frame count. A list can omit frames with no bonds.

Trajectory errors retain the frame number and line within that frame.
Use the final file line to locate the problem in the decompressed text.
For example, a malformed second frame might produce this message.

```text
Error reading run.dump, frame 2, frame line 2: expected ITEM: TIMESTEP and an integer (file line 14)
```

Lines start at 1. Premature EOF points to the first missing line. An
open failure names the file without assigning a line.

The [trajectory readers](TESTING.md#r17-reader-errors) require at least
one complete frame. For LAMMPS, supply TIMESTEP, NUMBER OF ATOMS, BOX
BOUNDS and ATOMS in order for every frame. Each topology ID must appear
exactly once. A malformed later frame can leave free-volume results for
earlier frames on disk or stdout. FreeVolume returns failure and warns
that those results are partial.

## PairDist

PairDist averages R(r), g(r) and G(r) over selected frames of a fully
periodic orthorhombic LAMMPS dump. A [periodic grid](docs/PairDist.md#periodic-pair-search)
limits the search to nearby cells. Large cutoffs can still require all pairs.

Use a data file with `Atoms # full`. Each dump frame must specify
`ITEM: BOX BOUNDS pp pp pp` and list every topology atom exactly once,
even when selecting frames or filtering types. Start the atom columns
with `id mol x y z` or `id mol xs ys zs`. The chosen molecule source
determines membership throughout the run. PairDist ignores dump `mol` values.

PairDist follows the [direct-space definitions](https://debyer.readthedocs.io/en/latest/#direct-space-patterns)
documented by Marcin Wojdyr for [Debyer](https://github.com/wojdyr/debyer).
We used Debyer 0.3 as a separate reference program to validate the total
curves. PairDist builds and runs without Debyer.

```bash
PairDist -i system.data -t run.dump --molecules-from-bonds --frames 1 \
  --bin-width 0.1 --rmax 10 > frame1.dat
```

For example, change `--frames 1` to `--frames 1-101:10` to average 11
frames. PairDist [normalizes each frame](docs/PairDist.md#frame-averaging)
using its own volume and gives every selected frame equal weight.
Add `--per-frame` to write one table per selected frame instead.
PairDist [processes frames concurrently](docs/PairDist.md#concurrent-frames)
while reading the trajectory. Tables and sums follow file order. On Linux,
prefix the command with `SLURM_CPUS_PER_TASK=4` to request four workers.
Each worker can hold a private histogram, so lower the count to save memory.

Each row gives the bin center followed by three sets of R(r), g(r) and G(r)
for all pairs, pairs within molecules and pairs between molecules. The
[molecular components](docs/PairDist.md#molecular-components) sum to the
total for each function. Membership comes from the chosen topology source.

Use the optional [PairDist plotter](docs/PairDist.md#plotting-distributions)
to view intra and inter curves for one run or compare up to three runs.

To omit type 2, add `--exclude-types 2`. To keep just types 1 and 3,
use `--include-types 1,3`. Choose one [filter](docs/PairDist.md#atom-type-selection)
or omit both for all atoms. Molecules come from the complete topology.
The retained atom count determines the density and normalization.

Add `--type-partials` to append [type-pair tables](docs/PairDist.md#atom-type-partials)
to the mean or each frame. For types 1 and 2, the tables cover 1–1, 1–2
and 2–2. Sum each distribution column across these tables to recover the
corresponding total for the selected atoms. Types come from the data file.

For directed count H, atom count N, width w, shell volume S and frame
density ρ = N/V, the total curves are R = H/(Nw), g = H/(NρS) and
G = 4πrρ(g − 1) at midpoint r. The [Debyer comparison](docs/PairDist.md#comparing-with-debyer)
on PIB and BigTest matched after accounting for Debyer's midpoint
approximation. See [validation results](TESTING.md#pd10-independent-pairdist-validation)
for tolerances and a near-edge precision example.

Use coordinate units for both lengths. The exclusive cutoff must be at
most half the shortest selected box side. Omit both length options for a
selection-only check. Discard partial output on failure.

Omit `--frames` to select all frames. Use one-based frame numbers
independent of the dump timesteps. See the [selection rules](docs/PairDist.md#frame-selection)
and [supported dump columns](docs/PairDist.md#streaming-input).

## MolAssign

Export a fixed molecule map directly from a LAMMPS full-style data file.
Use exactly one [molecule source](#molecule). These examples write
separate files so you can compare the assignments.

```bash
MolAssign -i system.data --molecules-from-bonds --output-map bonds.map
MolAssign -i system.data --molecules-from-ids --output-map ids.map
MolAssign -i system.data -m ranges.txt --output-map ranges.map
```

Use a new path for each output. MolAssign checks all destinations before
rewriting and creates each file exclusively. If a later write fails, stderr
identifies earlier outputs from the failed run. Discard the set before retrying.

Map export alone requires no trajectory
or analysis workers. Each original atom ID appears once in the map, in ascending
numeric order. For example, a file with two molecules might contain

```text
# AtomID MoleculeID
11 1
29 1
51 2
```

For pair distribution (PDF) or pair correlation (PCF) analysis, load the
map once into your analysis program, keyed by atom ID. Look up both IDs
for each pair in the original trajectory. Equal molecule IDs identify
intramolecular pairs and different IDs identify intermolecular pairs.
This works with shuffled dump rows and avoids copying the trajectory.
Use a map from the same topology with unchanged atom IDs and connectivity.

### Rewrite a LAMMPS data file

Use `--output-data FILE` alone or with `--output-map FILE`. To assign
molecules from bonds and check the saved IDs, run

```bash
MolAssign -i system.data --molecules-from-bonds --output-data assigned.data --output-map assigned.map
MolAssign -i assigned.data --molecules-from-ids --output-map check.map
cmp assigned.map check.map
```

Without a selection, MolAssign reads the input twice and writes an
uncompressed copy. Only the second field of each `Atoms # full` row changes.
Spacing, line endings, comments, coordinates and other sections are preserved.
Use positive molecule IDs in range files for rewrites. A literal zero is
valid for map export alone, but a data reader assigns each zero-ID atom
its own molecule. If either output fails, check stderr before using any files.

### Rewrite a LAMMPS trajectory

Use `-t` (or `--trajectory`) with `--output-trajectory`. To assign IDs from
bonds and apply the same map to both files, run

```bash
MolAssign -i system.data --molecules-from-bonds -t original.dump \
  --output-trajectory assigned.dump --output-data assigned.data --output-map assigned.map
```

Omit `--output-data` and `--output-map` for a dump alone. Supply a text
dump with TIMESTEP, NUMBER OF ATOMS, BOX BOUNDS and ATOMS in each frame.
Each frame must list every topology atom exactly once. Include one `id`
and one `mol` column in any order. MolAssign reads the column names for
each frame and replaces only the `mol` values using the original atom IDs.
It preserves atom order, precision, whitespace, extra fields and headers.

The output is uncompressed, including when the input is compressed.
MolAssign writes the requested trajectory, data file and map in that
order. A failure can leave partial output. Check the exit status before
using the files and choose fresh paths for a retry.

### Extract molecules from a trajectory

Use `--select-molecule` once with a single ID (`7`), a list (`2,7`),
an inclusive range (`5-8`) or a combination. For example, to extract
molecules 2, 5, 6, 7 and 8 from a bond-based assignment, run

```bash
MolAssign -i system.data --molecules-from-bonds -t original.dump \
  --select-molecule 2,5-8 --output-trajectory subset.dump --output-map subset.map
```

Selection uses the IDs assigned by the chosen [molecule source](#molecule).
To inspect available IDs, export the full map first. Every requested ID
must exist, including each ID in a range. Use commas without spaces.
Overlapping selections include each atom once.

Each input frame must still contain the entire topology. MolAssign updates
the output atom count and keeps the original atom IDs and row order.
The optional map contains only retained atoms. Pair a filtered trajectory
with a matching data file in the analysis tools.

### Extract molecules from a data file

To produce a matching data file, trajectory and map in one run, use

```bash
MolAssign -i system.data --molecules-from-bonds --select-molecule 2,5-8 \
  --output-data selected.data -t original.dump --output-trajectory selected.dump \
  --output-map selected.map
```

For a data file alone, omit `-t`, `--output-trajectory` and `--output-map`.
Keep the input unchanged throughout all three reads. MolAssign assigns
molecules, checks references and counts, then streams the selected data.
It accepts numeric full-style atom and interaction records. Atom IDs,
interaction IDs, types, masses, coefficients and box dimensions are preserved.
Velocities follow their atoms. A bond, angle, dihedral or improper survives
only if **all** its atoms survive. MolAssign updates the counts and omits
empty interaction sections. It rejects unknown sections before writing.

Selecting by ranges or data IDs can cut bonds across molecule boundaries.
Use `--molecules-from-bonds` to retain whole connected components. To reuse
the assigned numbers when reading the subset, use `--molecules-from-ids`.
Computing components again can renumber them.

Data, range and dump inputs may be plain text, gzip, bzip2, XZ or Zstd.
For a trajectory error, use the reported frame and file line to check
the original dump, including rows outside your selection. A compressed
stream error can also indicate a truncated file.

In the [local PIB timing check](TESTING.md#ma06-molassign-regression-and-timing),
rewriting 501 uncompressed frames took 1.64 seconds for all atoms and
1.22 seconds for molecules `1,3-5` assigned by bonds. Storage speed and
decompression can change these times considerably.

## Free volume

Run from an empty output directory with absolute input paths. Use a LAMMPS
full-style data file, a [molecule source](#molecule) and a trajectory beginning its
atom columns with `id mol x y z` or `id mol xs ys zs`.

```bash
FreeVolume -i /path/to/PIB.data -m /path/to/molecules.txt -t /path/to/trajectory.lammpstrj \
    --atom-radii /path/to/PIB.radii
```

By default FreeVolume reports each frame's fractional free volume (FFV),
hit count and draw count on stdout. It discards the sampled coordinates.
Add `--analyze-pockets` to retain accessible sites, group them into
pockets and estimate pocket volumes. By default this writes a file per frame.

**Reading the frame report.** The whole-cell FFV percentage is 100 times
the accessible probe hits divided by the number of draws. JSON stores the
same estimate as a fraction. With `--analyze-pockets`, the integrated
pocket volume fraction is the sum of estimated pocket volumes divided by
cell volume. For example, 30 Å³ of pockets in an 8,000 Å³ cell gives
0.00375 (0.375%). These estimates can differ, especially with sparse
sampling. The console uses `A^3` for cubic angstroms.

FreeVolume prints each frame's summary together once its calculation
finishes. Frames can finish out of order. Match warnings on stderr to
the original frame number and, where given, the group ID. Scripts using
the old `ffv in` line should read `Integrated pocket volume fraction`.

**Single trajectory file** — Use `--json FILE` to write one array of
whole-cell estimates. Add `--analyze-pockets` to include pocket data in
the same file and suppress per-frame files. Both forms retain stdout.

```bash
FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz \
  --atom-radii examples/PIB.radii --json cells.json
FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz \
  --atom-radii examples/PIB.radii --frames 2,5-12:3 --analyze-pockets --json pockets.json.gz
```

**Compression** — A final `.gz`, `.bz2`, `.xz` or `.zst` selects gzip,
bzip2, XZ or Zstd. Use `.json.gz` for general use. For faster compression,
try `--json pockets.json.zst`. On the [two-frame PIB test](TESTING.md#fv19-zstd-json-output)
Zstd reduced pocket output by 73% with elapsed time close to plain JSON.
For cells alone, plain `.json` is usually small.
Other suffixes retain plain output. A requested codec that was unavailable
at build time produces an error. Compression applies only to `--json FILE`.

Each object includes the one-based source `frame`, `PBC`, `probe`,
`fractional free volume`, `cell stopping`, `cell status` and `sampling`
with `samples`, `hits` and `converged`. Lengths are in angstroms.
Pocket runs add `pocket resolution` and the usual `freevolume` array.
Use the `frame` field when joining results. Workers can finish in any order.

Choose a new filename or see [reusing output paths](#reusing-output-paths). FreeVolume publishes the file only after reading the
entire trajectory, finishing any compression and closing the file successfully. If the run fails,
check stderr and treat stdout as potentially partial.

**FreeVolume requires an explicit `--atom-radii FILE` for every calculation.**
Use two whitespace-separated columns per row. The first column is the
positive integer LAMMPS atom **type** ID from the Atoms section. The second
is its finite positive radius in angstroms. For example, a dataset using
only types 1 and 17 could use

```text
1 1.02975
17 1.4908
```

Blank lines and unused types are allowed. Omit headers, comments and units.
Each ID must occur only once. Malformed files fail before worker startup.
After reading the topology, FreeVolume lists all missing IDs together
and exits with an error before reading trajectory frames or writing JSON.
There is no default file or fallback radius.

FreeVolume accepts `--molecules-from-ids` or `--molecules-from-bonds` in place
of `-m FILE`. It supports
`--input`, `--molecules-from-file` and `--trajectory`, plus `--verbose`, `--brief`
and an optional `--freevolume`. It rejects hydrogen-bond options, including
output prefixes and suffixes.

Use `--probe-radius R` to set a finite positive radius in angstroms, for
example `--probe-radius 0.5`. The default is 0.75 Å. The same radius
determines atom exclusion, site grouping and group volumes. Each JSON file
records it in `probe.size`. FreeVolume warns about radii below 0.1 Å or
above 3.0 Å and still runs.

Use `--max-samples N` to limit Monte Carlo draws. The default is 10,000,000.
Supply a decimal integer from 1 through 2,147,483,647 on Linux. The limit
applies independently to each frame's free-site search and each group
integration (three or more sites). It does not bound grouping time or memory.
For example, to try a short run in a fresh output directory, use

```bash
FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz \
    --atom-radii PIB.radii --probe-radius 0.5 --max-samples 50000
```

Choose the whole-cell stopping rule with `--cell-stopping`:

- `legacy` (default) stops when the relative change from the previous
  positive FFV estimate is below 0.001% at a 10,000-draw checkpoint.
- `confidence` checks every 10,000 draws for 2% relative error in FFV.
  Under independent uniform sampling, the risk of declaring convergence
  outside that target is at most 5% across all checks for that frame.
  Zero hits cannot establish relative precision. Capped results have no
  such guarantee.

Both modes honor `--max-samples`. With `--analyze-pockets`, the cell rule
determines which sampled sites reach grouping. [FFV precision alone cannot
establish pocket connectivity](TESTING.md#r12-sampling-density-and-connectivity).
The cell rule leaves pocket integration unchanged.

The per-frame report names the rule and labels FFV `converged` when
that rule succeeds, including on the last full batch. `capped` means
the draw budget ran out first. Legacy convergence measures agreement
between estimates and carries no confidence guarantee.

With `--analyze-pockets`, JSON records `cell stopping` (the rule),
`cell status` and `pocket resolution`. Resolution is `unverified` even
when the cell and all group estimates converge. [PIB trials](TESTING.md#fv08-pocket-sampling)
still found new groups and mergers as sampling increased. FreeVolume
therefore imposes no extra draw minimum for pockets. A group cap applies
only to that group's volume estimate.

For each integrated group, FreeVolume checks uncertainty every 10,000
draws. It targets 2% relative error in the group's volume. Assuming
independent uniform draws, the probability of declaring convergence
outside that target is at most 5% across all checks for that group.
This [accuracy target](TESTING.md#r10-integration-stopping) excludes
capped estimates, the frame's free-site search and totals across groups.
Groups occupying little of their integration box may require many draws.

If an estimate reaches the limit before convergence, FreeVolume warns on
stderr and reports the estimate. In JSON the affected frame or group has a `sampling`
object with `samples`, `hits` and `converged: false`. Check both levels even
on exit status zero. Zero hits means no sites were observed in those draws.
It does not prove that no sites exist. Increase the limit for a longer search.
Only FreeVolume accepts these options.

**Migrating scripts** — Replace `TraceHBonds --freevolume` with `FreeVolume`
and keep the three input options. Add `--atom-radii FILE` to both migrated
and existing FreeVolume commands. Scripts that use pocket volumes or per-frame JSON
now require `--analyze-pockets`. The [PIB example](examples/PIB.radii)
reproduces the original 1.02975 Å for type 1 and 1.4908 Å for types 2–5.
Verify that these values suit your data. The probe radius is independent.

With `--analyze-pockets` alone FreeVolume writes one JSON file
per selected frame, such as `fv-FreeVolume1.json`, containing cell dimensions,
probe size, fractional free volume and grouped sample locations and volumes.
For groups of three or more sites, FreeVolume places overlapping spheres
across periodic boundaries before estimating their combined volume.
This [correction](TESTING.md#r09-periodic-placement) can change group
estimates and convergence status for the same sampled sites.
Repeated runs vary. Use a fresh directory to compare the JSON files.
CAR/ARC input does not dispatch free-volume jobs.

### Known limitations

FreeVolume bounds sampling and writes all group volumes with six significant
digits. See the [sampling checks](TESTING.md#freevolume-sampling-limits).

Check both exit status and output files. In [repeated tests](TESTING.md#m10-final-validation),
three free-volume runs crashed with only the first frame saved, including
one run on the original executable. Monte Carlo group volumes can exceed
the reported maximum. Retain logs and check every expected frame.

Hydrogen-bond workers can finish out of order. Keep list rows paired with
their corresponding lengths and angles. A four-worker legacy run missed
one frame-zero bond. For reproducibility checks, compare with
`SLURM_CPUS_PER_TASK=1` on Linux. Recompute lifetime tables made before R03
if a later frame had more bonds than frame zero.

## Command-line options

The output naming, cutoff and force-field requirements below apply to
hydrogen-bond analysis. Free volume uses fixed filenames and skips matching.
Long options start with `--` and short options with a single `-`. For
options with both a long and short form, either one may be used on the
command line.

TraceHBonds requires a nonempty output prefix (`-p`) and suffix (`-s`).
For example, `-p hb -s .dat --list` writes `hb-list.dat` when bonds are
found. A valid zero-bond run writes no list and exits successfully unless
[stale output](#reusing-output-paths) is present.

TraceHBonds requires both cutoffs. Use finite numbers with a decimal point
for fractional values. The H–A distance must be strictly below the positive
`-r` cutoff in angstroms. The D–H–A angle must strictly exceed the `-a`
cutoff in degrees, so choose `0 <= angle < 180`. TraceHBonds exits with
status 1 before starting workers for missing or invalid cutoffs or extra
positional arguments. Write `--frames 2,5` to select two positions.

|Long form                                                   | Short form |Option Type    | Required? | Description |
|:-----------------------------------------------------------|:----------:|:--------------|:---------:|:------------|
|input                          <a name="input-t"></a>       |   i        | string        | yes       | The _Discover_ archive file including its extension, or the _LAMMPS_ data file with the extension. |
|[trajectory](#trajectory)      <a name="trajectory-t"></a>  |   t        | string        | no        | The trajectory file generated from _LAMMPS_, required when load _LAMMPS_ data. |
|[molecules-from-file](#molecule)          <a name="molecule-t"></a>    |   m        | string        | no        | Read LAMMPS molecule assignments from atom ID ranges. |
|[molecules-from-ids](#molecule) | | flag | no | Use the molecule IDs in the LAMMPS data file. |
|[molecules-from-bonds](#molecule) | | flag | no | Identify molecules from data file bonds. |
|outprefix                                                   |   p        | string        | yes       | All output will have this string as a prefix to the filenames. For example, to save data as `HBonds1.dat`, use `-p HBonds` as the prefix|
|outsuffix                                                   |   s        | string        | yes       | All output will have this string as a suffix to the filenames. For example, to save data as 'HBonds1.dat', use `-s .dat` as the suffix|
|rcutoff                                                     |   r        | real number   | yes       | Set the cutoff length, in angstroms, for the determination of a hydrogen bond (e.g. `-r 2.5`). |
|anglecutoff                                                 |   a        | real number   | yes       | Set the cutoff angle, in degrees, for the determination of a hydrogen bond (e.g. `-a 90.0`).|
|hydrogen                       <a name="hydrogen-t"></a>    |   H        | string        | yes       | Set the force field of donor hydrogens for hydrogen bonding (e.g. `-H h1o`). More than one force field may be used by specifying this option multiple times.  **NOTE** the short option is a capital 'H.'|
|acceptor                       <a name="acceptor-t"></a>    |   A        | string        | yes       | Set the force field of acceptor atoms for hydrogen bonding. More than one force field may be used by specifying this option multiple times (e.g. `-A o2h -A o1=`). **NOTE** the short option is a capital 'A.'|
|bins                                                        |   b        | integer       | no        | Minimum number of bins to show in histograms (e.g. `-b 20`).|
|[povray](#povray)              <a name="povray-t"></a>      |            |               | no        | Unsupported legacy POV-Ray export for [--sizehist](#sizehist-t) only.|
|[json](#blender)               <a name="json-t"></a>        |            |               | no        | Output in json format, relevant for [--sizehist](#sizehist-t) only. Useful for processing with python, and blender scripts in the blender/ directory|
|jsonall                                                     |            |               | no        | Saves the chemical structure for all frames in json format. Useful for processing with python, and blender scripts in the blender/ directory.|
|incell                                                      |            |               | no        | Apply PBC to all hydrogen bond chains (each chain will start inside the PBC cell). Relevant for [--sizehist](#sizehist-t) only.|
|verbose                                                     |            |               | no        | Show verbose messages while running. |
|brief                                                       |            |               | no        | Show brief messages while running. |
|[lifetime](#lifetime)          <a name="lifetime-t"></a>    |            |               | no        | Calculate hydrogen bond lifetime correlations. |
|[lengths](#lengths)            <a name="lengths-t"></a>     |            |               | no        | Save length of all hydrogen bonds.|
|[angles](#angles)              <a name="angles-t"></a>      |            |               | no        | Save angle of all hydrogen bonds. |
|[list](#list)                  <a name="list-t"></a>        |            |               | no        | Save list of all hydrogen bonds. |
|[sizehist](#sizehist)          <a name="sizehist-t"></a>    |            |               | no        | Save hydrogen bond strings and histograms. |
|[neighborhist](#neighborhist)  <a name="neighborhist-t"></a>|            |               | no        | Save neighbor length lists. |
|all                                                         |            |               | no        | Run all six hydrogen-bond calculations. |
|help                                                        |   h        |               | no        | This help screen |

# Input

The standard _CAR/MDF_ and _LAMMPS_ trajectory files are recognized. If
compiled with support for _LZMA_, _GZIP_, and/or _BZIP2_, compressed files
may be read and written.

## Discover

The standard _CAR/MDF_ files are read.

## LAMMPS

### Data file (--input)

The [--input](#input-t) option, when loading a _LAMMPS_ file, defines the name
of the data file. The masses section of the data file must have a comment,
it will be used as the forefield type used for atom selection with the
[--hydrogen](#hydrogen-t) and [--acceptor](#acceptor-t) flags.

And example masses section of a _LAMMPS_ data file:

~~~~~~~~~~~~~
Masses

   1  15.999400 # o
   2  12.011150 # c2
   3  12.011150 # c
   4   1.007970 # h
   5  12.011150 # cPrime
   6  12.011150 # c3
   7  15.999400 # oPrime
   8  15.999400 # oh
   9   1.007970 # ho
~~~~~~~~~~~~~

### <a name="trajectory"></a>Trajectory (--trajectory)

The [--trajectory](#trajectory-t) option defines the name of a _LAMMPS_
trajectory file. The trajectory file must be saved by a dump custom or
custom/gz command with atom attributes starting with 'id mol x y z', any
other atom attribute may follow.

### <a name="molecule"></a>LAMMPS molecule assignment

For LAMMPS input, choose exactly one source in TraceHBonds, FreeVolume, MolAssign or PairDist.
Membership stays fixed across frames. For trajectory analysis the dump needs its
`mol` column, but its values do not affect membership.

- Use `--molecules-from-ids` when the second field of each `Atoms # full`
  row is a molecule ID. Equal positive IDs group atoms even when rows are
  interleaved. IDs must be unsigned decimal integers through 4294967295.
  Each zero gives that atom a separate molecule. In ascending atom ID
  order, those atoms receive the lowest unused positive IDs. For example,
  if IDs 1 and 3 occur, the first two zero-ID atoms receive 2 and 4.
- Use `--molecules-from-file FILE` (`-m FILE`) when the column contains residue IDs,
  as in some `msi2lmp` files. Each row specifies a molecule ID and an
  inclusive atom ID range. Cover every atom exactly once. Repeat a molecule
  ID on separate rows to join noncontiguous ranges.
- Use `--molecules-from-bonds` to group atoms connected by any path of
  bonds in the data file. Crosslinks join components. Each isolated atom
  forms a separate molecule. If there are no bonds, the program warns
  and assigns one molecule per atom. Numbering starts at 1 in order of
  each component's smallest atom ID, regardless of row order. This option
  ignores molecule IDs and calculated hydrogen bonds. It cannot track
  changing connectivity during a trajectory.

After successful assignment, each tool prints the number of distinct
molecules to stderr once, for example `Molecules: 42`. This includes all
molecules before atom, molecule or frame selection, even without `--verbose`.
CAR/ARC uses MDF and does not print this LAMMPS summary.

Existing scripts can still use `--molecules FILE` or `-m FILE` for ranges
and `--use-molecule-ids` for data IDs. Spell out `--molecules-from-bonds`
if you previously shortened it to a prefix shared by all three options,
such as `--molecules-from-`. These abbreviations are now ambiguous.

**Migrating from 3.0.0.** Existing files with a unique ID per molecule
and complete, nonoverlapping ranges need no edits. The older spelling
`--molecule FILE` still works in TraceHBonds and FreeVolume. Prefer
`--molecules-from-file FILE` or `-m FILE` in new scripts.

Check repeated IDs before comparing `--sizehist` results. TraceHBonds
3.0.0 counted a molecule switch between separate rows even when their
IDs matched. TraceHBonds now treats those rows as one molecule. Give
distinct molecules distinct IDs to keep switches between them.
Correct reversed ranges, overlaps and missing assignments before running.
The historical combined tool retains row-based grouping and can crash if an atom
used in a hydrogen-bond report has no assignment.

The following range file defines four molecules.

~~~~~~~~~~~~~
# Molecule FirstAtom LastAtom
     1      1    248
     2    249    496
     3    497    744
     4    745    992
~~~~~~~~~~~~~

# Output

Depending upon the command line options, many data files may be generated.
The description of all calculations are listed below

  - [Hydrogen bond strings (--sizehist)](#sizehist)
    - [List of Files Created](#sizehist-files)
  - [Neighbor distance in chains (--neighborhist)](#neighborhist)
    - [List of Files Created](#neighborhist-files)
  - [Hydrogen bond lengths (--length)](#lengths)
    - [List of Files Created](#lengths-files)
  - [Hydrogen bond angles (--angles)](#angles)
    - [List of Files Created](#angles-files)
  - [Hydrogen bond list (--list)](#list)
    - [List of Files Created](#list-files)
  - [Hydrogen bond lifetime correlations (--lifetime)](#lifetime)
    - [List of Files Created](#lifetime-files)

## <a name="sizehist"></a>Hydrogen bond strings (--sizehist)

The [--sizehist](#sizehist-t) option calculates hydrogen bonds, traces the
hydrogen bonds into connected strings, and tabulates the sizes.

### <a name="sizehist-files"></a>Files Created

 - \<prefix\>#\<suffix\>

Where _#_ indicates the frame of the trajectory. For a trajectory containing
100 frames, 100 files will be generated.

### Description of files

The files generated from the [--sizehist](#sizehist-t) option consist of two
parts: the [individual chains](#individual-chains) and their atoms, and
[histograms of chain sizes](#chain-histograms).

#### Individual Chains

As an example, a few lines from a data file follows, showing 3 chains.  The
output will look a little different if either the [--povray](#povray-t), or
[--json](#json-t) options are used.

~~~~~~~~~~~~~
# Current Element : 589
# Atoms in Chain : 3
# Molecules : 2
# Unique forcefields : 3
# Times chain switched between Molecules (switching) : 1
# Periodic boundary conditions applied.
  21.6276   27.0261   44.9056 [O]  Molecule  O87  o2h
  21.3585   27.9405   44.8265 [H]  Molecule  H592  h1o
  20.1321   29.5776   43.8281 [O]  Molecule2  O1493  o1=
# Chain end-to-end distance: 3.147660


# Current Element : 590
# Atoms in Chain : 9
# Molecules : 2
# Unique forcefields : 3
# Times chain switched between Molecules (switching) : 1
# Periodic boundary conditions applied.
  24.6835   23.4992   41.1162 [O]  Molecule  O95  o2h
  24.2312   22.9546   41.6786 [H]  Molecule  H601  h1o
  23.0622   23.9573   43.4825 [O]  Molecule  O88  o2h
  22.4585   23.9183   44.2600 [H]  Molecule  H593  h1o
  21.5617   24.1262   45.5633 [O]  Molecule9  O8207  o2h
  21.6362   24.7840   46.3132 [H]  Molecule9  H8711  h1o
  22.6499   25.4540   47.5703 [O]  Molecule9  O8208  o2h
  23.5335   25.7281   47.6493 [H]  Molecule9  H8712  h1o
  25.0893   24.1132   46.6706 [O]  Molecule9  O8209  o1=
# Chain end-to-end distance: 5.602967


# Current Element : 591
# Atoms in Chain : 5
# Molecules : 2
# Unique forcefields : 2
# Times chain switched between Molecules (switching) : 1
# Periodic boundary conditions applied.
  28.8885   22.9984   40.5006 [O]  Molecule  O96  o2h
  29.6141   22.3548   40.3725 [H]  Molecule  H602  h1o
  30.7792   21.1779   38.8075 [O]  Molecule6  O5419  o2h
  31.6526   21.1038   39.2359 [H]  Molecule6  H5925  h1o
  33.3777   21.2051   38.4486 [O]  Molecule6  O5420  o2h
# Chain end-to-end distance: 5.251614
~~~~~~~~~~~~~

#### Chain Histograms

This histogram shows how many chains of a specific length there are in this
frame. It also shows how many chains form closed loops (begin and end at the
same hydrogen bond). This particular data had no closed loops.

```
# Atoms/HBonds |Count| (For all Chains, including Closed Loops)
#    3 /   1   |  175|**************************************************************
#    5 /   2   |   72|**************************
#    7 /   3   |   19|*******
#    9 /   4   |   16|******
#   11 /   5   |    7|**
#   13 /   6   |    1|
#   15 /   7   |    1|
#   17 /   8   |    1|
#
# Atoms/HBonds |Count| (For Closed Loops)
#
```

The next series of histograms show how many times a hydrogen bond chain
switches to another molecule, for each chain length. Switching of 0 means
the chain was on a single molecule. Switching of 1 means it started on a
molecule and ended on another. The switching number does not indicate how
many molecules a chain is composed of, since it may switch back and forth
between two molecules multiple times.

```
# Switching |Count| (For Chain length of 3)
#    0      |  107|**************************************************************
#    1      |   68|***************************************
#
# Switching |Count| (For Chain length of 5)
#    0      |   18|************************
#    1      |   46|**************************************************************
#    2      |    8|***********
#
# Switching |Count| (For Chain length of 7)
#    0      |    8|**************************************************************
#    1      |    6|***********************************************
#    2      |    5|***************************************
```

The following histograms shows how many molecules a chain is composed of,
for each chain length.

```
# Molecules |Count| (For Chain length of 3)
#    1      |  107|**************************************************************
#    2      |   68|***************************************
#
# Molecules |Count| (For Chain length of 5)
#    1      |   18|**********************
#    2      |   50|**************************************************************
#    3      |    4|*****
#
# Molecules |Count| (For Chain length of 7)
#    1      |    8|**************************************************************
#    2      |    8|**************************************************************
#    3      |    3|***********************
```

### Generating Images

#### <a name="blender"></a>Using Blender

Both Blender importers require Blender 5.0 or newer. The regression suite
runs on 5.3.1. Point previews also require `PointCloud.resize`. For the
historical scripts, see the `blender/` directory at commit `0b117a3`.

Preview a frame from
[--sizehist](#sizehist-t) [--json](#json-t) in a new TraceHBonds scene.
Each path is an editable mesh in `HBonds → Chains → Length###` or
`HBonds → Loops → Length###`. Both branches list lengths in ascending
numeric order. Length counts all input atom records,
including a loop's repeated endpoint. Blender may append a numeric suffix
such as `.001` to duplicate collection names. Object properties
`source_index` (one-based path position) and `atom_count` preserve the
source numbering across collections.

Coordinates are divided by `--scale` (default 5). The tube
`--radius` is in Blender units (default 0.1). Use Home in the 3D viewport
to frame all meshes.

Each tube passes through the supplied coordinates with smooth shading
and shares a ring at consecutive coincident points. Open chains have
hemispherical caps. Loops join the last ring directly to the first.
A chain needs two distinct points and a loop needs three. Exact reversals
are unsupported. Tight bends or large radii can cause self-intersections.

TraceHBonds JSON lacks a closure flag. The importer infers a loop when
the first and last locations match exactly and the atom labels and IDs
agree where supplied. Indistinguishable atoms can give false matches.
Periodic images with different coordinates stay open to avoid drawing
a segment across the box.

In Blender's graphical interface the View Layer Outliner starts with the
imported collections collapsed. Expand `HBonds` to inspect the paths.
`PBC` shows the scaled orthorhombic box when supplied. `Presentation`
contains the camera, lights and rotation control. Press Numpad 0 for
the camera view, Space to play the orbit or F12 to render a transparent
still. The camera and lights turn together around the cell center.
Without a cell the camera orbits the origin.

Use `--numframes` to set the length of one revolution (default 120).
`--white` sets the neutral index in the blue–white–red palette by
hydrogen-bond count (default 3, or seven atom records). Shorter datasets
use the blue-to-white part of the palette. Chains and loops of the same
length share a material. Earlier Blender versions
still use the legacy script, which clears scene objects and materials.
The original render below is the visual reference.

![Figure 1: Hydrogen bond strings, colored by chain length. Rendered with Blender](/images/HydrogenBondStringsB.png?raw=true "Hydrogen Bond strings (Bender)")

From the repository root, try the included example with three open
chains and one loop. Each animation frame shows the same molecular
snapshot from a different angle.

```bash
blender -P blender/hbchain.py -- -f tests/blender_chains.json
```

For a headless preview, run `bash tests/blender.sh`. It prints the
directory containing two PNGs and the [regression logs](TESTING.md#bl06-blender-workflow).

To export your own snapshot, use a matching ARC/MDF pair and a fresh
output prefix. This example uses the atom types from D4out-NPT331.
Adjust the executable path, donor hydrogen and acceptor for your system.

```bash
mkdir -p output
build/release/src/TraceHBonds --input molecule.arc --frames 1 \
  -H h1o -A o2h -r 2.5 -a 90.0 --sizehist --json --jsonall -p output/HBonds -s .json
```

Open the chain file with the importer's `-f` option after `--`.

```bash
blender -P blender/hbchain.py -- -f output/HBonds1.json
```

For an optional ball-and-stick overlay, include `--jsonall` in the
TraceHBonds run. Pass the matching frame's structure to `--chemfile`
(or `-c`). Use the same coordinate origin for both files. In particular,
`--incell` can shift chains independently of the structure.

```bash
blender -P blender/hbchain.py -- -f output/HBonds1.json -c output/HBonds-Structure1.json
```

Expand `Structure` to toggle individual molecules. Atoms keep their
exported positions and share sphere meshes by element. Single, double
and triple bonds use shared cylinders. A bond crossing the periodic
boundary appears as a half bond at each endpoint. Chains can occupy
another periodic image of the same atom. Hide `Structure` for a clear
view of the chains. Both files must use compatible orthorhombic cells.

For help with the Blender script, try

```bash
blender -P blender/hbchain.py -- --help
```

#### Try the FreeVolume example

From the repository root, open the [six-probe example](examples/blender_pockets.json)
in Blender 5.3.1. Run each command separately.

```bash
blender -P blender/freevolume.py -- -f examples/blender_pockets.json --color-by volume --white 0.883573
blender -P blender/freevolume.py -- -f examples/blender_pockets.json --surface --placement unwrap --color-by id
```

In the first view, the white pair lies on opposite sides of the cell.
In the second, expand `FreeVolume → Groups` and select `Group002`.
Its two overlapping probes form one continuous pocket across the boundary.
Press F12 to render. This small periodic regression fixture has capped
sampling and illustrates placement only.

For large files, start with points. Inspect `group_id` in the Spreadsheet,
then add `--surface --group-id ID --resolution 4` for a pocket of interest.
Try `--min-count 10 --max-count 100` to explore smaller groups together.
A single group spanning the cell can exceed the grid budget even when
a denser, more compact group fits. See the [import benchmarks](TESTING.md#bl12-pocket-import-benchmarks)
for timings, peak memory and a reproducible workload.

#### FreeVolume point preview

Use Blender 5.3.1 and plain JSON from FreeVolume with `--analyze-pockets`.
From the repository root, choose one of these commands. The first opens
a separate snapshot. The second selects source frame 6 from a trajectory
written with `--json frames.json`.

```bash
blender -P blender/freevolume.py -- -f fv-FreeVolume1.json
blender -P blender/freevolume.py -- -f frames.json --frame 6
```

For multiple frames, `--frame` is required and matches the one-based
source ID regardless of worker completion order. Separate snapshot
files have no frame ID, so omit the option. Decompress compressed inputs
first. Cell-only output lacks probe locations. A valid empty frame
shows the cell with an empty Groups collection.

Expand `FreeVolume → Groups → Probes` in the new scene. One point cloud
holds the entire frame. Inspect its `group_id` point attribute in the
Spreadsheet. The FreeVolume collection stores counts, the original
probe radius in Å and available sampling statuses. Coordinates, cell
lengths and radii are divided by `--scale` (default 5). The preview
uses the exported positions, including groups split across cell faces.
The viewport markers show sample sites. See the [preview checks](TESTING.md#bl07-freevolume-preview).

Both point and surface scenes include a camera, key and fill lights,
and a rotation control under `FreeVolume → Presentation`. Press Numpad 0
for camera view, Space to play the orbit or F12 for a transparent
1024 × 1024 Cycles render. As in the chain importer, `-n` or `--numframes`
sets the orbit length (default 120). The camera and lights circle one
selected snapshot. The camera fits the cell and visible geometry,
including groups outside the cell.

#### Pocket colors and filters

Use the same options for point clouds and meshes. For example, show groups
with at least ten probes and volumes up to 50 Å³, then inspect groups
0 and 4 as surfaces in a separate import.

```bash
blender -P blender/freevolume.py -- -f frames.json --frame 6 --min-count 10 --color-by volume --min-volume 0 --max-volume 50 --white 25
blender -P blender/freevolume.py -- -f frames.json --frame 6 --surface --group-id 0 --group-id 4 --color-by id
```

- Combine inclusive `--min-volume` and `--max-volume` (Å³), `--min-count`
  and `--max-count` (probes), and repeated `--group-id` values. A group
  must meet every bound and match any one of the requested IDs. By default
  all groups pass. No matches leaves the cell and an empty Groups collection.
  Excluded groups skip mesh conversion and its budgets.
- `--color-by volume` and `--color-by count` use 33 steps of the chain
  importer’s blue–white–red palette. The matching minimum sets the blue
  endpoint and the matching maximum sets red. Each omitted endpoint
  comes from the full source frame. Filtering by another field or ID
  leaves the scale unchanged. Supply both endpoints to compare frames
  on a fixed scale.
- White defaults to the midpoint of that scale. Set `-w` or `--white`
  in Å³ for volume or probes for count. The white point is limited to
  the color range. Equal endpoints give white.
- `--color-by id` repeats every 32 IDs. Inspect `group_id` for exact
  identification.
- Colored points open in Material Preview. Solid shading ignores their
  per-point color. Mesh colors also appear in Solid shading. Omit
  `--color-by` to keep the default shading.

The FreeVolume collection lists selected and source counts, color field
and range when available, and `capped_group_count` for the selection.
The cell status and pocket resolution describe the original frame.
Read `sampling_status` on meshes or in the point Spreadsheet (0 capped,
1 converged, −1 unreported). Missing group sampling data stays unreported.
Increasing mesh resolution cannot improve sampling.

#### FreeVolume pocket meshes

Add `--surface` to turn the union of the probe spheres in each group
into an editable, smooth-shaded mesh. For example, to import frame 6
at eight voxels per probe radius, run

```bash
blender -P blender/freevolume.py -- -f frames.json --frame 6 --surface --resolution 8
```

Expand `FreeVolume → Groups` to select a mesh by its original group ID
(e.g. `Group002`). Object custom properties preserve the ID, probe count,
radius in Å, reported volume in Å³, grid resolution and any group sampling
record. The collection retains frame-level sampling information. Empty
groups have empty meshes. By default, `--placement exported` uses the
original coordinates. A pocket crossing a boundary can appear in pieces.
Use the source volume for analysis. Mesh resolution does not improve
the original sampling or establish pocket connectivity.

- `--resolution` defaults to 8. Try 4, the minimum, for a lighter mesh.
  See the [surface comparison](TESTING.md#bl08-pocket-surface-comparison).
- `--max-voxels` defaults to 16,000,000. It limits both the per-group
  grid estimate and the number of probes buffered for a single group.
- `--max-faces` defaults to 5,000,000 polygons across the imported groups.
  The importer checks this total after converting each group. If either
  budget is exceeded, the import stops without adding the new scene.
  Try a lower resolution or omit `--surface` to inspect the point cloud.

These [limits](TESTING.md#bl09-freevolume-pocket-meshes) control geometry
size. Blender's actual memory use varies. The importer writes temporary
coordinates (24 bytes per probe) to the system temporary directory.
Choose a disk-backed `TMPDIR` if RAM is limited.

#### Periodic pocket placement

Use `--placement unwrap` with `--surface` to inspect a pocket that spans
cell faces. Choose `--placement cell` to see the part inside the cell.

```bash
blender -P blender/freevolume.py -- -f fv-FreeVolume1.json --surface --placement unwrap
blender -P blender/freevolume.py -- -f frames.json --frame 6 --surface --placement cell
```

- `unwrap` follows FreeVolume's [axis placement](TESTING.md#bl10-periodic-pocket-placement).
  Where a gap allows it, the importer shifts centers by one cell length
  to keep overlaps together. The mesh can extend outside the wireframe.
  Where there is no gap, as in a winding ring, it shows one period along
  that axis and closes the cut faces.
- `cell` includes periodic images across faces, edges and corners and
  clips the union to the cell. Flat faces mark cuts. The pieces of a
  group remain a single editable object.

Both modes use the exported JSON precision. The mesh properties
`period_axes` and `periodic_images` record the axes shown for one period
and the number of extra centers used to build the surface. These copies
count toward the grid budget. Source probe counts and volumes stay
unchanged. Clipping adds memory and processing time.

#### <a name="povray"></a>Legacy POV-Ray export

Use [Blender](#blender) for new renders. The project no longer supports
POV-Ray. The `--sizehist --povray` export and [prettybox.pov](povray/prettybox.pov)
remain available for reference. The image below shows a historical render.

![Figure 2: Hydrogen bond strings, colored by chain length. Rendered with POV-Ray.](/images/HydrogenBondStrings.png?raw=true "Hydrogen Bond strings (POV-Ray")


The legend text was added with [GIMP](http://www.gimp.org).


## <a name="neighborhist"></a>Neighbor Distance in chains (--neighborhist)

The [--neighborhist](#neighborhist-t) option calculates the distance between
non-hydrogen atoms in the hydrogen bond chains. For a chain consisting of
only oxygen and hydrogen atoms, this would calculate the neighbor distances
between oxygen atoms in the chain.

### <a name="neighborhist-files"></a>Files Created

  - \<prefix\>-NN-AllFrames\<suffix\>
  - \<prefix\>-NN-Combined\<suffix\>
  - \<prefix\>-NN-only\<suffix\>

All files contain tab delimited text.

### Description of files

The data start with statistics of each individual frame in a trajectory
[NN-AllFrames](#nn-allframes), then all frames together
[NN-Combined](#nn-combined), followed by combining all chain lengths
together for a list of only neighbor distances [NN-only](#nn-only).

#### NN-AllFrames

The table in this file consists of a Count, Average, and StdDev column for
each frame of the trajectory, so the table can have many columns if a
trajectory with many frames is used.  It's not uncommon to read 100, 1000,
or more frames. Sample output is shown below, in table format for easy
viewing.  **Note**: Only the first 2 off 1000 frames of a large trajectory
file are shown, and the first 13 of 27 atoms in chain for this particular
sample trajectory file.

n.n. = Nearest neighbor, and f is the frame number.

|Atoms in chain | Nth n.n. |Count(f=0) |Average(f=0)  |StdDev(f=0)   |Count(f=1) |Average(f=1)  |StdDev(f=1)   |
|:--------------|:--------:|:----:|--------:|--------:|:----:|--------:|--------:|
|3              |    1     |  175 |2.76054  |0.193364 |181   |2.74879  |0.189819 |
|               |          |      |         |         |      |         |         |
|5              |    1     |  144 |2.75077  |0.197673 |154   |2.76424  |0.204004 |
|               |    2     |  72  |4.75806  |0.635903 |77    |4.64895  |0.732237 |
|               |          |      |         |         |      |         |         |
|7              |    1     |  57  |2.7841   |0.201227 |60    |2.75164  |0.22737  |
|               |    2     |  38  |5.01798  |0.581104 |40    |4.78955  |0.619429 |
|               |    3     |  19  |6.88486  |0.948441 |20    |6.28423  |1.4411   |
|               |          |      |         |         |      |         |         |
|9              |    1     |  64  |2.7419   |0.195794 |52    |2.75299  |0.217351 |
|               |    2     |  48  |4.70959  |0.743358 |39    |4.64655  |0.670621 |
|               |    3     |  32  |6.49354  |1.32184  |26    |6.21771  |1.27282  |
|               |    4     |  16  |8.07276  |1.88673  |13    |7.66016  |2.06277  |
|               |          |      |         |         |      |         |         |
|11             |    1     |  35  |2.69268  |0.130133 |25    |2.69679  |0.159238 |
|               |    2     |  28  |4.6182   |0.587221 |20    |4.7146   |0.696855 |
|               |    3     |  21  |6.43492  |0.672441 |15    |6.60273  |1.07617  |
|               |    4     |  14  |8.2164   |1.09446  |10    |8.3314   |1.70064  |
|               |    5     |  7   |9.65632  |1.52155  |5     |9.95754  |2.07065  |
|               |          |      |         |         |      |         |         |
|13             |    1     |  6   |2.76977  |0.150354 |12    |2.78778  |0.272727 |
|               |    2     |  5   |4.82386  |0.386727 |10    |4.65379  |0.546978 |
|               |    3     |  4   |6.49485  |0.499925 |8     |6.08429  |0.413477 |
|               |    4     |  3   |8.00401  |0.466091 |6     |7.38176  |1.13275  |
|               |    5     |  2   |9.38291  |0        |4     |8.29956  |2.52054  |
|               |    6     |  1   |9.95807  |0        |2     |9.34289  |0        |

#### NN-Combined

The table in this file combines data from all the frames into single
Count, Average, and StdDev columns. Sample data is shown below, in table
format for easy viewing.  **Note**: Only the first 13 of 27 atoms in a chain
are shown for this particular sample trajectory file.

|Atoms in chain | Nth n.n. | Count|  Average|StdDev  |
|:--------------|:--------:|:----:|--------:|-------:|
|3              |    1     |22655 |2.86888  |0.159418|
|               |          |      |         |        |
|5              |    1     |22230 |2.86208  |0.159733|
|               |    2     |11115 |4.68886  |0.70739 |
|               |          |      |         |        |
|7              |    1     |19182 |2.85872  |0.159745|
|               |    2     |12788 |4.67906  |0.703396|
|               |    3     |6394  |6.07321  |1.31757 |
|               |          |      |         |        |
|9              |    1     |15888 |2.85741  |0.158921|
|               |    2     |11916 |4.68648  |0.702248|
|               |    3     |7944  |6.08516  |1.26822 |
|               |    4     |3972  |7.19271  |1.89908 |
|               |          |      |         |        |
|11             |    1     |12900 |2.85904  |0.159156|
|               |    2     |10320 |4.68125  |0.705725|
|               |    3     |7740  |6.08836  |1.27751 |
|               |    4     |5160  |7.21112  |1.88283 |
|               |    5     |2580  |8.16827  |2.45298 |
|               |          |      |         |        |
|13             |    1     |10452 |2.85698  |0.15854 |
|               |    2     |8710  |4.67941  |0.690471|
|               |    3     |6968  |6.06397  |1.27943 |
|               |    4     |5226  |7.13685  |1.88829 |
|               |    5     |3484  |8.06878  |2.4206  |
|               |    6     |1742  |8.9083   |2.88292 |

#### NN-only

This file combines all frames as in [NN-Combined](#nn-combined), and also
all the 'Atoms in chain' column for a complete nearest neighbor table.
Sample output is shown below, in table format for easy viewing. Only first 6
of 13 shown for this particular sample trajectory file.

|Nth n.n.   | Count | Average |StdDev  |
|:----------|:-----:|--------:|-------:|
|1          |145342 |2.85969  |0.159263|
|2          |92595  |4.68331  |0.700193|
|3          |62503  |6.08867  |1.27689 |
|4          |43526  |7.22511  |1.85633 |
|5          |30943  |8.2102   |2.36345 |
|6          |22332  |9.11149  |2.79441 |

## <a name="lengths"></a>Hydrogen bond lengths (--lengths)

The [--lengths](#lengths-t) option calculates the length of all hydrogen
bonds (hydrogen-acceptor distance), in every frame.

### <a name="lengths-files"></a>File Created

  - \<prefix\>-lengths\<suffix\>

### Description of file

Single column of data listing the hydrogen bond lengths in angstroms.

## <a name="angles"></a>Hydrogen bond angles (--angles)

The [--angles](#angles-t) option calculates the angle of all hydrogen bonds,
in every frame.

### <a name="angles-files"></a>File Created

  - \<prefix\>-angles\<suffix\>

### Description of file

Single column of data listing the hydrogen bond angles in degrees.

## <a name="list"></a>Hydrogen bond list (--list)

The [--list](#list-t) option calculates the list of all hydrogen bonds,
in every frame.

### <a name="list-files"></a>File Created

  - \<prefix\>-list\<suffix\>

### Description of file

Seven (7) column data, in tab delimited format. The columns are:

 1. Frame number, starting with 0.
 1. Molecule of atom connected to donor hydrogen.
 1. Name of atom connected to donor hydrogen.
 1. Molecule of donor hydrogen atom.
 1. Name of donor hydrogen atom.
 1. Molecule of acceptor atom.
 1. Name of acceptor atom.

## <a name="lifetime"></a> Hydrogen bond lifetime correlations (--lifetime)

The [--lifetime](#lifetime-t) option calculates the continuous and
intermittent hydrogen bond lifetime autocorrelation. It tracks only the
hydrogen–acceptor pairs present in frame zero, using trajectory frame IDs
regardless of worker completion order. If frame zero has no bonds, the
program skips the lifetime file. Use a fresh output directory to avoid
confusing a previous file with new results.

For each tracked pair, each bonded frame in the first half of the trajectory
is a time origin. Continuous correlation requires the pair to remain bonded
throughout the lag. Intermittent correlation permits breaks if the pair is
bonded again at the end of the lag. Both are normalized at lag zero.

### <a name="lifetime-files"></a>File Created

  - \<prefix\>-lifetimes\<suffix\>

### Description of file

Three column data, in tab delimited format. The columns are:

 1. Lag in frames, starting with 0.
 1. Continuous hydrogen bond lifetime correlation
 1. Intermittent hydrogen bond lifetime correlation

