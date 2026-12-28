# Changelog

## 4.1.0

See the [release notes](RELEASE_NOTES_4.1.0.md) for upgrade guidance.

- Added an optional [PairDist plotter](docs/PairDist.md#plotting-distributions)
  with solid, color-coded curves for one to three runs.
- Retired POV-Ray support. The legacy export and example remain available.
  Use [Blender](README.md#blender) for new renders.
- All four tools now report the full LAMMPS molecule count once on stderr.
  Use `--molecules-from-file FILE`, `--molecules-from-ids` or
  `--molecules-from-bonds`. The [previous names](README.md#molecule)
  still work. Shared prefixes such as `--molecules-from-` are ambiguous.
- Added a [FreeVolume Blender example](README.md#try-the-freevolume-example)
  and [import benchmarks](TESTING.md#bl12-pocket-import-benchmarks) for point
  previews and pocket meshes.
- Shared the chain blue–white–red palette with FreeVolume volume and
  count coloring. Matching filter bounds set the color endpoints.
  Use `--white` to choose the neutral value in source units.
- The Blender importers now require Blender 5.0 or newer. Removed the
  legacy renderers and tube generator. Existing Blender 5 commands still work.
- Shared the chain camera orbit, lighting and transparent Cycles settings
  with the FreeVolume point and surface scenes.
- Added [pocket colors and filters](README.md#pocket-colors-and-filters)
  for source volumes, probe counts and group IDs in both Blender views.
- Added [periodic pocket placement](README.md#periodic-pocket-placement)
  for compact unwrapped meshes and closed, in-cell views of winding groups.
- Added editable [FreeVolume pocket meshes](README.md#freevolume-pocket-meshes)
  with one object per group, adjustable resolution and geometry budgets.
- Compared Blender density and signed-distance grids for pocket surfaces
  with a [reproducible benchmark](TESTING.md#bl08-pocket-surface-comparison).
- Added a [FreeVolume preview](README.md#freevolume-point-preview) in Blender
  5.3.1 with source frame selection and one point cloud carrying group IDs.
- Added a small chain and loop example and a [headless Blender suite](TESTING.md#bl06-blender-workflow)
  that checks mesh geometry and two rendered views.
- Added a [Blender 5 chain preview](README.md#blender) that imports
  TraceHBonds JSON into a new scene without clearing existing work.
- Swept smooth tube meshes through chain coordinates with hemispherical
  caps sharing the end rings.
- Organized Blender meshes by chain or loop and original atom count.
  Repeated matching endpoints now form a continuous tube without caps.
- Restored Blender length colors, a rotating camera and lights, and a
  wireframe cell with independent axis lengths. Imported collections
  start collapsed in the graphical View Layer Outliner.
- Sorted Blender length collections numerically within Chains and Loops.
  Restored the optional `--chemfile` overlay with shared atom and bond meshes.
- Fixed broken Doxygen 1.9.8 links in the FrameSelection and ResultFile
  manuals. The signed tag retains the original documentation.

## [4.0.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v4.0.0) — 2026-12-25

See the [release notes](RELEASE_NOTES_4.0.0.md) for migration examples.

- Verified all four tools against the [pre-retirement baseline](TESTING.md#m32-dedicated-tool-regression), including full ARC lifetimes and seeded FreeVolume pockets.
- Removed combined-only parsing, molecule assignment, raw angles, uncapped
  sampling and unchecked output from TraceCore. FreeVolume still defaults
  to `--cell-stopping legacy` and supports `confidence` with the same sample cap.
- Removed the TraceHBondsLegacy executable and CMake target. See the
  [migration examples](README.md#migrating-from-22) and [historical build](MAINTENANCE.md#historical-combined-tool).
- Documented [TraceHBondsLegacy migration risks and dependencies](docs/LegacyRetirement.md).
- Run the [CLI regression suite](TESTING.md#ux07-cross-executable-cli-regression-suite)
  independently with `bash tests/cli.sh BUILD_DIRECTORY` or as part of Linux CI.
- All four tools show [runnable shell examples](TESTING.md#ux06-help-and-migration-examples).
  PairDist demonstrates frame averaging.
- FreeVolume prints [complete frame summaries](TESTING.md#ux05-freevolume-worker-messages)
  in completion order. The console distinguishes whole-cell FFV percentages
  from integrated pocket volume fractions. JSON formats are unchanged.
- All four dedicated tools now [report missing filenames](TESTING.md#ux04-required-filename-arguments)
  when another option follows a file argument. FreeVolume rejects
  `--json --analyze-pockets` before creating a file.
- TraceHBonds and FreeVolume [protect existing results](README.md#reusing-output-paths).
  Use fresh paths or explicitly pass `--overwrite`. Stale outputs on empty
  reruns are preserved and reported. MolAssign checks all destinations
  before writing and continues to require new paths.
- TraceHBonds and FreeVolume [report output failures](TESTING.md#ux02-output-failure-reporting)
  and exit 1 after queued work finishes. TraceHBonds requires nonempty
  `-p` and `-s` arguments. A successful zero-bond run can still omit the list.
- TraceHBonds now [rejects missing or invalid cutoffs and stray arguments](TESTING.md#ux01-tracehbonds-argument-validation)
  before starting workers. Supply both `-r` and `-a` and use comma-separated
  frame positions.
- All four tools share [topology cleanup](TESTING.md#r25-topology-cleanup)
  in TraceCore, preserving deletion order and worker completion barriers.
- The four dedicated tools now share [LAMMPS molecule source validation](TESTING.md#r24-molecule-source-validation)
  in TraceCore. Their options and diagnostics are unchanged.
- LAMMPS and Zstd errors now print each line in a single write to
  reduce interference from concurrent FreeVolume sampling warnings.
- TraceCore reads Zstd-compressed LAMMPS data, molecule ranges, dumps,
  CAR/ARC and MDF files. See [input checks](TESTING.md#r26-shared-zstd-input).
- Added optional Zstd compression for FreeVolume `--json results.json.zst`.
  See the [five-format comparison](TESTING.md#fv19-zstd-json-output).
- FreeVolume streams compressed trajectory JSON for `--json` filenames
  ending in `.gz`, `.bz2` or `.xz`. See the [PIB comparison](TESTING.md#fv18-compressed-trajectory-json).
- Added [FreeVolume trajectory JSON](README.md#free-volume) with `--json FILE`.
  Include pockets with `--analyze-pockets`. Existing files are preserved.
- Added [frame selection](TESTING.md#r23-frame-selection) to FreeVolume and
  TraceHBonds using PairDist's syntax. Lifetime analysis rejects gaps.
- Reviewed [shared code across all five executables](docs/SharedCodeAudit.md)
  and documented regression checks for future extractions.
- Prefer [Boost package configuration](TESTING.md#r21d-boost-discovery)
  to avoid the CMP0167 warning while retaining CMake 3.10 support.
- Fixed a [topology leak](TESTING.md#r21c-legacy-topology-leak) when
  TraceHBondsLegacy loads input without a calculation selected.
- [Pointer cleanup](TESTING.md#r21b-pointer-cleanup) now empties the
  caller's vector after deleting its objects and avoids a temporary copy.
- Fixed the [histogram header guard](TESTING.md#r21a-histogram-header-guard)
  so repeated inclusion declares each histogram function once.
- Fixed a broken [PeriodicGrid manual link](TESTING.md#periodicgrid-manual-compatibility)
  generated by Doxygen 1.9.8.
- Documented [compiler warnings and a legacy topology leak](TESTING.md#r21-compiler-warning-investigation)
  when no calculation is selected.

## [3.2.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.2.0) — 2026-12-25

See the [release notes](RELEASE_NOTES_3.2.0.md) for an example and input requirements.

- Added [PairDist](README.md#pairdist) to validate LAMMPS input and select
  frames by number, list, range or stride. Supply `--bin-width` and `--rmax`
  for mean R(r), g(r) and G(r) with unit weights. Add `--per-frame`
  for individual tables. Each table includes
  totals and [molecular components](docs/PairDist.md#molecular-components).
  Add `--type-partials` for [additive contributions](docs/PairDist.md#atom-type-partials)
  from each unordered pair of LAMMPS atom types.
  Use [`--include-types` or `--exclude-types`](docs/PairDist.md#atom-type-selection)
  to normalize curves for a subset while preserving molecule membership.
  PairDist shares FreeVolume's periodic grid to skip distant atom pairs.
  It processes selected frames concurrently and combines results in file order.
  Checked six [analytical cases](docs/PairDist.md) and
  [verified](TESTING.md#pd10-independent-pairdist-validation) total curves
  against Debyer and component and type tables against independent counts.
  [Benchmarked worker scaling](TESTING.md#pd12-pairdist-worker-scaling)
  on two full trajectories. Four workers gave a 3.88× median speedup
  over one worker on both inputs with byte-identical mean output.

- Added [ReadLAMMPSFrames](docs/PairDist.md#streaming-input) to TraceCore
  for synchronous access to validated coordinates, box geometry and dump
  timesteps without starting analysis workers.
  [Compatibility checks](TESTING.md#m24-compatibility-review) confirm that
  existing analysis tools still accept dumps without boundary flags.
  PairDist requires explicit `pp pp pp` boundaries.

## [3.1.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.1.0) — 2026-12-25

See the [release notes](RELEASE_NOTES_3.1.0.md) for an extraction
example and migration guidance.

- TraceHBonds, FreeVolume and the new [MolAssign](README.md#molassign)
  share three fixed LAMMPS molecule sources. Use a range file, read
  `Atoms # full` IDs with `--use-molecule-ids` or group connected atoms
  with `--molecules-from-bonds`.
- MolAssign exports ordered maps and rewrites molecule fields in data
  files and text dumps. Use `--select-molecule` to extract matching
  subsets. [Regression checks](TESTING.md#ma06-molassign-regression-and-timing)
  cover plain, gzip, bzip2 and xz inputs.
- Dedicated tools reject invalid, overlapping or incomplete ranges and
  join ranges with the same ID. This can change TraceHBonds switch counts.
  See [migration notes](README.md#molecule). Existing analysis option
  prefixes, positive signs and trailing comments remain supported.
  TraceHBondsLegacy retains its file requirement and row-based grouping.
- Replaced Travis with [Linux CI](TESTING.md#m16-linux-ci), now covering
  four executables and the API manuals. Added the Ubuntu TeX dependency
  and lookup check for `listofitems.sty`.
- Verified the [3.1.0 candidate](TESTING.md#m21-clean-build-and-regression-testing)
  in a clean clone against 3.0.0 numerical results and MA06 exports.
- [Audited unpublished history](TESTING.md#m22-publication-audit) through
  the M21 report, including signatures and intermediate file revisions.
  Verified the signed tag `v3.1.0` on the tested commit `b2170c6`.
- [Verified the published notes and source archives](TESTING.md#m23-release-verification).

## [3.0.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.0.0) — 2026-12-24

The signed tag `v3.0.0` identifies `74ed28b`. The handoff in the tag
predates the [completed release checks](TESTING.md#m13-version-and-release-preparation).

### Migration from 2.2

- TraceCore and all three executables share a semantic version. Run
  `TraceHBonds --version`, `FreeVolume --version` or
  `TraceHBondsLegacy --version` without input files.
- Move `TraceHBonds --freevolume` scripts to `FreeVolume --atom-radii FILE`
  with the same LAMMPS inputs. Add `--analyze-pockets` for pocket JSON.
  See the [migration examples](README.md#migrating-from-22).
- TraceHBonds now requires a hydrogen-bond mode and uses periodic angles.
  Both dedicated tools exit 1 on input failures. TraceHBondsLegacy retains
  the combined interface, raw angles and legacy exit behavior.
- Recheck older LAMMPS and parallel ARC results, lifetimes when later
  frames had more bonds than frame zero, and pocket volumes spanning
  periodic boundaries. See the [comparison guidance](RELEASE_NOTES.md#comparing-with-earlier-results).

### Milestone history since 2.2

These entries describe individual steps. Later milestones supersede
intermediate behavior, including the reader exit codes before R18.

- [M12](TESTING.md#m12-api-documentation) documents the three entry points,
  frame ownership, periodic geometry and sampling precision in HTML and
  LaTeX. Adds a check for missing API pages and local references.

- [M11 regression](TESTING.md#m11-final-regression-and-checkpoint)
  verified both angle policies, reader failures and seeded FreeVolume
  results at one and four workers on `6956135`. The verified signed
  local tag `post-roadmap-baseline` preserves that commit.

- [R18](TESTING.md#r18-reader-exit-status) makes TraceHBonds exit 1
  on topology or trajectory failure. Valid zero-bond runs still exit 0.
  Reader failures and free-volume jobs no longer print the no-bonds
  message. TraceHBondsLegacy keeps its exit codes.

- [R17](TESTING.md#r17-reader-errors) rejects empty trajectories,
  malformed LAMMPS frames and incomplete compressed streams. Retained
  LAMMPS jobs now validate each atom ID before updating history.
  FreeVolume reports failure and warns about partial results when prior
  frames completed. Reader diagnostics now identify the input file and
  line, retaining frame details for trajectories. Malformed MDF rows now
  stop topology setup. The hydrogen-bond CLI exit policy remains unchanged.

- [R16](TESTING.md#r16-cararc-frame-validation) fixes hangs and aborts
  caused by incomplete CAR/ARC frames in both hydrogen-bond tools.
  The tools drain earlier jobs and suppress partial bond tables on reader
  failure. CLI exit codes remain unchanged.

- [R13](TESTING.md#r13-reader-status) documents reader errors that return
  success, incomplete output and malformed CAR/ARC frames that can stall
  or abort hydrogen-bond analysis. This audit changes no executable.

- [R15](TESTING.md#r15-lammps-snapshot-indexing) fixes the
  [R08 indexing defect](TESTING.md#r08-temporary-lammps-indexing) in
  TraceHBonds and TraceHBondsLegacy. Recheck earlier LAMMPS hydrogen-bond
  results from temporary mode. One-based, sparse or shuffled IDs could
  silently change bonds or cause an abort.

- [R14](TESTING.md#r14-periodic-hydrogen-bond-angles) corrects the
  donor–hydrogen–acceptor angle across periodic boundaries in TraceHBonds.
  This can change bond lists, chains and lifetimes. TraceHBondsLegacy
  retains the previous angle calculation.

- [R07](TESTING.md#r07-periodic-angles) found that using periodic angles
  increased the D4out bond count by 30.3% and changed all nonzero lifetime
  lags. This experiment leaves executable behavior unchanged.

- [FV16](TESTING.md#fv16-shared-help) gives FreeVolume the same wrapping
  and indentation as the other tools. Its help now lists
  `--analyze-pockets` separately and explains when JSON files are written.

- [FV15](TESTING.md#fv15-results) validates whole-cell FreeVolume on
  501 local PIB frames. Four-worker throughput exceeded FV10 by more
  than sevenfold with both stopping rules. Seeded results matched FV09.

- [FV14](TESTING.md#fv14-coordinate-generation) adds a standalone timing
  probe for random coordinates. The estimate was about 19% of whole-cell
  sampling time on eight PIB frames. Production sampling is unchanged.

- [FV13](TESTING.md#fv13-packed-atom-grid) stores each bin’s atom positions
  and squared cutoffs together to speed up repeated FreeVolume overlap
  tests. Bin order, atom order within each bin and stopping rules are unchanged.

- [FV12](TESTING.md#fv12-direct-snapshots) fills dedicated FreeVolume
  snapshots directly in topology order. Reject duplicate IDs, incorrect
  atom counts and truncated rows before publishing a frame. Legacy free
  volume and retained hydrogen-bond jobs continue to use coordinate history.

- [FV11](TESTING.md#fv11-lammps-atom-lookup) reuses one atom ID index
  for LAMMPS bonds, molecules and retained frames in both calculations.
  Unknown retained IDs stop reading after previously queued frames.
  FreeVolume now reports failure for a failed trajectory open or a
  rejected frame after its box header.

- [FV10](TESTING.md#fv10-whole-cell-profiling) adds whole-cell timing
  records to profiling builds and a repeatable PIB benchmark. Ordinary
  builds retain both stopping rules and the existing output.

- Scheduled [FV10 through FV15](TASKS.md#whole-cell-freevolume-performance)
  ahead of R07 and R08 to measure and improve whole-cell FreeVolume runtime.

- [FV09](TESTING.md#fv09-sampling-status) reports the FFV stopping rule
  and outcome per frame. Pocket runs also report unverified resolution.
  FreeVolume JSON adds `cell stopping`, `cell status` and `pocket resolution`.
  Defaults, numerical algorithms and TraceHBondsLegacy are unchanged.

- [FV08](TESTING.md#fv08-pocket-sampling) compared PIB pocket connectivity
  at two cell volumes and three probe radii. Small pockets continued to
  appear and merge even when bulk connectivity stabilized. No CLI change.

- [FV07](TESTING.md#fv07-cell-sampling) changes FreeVolume to report
  whole-cell FFV only by default. Add `--analyze-pockets` for pocket
  volumes and per-frame JSON. Optional `--cell-stopping confidence` checks
  FFV uncertainty. Legacy cell stopping remains the default.

- [R12](TESTING.md#r12-sampling-density-and-connectivity) measured changes
  in free-site connectivity across three probe sizes. No production change.

- [R11](TESTING.md#r11-whole-cell-ffv-stopping) compared whole-cell FFV
  stopping rules and measured how sampling density changes PIB grouping.
  Production behavior and command-line options are unchanged.

- FreeVolume now checks [group integration uncertainty](TESTING.md#r10-integration-stopping)
  after each full batch. Matching successive estimates alone no longer
  establish convergence. The code names the accuracy and confidence targets
  and documents the Chernoff bound. Frame search and legacy behavior are unchanged.

- Corrected [periodic placement](TESTING.md#r09-periodic-placement) for
  FreeVolume integration, including branches and groups winding around
  the cell. Sampling rules and TraceHBondsLegacy behavior are unchanged.

- Scheduled [R11](TASKS.md#correctness-priorities-after-fv06) after R10
  and before R07 to investigate whole-cell FFV stopping and its effect
  on free-volume grouping.

- Added [FreeVolume bound checks](TESTING.md#r06-freevolume-volume-bounds)
  that reproduce a converged estimate above the theoretical maximum
  and isolate a periodic placement error. Calculations are unchanged.

- Scheduled [FreeVolume corrections](TASKS.md#correctness-priorities-after-fv06)
  for periodic placement (R09) and integration stopping (R10) ahead of the
  hydrogen-bond angle (R07) and temporary LAMMPS indexing (R08) investigations.

- FreeVolume [indexes larger groups](TESTING.md#fv06-integration-grid)
  during Monte Carlo integration. The integration box, sampling sequence
  and distance test are unchanged.

- FreeVolume uses a [periodic site grid](TESTING.md#fv05-site-grid)
  to check each nearby pair once while preserving group traversal order.
  TraceHBondsLegacy retains its exhaustive search.

- FreeVolume now searches nearby atoms through a [periodic grid](TESTING.md#fv04-periodic-atom-grid)
  for each frame. The overlap cutoff, sampling sequence and legacy search
  remain unchanged.

- Added [deterministic FreeVolume replay](TESTING.md#fv03-deterministic-freevolume-replay)
  for checking overlap decisions, group order and volumes before grid changes.

- Added an optional [FreeVolume profiling build](TESTING.md#fv02-freevolume-profiling)
  and a two-frame PIB benchmark for sampling, grouping and integration.
  Standard builds retain their existing behavior.

- **Breaking change for FreeVolume** — Supply `--atom-radii FILE` with one
  LAMMPS type ID and radius in angstroms per row. Missing types are reported
  together before frame processing. See the [migration guide](README.md#free-volume)
  and [PIB example](examples/PIB.radii). Legacy keeps its built-in radii.

- FreeVolume warns outside 0.1–3.0 Å and accepts `--max-samples N`.
  Each estimate stops after at most 10 million draws by default, including
  zero-hit searches. Capped estimates carry a warning and JSON status.
  Tiny group volumes now retain significant digits after the first group.
  [Sampling checks](TESTING.md#freevolume-sampling-limits) cover both loops.

- Added `FreeVolume --probe-radius R` in angstroms. Omitting it preserves
  the 0.75 Å default. TraceHBonds and TraceHBondsLegacy keep their existing
  options. See [FV01 checks](TESTING.md#fv01-probe-radius).

- Fixed concurrent access to LAMMPS coordinates in TraceHBonds, FreeVolume
  and TraceHBondsLegacy. Workers now use private snapshots while the reader
  loads later frames. See [R04 checks](TESTING.md#r04-lammps-frame-snapshots).

- Fixed lifetime calculations in TraceHBonds and TraceHBondsLegacy when
  later frames have more bonds than frame zero. This could include spurious
  pairs or read past the bond vector. Recompute affected lifetime tables.
  See [R03 checks](TESTING.md#r03-lifetime-indexing).

- Corrected the stored donor–acceptor distance in TraceCore to use the
  length of the nearest periodic displacement. Bond selection and CLI
  tables are unchanged. See [R05 checks](TESTING.md#r05-minimum-image-distance).

- Fixed a [CAR/ARC coordinate race](TESTING.md#r02-arc-frame-snapshots)
  that could lose hydrogen bonds during concurrent reading and analysis.
  Each outstanding frame now has a private coordinate snapshot.

- Fixed worker stack overflow in free-volume grouping for FreeVolume and
  TraceHBondsLegacy. Iterative depth-first traversal preserves site order.
  See the [R01 regression checks](TESTING.md#r01-grouping-stack-overflow).

- Completed [split validation](TESTING.md#m10-final-validation) and added
  [ARC output comparison](tests/check_arc.py). Documented intermittent
  free-volume crashes, a missing bond and lifetime indexing limitations.
- Renamed the combined executable to TraceHBondsLegacy. TraceHBonds now
  requires an explicit hydrogen-bond calculation and directs --freevolume
  users to FreeVolume. See [script migration](README.md#free-volume).

- Preserved existing changes to CMake, worker-count detection, free-volume
  grouping and volume estimation, and Blender visualization in the local
  checkpoint `pre-split-baseline` (`2fb1d1a`).
- Added the project handoff, executable split roadmap, testing and maintenance
  guides, agent instructions and current free-volume usage notes.
- Recorded Release baselines for both calculations at one and four workers.
  Documented a missing bond in one threaded ARC run and free-volume sampling
  variability and warnings in the [M01 report](TESTING.md#m01-results).
- Replaced CMake source discovery with an explicit list of the same 28
  translation units in their existing link order.
- Extracted TraceHBonds command-line parsing, validation and calculation
  summaries into [CommandLine.cpp](src/CommandLine.cpp). Added a
  [CLI comparison](tests/compare_cli.py) and recorded [M03 checks](TESTING.md#m03-checks).
- Moved thread startup and shutdown into WorkerPool and the verbosity
  definition into src/flags.cpp. Added [worker checks](TESTING.md#m04-checks)
  for early returns and completed work.
- Separated [molecular and cell declarations](src/MolecularData.h) from
  chain analysis. Reader and free-volume headers now use them directly.
  Added [layout and header checks](TESTING.md#m05-checks).
- Separated topology preparation, trajectory dispatch, frame collection
  and hydrogen-bond postprocessing in doArcFile. Extended [CLI regression
  coverage](TESTING.md#m06-checks) to all six modes and three early returns.
- Moved the 28 implementation translation units into the TraceCore static
  library. TraceHBonds links that archive from main.cpp. Added a
  [linkage regression check](tests/check_archive.py).
- Added the dedicated FreeVolume executable alongside the combined TraceHBonds.
  Both use TraceCore and the same worker lifecycle. Added [FreeVolume usage](README.md#free-volume)
  and [option checks](tests/check_freevolume_cli.py).
