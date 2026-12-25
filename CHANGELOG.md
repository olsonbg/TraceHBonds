# Changelog

## Unreleased

- Preserved 3.0.0 abbreviations of `--molecules`, including `--molecule`,
  alongside `--molecules-from-bonds`. Range files still accept positive
  signs and trailing comments. See the [migration notes](README.md#molecule)
  for the effect of repeated IDs on hydrogen-bond switch counts.

- Added a combined MolAssign example to help and [regression coverage](TESTING.md#ma06-molassign-regression-and-timing)
  for full and selected outputs with plain, gzip, bzip2 and xz inputs.

- MolAssign now [extracts selected molecules from data files](README.md#extract-molecules-from-a-data-file).
  Use the same selection for data, trajectory and map output. Interactions
  referencing excluded atoms are dropped.

- MolAssign now [extracts molecules from trajectories](README.md#extract-molecules-from-a-trajectory)
  with `--select-molecule`. The optional output map uses the same selection.

- MolAssign can [rewrite trajectory molecule IDs](README.md#rewrite-a-lammps-trajectory)
  with `--output-trajectory FILE`. It accepts shuffled atom rows and columns,
  preserving every field except `mol`.

- MolAssign can now write an uncompressed LAMMPS data file with
  [`--output-data FILE`](README.md#rewrite-a-lammps-data-file), preserving
  all bytes outside the molecule fields.

- Added [MolAssign](README.md#molassign) to export an ordered atom-to-molecule
  map from a LAMMPS data file with any of the three assignment methods.
  No trajectory is required.

- TraceHBonds and FreeVolume can infer fixed molecule membership from
  LAMMPS data file bonds with `--molecules-from-bonds`. Crosslinks join
  groups and isolated atoms form separate molecules.

- TraceHBonds and FreeVolume now accept `--use-molecule-ids` in place of
  `--molecules FILE` for [LAMMPS input](README.md#molecule). Each zero-ID
  atom gets a separate molecule. The dedicated tools combine ranges with
  the same molecule ID and reject invalid, overlapping or incomplete ranges.
  TraceHBondsLegacy retains its file requirement.

- Added the missing Ubuntu TeX dependency for the PDF manual and a
  check that TeX can locate `listofitems.sty` during CI setup.

- Verified the signed 3.0.0 source in an [isolated checkout](TESTING.md#m17-clean-tagged-build)
  using the documented build, standalone regressions and manual checks.

- Replaced Travis with [Linux CI](TESTING.md#m16-linux-ci) on GitHub
  Actions. Pushes and pull requests build all three tools, run standalone
  regressions and check the generated API manuals.

- Audited outgoing history and prepared [release notes](RELEASE_NOTES.md).
  These documentation updates follow the signed tag and leave the
  executables unchanged.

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
