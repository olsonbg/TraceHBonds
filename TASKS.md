# TraceHBonds roadmap

## Version 4.1.0

- [x] Prepare [release notes](RELEASE_NOTES_4.1.0.md) and validate the
  [isolated candidate](TESTING.md#version-410-candidate).
- [ ] Integrate locally and tag the tested commit with separate approvals.
- [ ] Refresh the outgoing audit, obtain approvals for the atomic dry run
  and push, then verify both remote refs and hosted CI.
- [ ] Obtain release approval and verify the published notes and source archives.

## Blender visualization

Target Blender 5.3.1 first. Keep Blender optional and preserve the four
analysis tools. Use the [original render](images/HydrogenBondStringsB.png)
as the visual reference. Validate each milestone before starting the next.

### Hydrogen bonds

- [x] **BL01** ([checks](TESTING.md#bl01-blender-import)) Import existing TraceHBonds JSON through the existing
  [command](README.md#blender) in a separate scene. Check valid, empty,
  invalid and repeated imports in background mode. Preserve user data.
- [x] **BL02** ([checks](TESTING.md#bl02-capped-tubes)) Sweep circular rings through every coordinate. Share vertices
  with hemispherical end caps. Check radius, winding, smooth shading and
  watertight joins on straight and bent chains.
- [x] **BL03** ([checks](TESTING.md#bl03-chain-and-loop-collections)) Organize selectable objects under HBonds → Chains or Loops →
  Length### by original atom count. Close loops without caps. Test repeated
  endpoints and periodic ambiguity. Consider an explicit closure field in
  a separate, backward-compatible writer change.
- [x] **BL04** ([checks](TESTING.md#bl04-blender-presentation)) Match the reference palette, lighting and camera. Check
  noncubic cell dimensions, configurable white point and rotating views.
- [x] **BL05** ([checks](TESTING.md#bl05-chemical-overlay)) Restore the optional chemical overlay from --jsonall using
  shared geometry. Check atom IDs, bond orders and alignment.
- [x] **BL06** ([checks](TESTING.md#bl06-blender-workflow)) Document the workflow and run headless regressions on
  synthetic and real inputs. Compare example renders with the reference.

### FreeVolume pockets

- [x] **BL07** ([checks](TESTING.md#bl07-freevolume-preview)) Preview a selected frame of --analyze-pockets JSON using
  points or instances. Check frame IDs, empty groups and cell-only input.
  Avoid creating a Blender object for every probe.
- [x] **BL08** ([checks](TESTING.md#bl08-pocket-surface-comparison)) Compare Geometry Nodes volume conversion with sparse
  distance-field isosurfaces for the union of probe spheres. Measure peak
  RAM, time and surface error on analytic cases and a large group.
- [x] **BL09** ([checks](TESTING.md#bl09-freevolume-pocket-meshes)) Build one mesh per group under FreeVolume → Groups.
  Expose resolution, bound working memory and release temporary fields
  between groups. Preserve source IDs, counts, radius, volume and statuses.
- [x] **BL10** ([checks](TESTING.md#bl10-periodic-pocket-placement)) Test in-cell periodic images, finite unwrapping and winding
  groups against [periodic placement](TESTING.md#r09-periodic-placement).
- [x] **BL11** ([checks](TESTING.md#bl11-pocket-colors-and-filters)) Color and filter by source volume, probe count or group ID.
  Share the chain palette for volume and count with configurable white
  and matching filter bounds as color endpoints.
  Keep sampling status visible independently of surface resolution.
- [x] **BL12** ([checks](TESTING.md#bl12-pocket-import-benchmarks)) Publish reproducible examples and benchmark settings.
  Check memory and runtime on large local data and document limitations.

### Blender maintenance

- [x] **BL13** ([checks](TESTING.md#bl13-blender-5-cleanup)) Require Blender 5
  and retire the legacy renderers. Keep the shared palette and compare
  chain and pocket renders with the previous implementation.

## Executable split roadmap

**4.0.0 roadmap complete.** [M35 verification](TESTING.md#m35-release-verification)
confirmed the published notes, migration links and both source archives.

**CLI usability roadmap complete.** Local `master` includes
[UX01 through UX07](#cli-usability) following the UX07 fast-forward
from `60c7311` to `2d1dcb8`. The [standalone CLI suite](TESTING.md#ux07-cross-executable-cli-regression-suite)
and full Release CI passed.

**3.2.0 release complete** through [M28](#m28-controlled-publication-and-github-release).
See the [published release](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.2.0)
and [verification results](TESTING.md#m28-release-verification).

**PairDist roadmap complete.** Local `master` includes PD01 through
[PD12](#pd12-pairdist-worker-scaling-and-performance-benchmarking) at `813782c`.
See [deferred work](#decisions-and-deferred-work) for open decisions.

**3.0.0 release complete** through [M18](#m18-controlled-publication-and-github-release).
Local `master` includes M11 at `9de18ff`, M12 at `61e4771`,
M13 at `ba75de8`, M14 at `0b2bc40`, M15 at `7304e10`, M16 at `17d96e8`
and M17 at `ad73fc5`.

Local `master` includes R19, R20 and
all six [MolAssign](#molassign) milestones through MA06 at `17729fc`.

Each milestone depends on the previous one. From M02 onward, repeat the
affected [baseline checks](TESTING.md) on TraceHBonds after each change.
Investigate unexplained differences before advancing.

- [x] M00 — Preserve the existing work with a local tag, document the current
  architecture and provide a handoff and verification plan.

## M01 Baseline

- [x] After approval, verify the tag and required input files. Record source,
  compiler, dependencies, flags, CPU affinity and worker counts. Build a
  fresh Release reference in an unused directory.
- [x] Capture files, logs and exit codes for PIB free volume and both
  hydrogen-bond input formats. Exercise temporary and retained coordinates.
- [x] Repeat both calculations at one and multiple workers. Record numerical
  variation, output ordering, wall time, CPU time and peak memory. Identify
  failed or skipped cases and document comparison rules and artifact paths
  in the handoff. A zero exit code alone is insufficient.

Results and known deviations are in the [M01 report](TESTING.md#m01-results).

## Extraction

### M02 Explicit source list

- [x] M02 — Replace the source glob with an explicit list. Compare compiled
  sources, definitions, compiler flags and link dependencies.

[M02 validation](TESTING.md#m02-checks)

### M03 Command-line parsing

- [x] M03 — Extract parsing and validation. Compare help, errors, repeated
  matches, formatting and mixed flags. Keep option pointers valid.

[M03 validation](TESTING.md#m03-checks)

### M04 Worker lifecycle

- [x] M04 — Extract thread startup, shutdown and verbosity. Verify worker
  counts and completion with both calculations.

[M04 validation](TESTING.md#m04-checks)

### M05 Shared molecular and cell declarations

- [x] M05 — Separate shared molecular and cell declarations. Preserve
  layouts and verify both coordinate-storage paths.

[M05 validation](TESTING.md#m05-checks)

### M06 Calculation orchestration

- [x] M06 — Separate topology setup, reader dispatch, completion handling
  and hydrogen-bond postprocessing. Check both readers and all six modes.

[M06 validation](TESTING.md#m06-checks)

### M07 Common static library

- [x] M07 — Move implementation outside main into one CMake STATIC target.
  Verify TraceHBonds links the archive and passes the baseline matrix.

[M07 validation](TESTING.md#m07-checks)

### M08 Free-volume CLI

- [x] M08 — Add FreeVolume and compare with TraceHBonds --freevolume.

[M08 validation](TESTING.md#m08-checks)

### M09 Hydrogen-bond CLI

- [x] M09 — Rename the combined target to TraceHBondsLegacy and add the
  dedicated TraceHBonds in the same change. Keep legacy options and behavior.
  Give TraceHBonds focused help, keep mode selection explicit and reject
  --freevolume with guidance to use FreeVolume. Compare individual modes,
  --all and output modifiers. Verify all three executables link TraceCore.

[M09 validation](TESTING.md#m09-checks)

### M10 Final validation and migration

- [x] M10 — Repeat the full matrix and timings, investigate deviations and
  update user documentation with verified invocations and limitations.

[M10 report](TESTING.md#m10-final-validation) — Validation finished with
open reliability findings.

## Reliability investigations

Start these milestones in order, one at a time, before FV01. Preserve
overlap between reading and analysis. Record evidence and any remaining
uncertainty for each issue. A successful retry alone cannot close a finding.

- [x] R01 — Investigate the intermittent PIB free-volume SIGSEGV. Capture
  a failing stack trace and grouping depth. Check one and four workers
  and validate both frames of JSON after any fix.
  [R01 evidence](TESTING.md#r01-grouping-stack-overflow) confirms stack
  exhaustion in reproduction runs. M10 has no historical backtraces.
- [x] R02 — Trace the missing frame-zero hydrogen bond in the four-worker
  ARC run. Compare candidates and final bonds against one worker using
  identity, length, angle and multiplicity, allowing reordered rows.
  [R02 results](TESTING.md#r02-arc-frame-snapshots) reproduce the loss
  and verify the CAR/ARC fix. Keep the broader LAMMPS audit in R04.
- [x] R05 — Correct Point::minimumImageDistance following the R02 finding,
  ahead of R03 by request. Verify periodic geometry, stored distances and
  full ARC outputs. See [R05 evidence](TESTING.md#r05-minimum-image-distance).
- [x] R03 — Check LifetimeThread indexing with fewer bonds in frame zero
  than in later frames. Verify lifetime results against a small known
  trajectory, including out-of-order frame completion.
  [R03 checks](TESTING.md#r03-lifetime-indexing) confirmed extra rows and
  verified the corrected frame-zero bounds and both correlation columns.
- [x] R04 — Audit retained-coordinate reads during vector growth in both
  calculations. Check synchronization and pointer validity under overlapping
  loading and processing. Record whether a race is confirmed and any
  connection to R02. [R04 checks](TESTING.md#r04-lammps-frame-snapshots)
  confirmed the R02 race pattern in both LAMMPS calculations and verified
  the snapshot fix.

## Free-volume follow-up after M10

These are separate changes outside the executable split. Preserve streaming
frame processing, worker counts and production sampling. Investigate the PIB
crashes separately and retain failing cases in regression reports.

- [x] FV01 — Add `FreeVolume --probe-radius R`. Document
  radius in angstroms and preserve 0.75 Å when omitted. Reject missing,
  malformed, nonfinite and nonpositive values before starting workers.
  Pass the radius per job through occupancy, grouping, integration and JSON
  `probe.size`. Keep TraceHBondsLegacy compatible and reject this option in
  TraceHBonds. Test omitted versus explicit default and at least two other
  radii with known geometry at one and four workers.
  [FV01 checks](TESTING.md#fv01-probe-radius) passed.
- [x] Warn outside 0.1–3.0 Å, bound both sampling loops, handle zero hits
  and preserve small JSON group volumes in dedicated FreeVolume.
  [Sampling checks](TESTING.md#freevolume-sampling-limits) passed.
- [x] FV01b — Require an atom-radius mapping file for the dedicated
  FreeVolume executable. Syntax is `--atom-radii FILE`, with one positive
  integer LAMMPS type ID and one finite positive radius in angstroms per
  whitespace-separated row. Radii are independent of the probe radius.
  Remove hardcoded radii from the dedicated path. Provide a PIB example
  file. Never supply a default file or fallback radius to FreeVolume.
  Reject missing, unreadable, empty, malformed or duplicate mappings with
  a nonzero exit. After loading topology, check every distinct AtomTypeID
  used by the dataset and report all missing IDs together before queuing
  trajectory work or writing output. Keep the validated mapping available
  to workers and use it for the grid cutoff. Preserve TraceHBondsLegacy
  unchanged wherever possible, including its original PIB radii and CLI.
  Verify legacy --freevolume runs without a file and that the dedicated
  path cannot inherit legacy defaults through TraceCore. Keep hydrogen-bond
  runs and help independent of the mapping file. Update FreeVolume help,
  migration examples and benchmarks. Test full and incomplete coverage,
  invalid values, nonconsecutive IDs, IDs beyond five, and reproduction of
  the previous PIB overlap decisions with the explicit example mapping.
  [FV01b checks](TESTING.md#fv01b-atom-radii) passed. FV04 will use the
  prepared maximum cutoff when the periodic grid is introduced.
- [x] FV02 — Profile sampling, grouping and integration separately. Record
  sample and distance-check counts, largest group, wall and CPU time and
  peak memory. Prioritize the most expensive stage first.
  [Bounded PIB measurements](TESTING.md#fv02-measurements) favor the
  atom search (FV04) after replay coverage (FV03).
- [x] FV03 — Replay identical points in a test harness. Cover periodic faces,
  edges and corners, exact cutoffs, variable probe radii and tiny grids.
  Require matching decisions, locations, group IDs, membership and volumes.
  [Seven exact-point cases](TESTING.md#fv03-deterministic-freevolume-replay)
  passed against the exhaustive implementation.
- [x] FV04 — Index atoms per frame in a periodic grid sized from the largest
  used atom radius plus the probe (AtomRadii::maxCutoff). Wrap neighbor indices, avoid
  duplicate cells and retain the existing minimum-image overlap test.
  [FV04 measurements](TESTING.md#fv04-measurements) show a bounded PIB
  speedup with exact replay and seeded matches.
- [x] FV05 — Index free sites with the two-probe-radius cutoff. Visit each
  unordered pair once and preserve traversal order where observable.
  [FV05 measurements](TESTING.md#fv05-measurements) show faster grouping
  with exact replay and seeded matches at both tested probe sizes.
- [x] FV06 — If profiling warrants it, index sites in the integration box
  using its existing distance convention. Repeat replay and end-to-end
  benchmarks at one and four workers for each optimization. Keep changes
  only with matching results and measured gains.
  [FV06 measurements](TESTING.md#fv06-measurements) show gains for large
  groups and mixed end-to-end PIB timings.

## Correctness priorities after FV06

Follow the listed order, one milestone at a time. Measure the effects of
each FreeVolume correction separately. Preserve legacy behavior.

- [x] R06 — Investigate FreeVolume estimates above the theoretical maximum.
  Start with [FV02 frame 2, group 267](TESTING.md#fv02-measurements)
  in `build/fv02/runs/4-5-profile`. Independently check the bound and
  compare the integration box and estimated volume against known geometry.
  Distinguish converged estimates from capped estimates and check whether
  sampling variability explains the excess.
  [R06 evidence](TESTING.md#r06-freevolume-volume-bounds) separates lost
  periodic overlap from sampling variation and early stopping.
- [x] R09 — Correct periodic placement during FreeVolume group integration.
  Verify that translating the R06 three-site group across a cell boundary
  preserves its overlaps and the analytic union volume of about 4.18412 Å³.
  Test branched and cell-spanning groups, including cycles that wrap around
  the cell. Check interior controls and compare seeded PIB results at one
  and four workers. Keep sampling and stopping rules unchanged.
  [R09 checks](TESTING.md#r09-periodic-placement) confirm translation
  invariance on the R06 fixture and matching seeded worker results.
- [x] R10 — Replace the FreeVolume integration stopping rule with a
  statistically justified uncertainty criterion. Document the accuracy
  target and account for repeated checks. Test the R06 first-batch and
  equal-batch cases, rare hits, zero hits and sample caps. Validate error
  rates and draw counts against known volumes over independent trials.
  Compare with R09 at one and four workers using the same geometry.
  [R10 validation](TESTING.md#r10-integration-stopping) covers 40,000
  independent simulations, deterministic replays and seeded PIB comparisons.
- [x] R11 — Investigate when to stop sampling whole-cell fractional free
  volume (FFV) in FreeVolume. Compare the current 0.001% relative change
  test in `freeVolume()` with an uncertainty criterion that accounts for
  repeated checks. Justify accuracy and confidence targets, including how
  to handle zero or rare accessible points and [sample caps](TESTING.md#freevolume-sampling-limits).
  Use independent trials with known FFV to measure error, false convergence,
  cap rates and draw counts. On seeded PIB frames, measure how sampling
  affects retained site density, group counts and group sizes. Hold group
  integration fixed. Recommend whether grouping needs a minimum sampling
  density even after FFV converges. Record findings before proposing any
  implementation. Keep production and legacy behavior unchanged.
  [R11 findings](TESTING.md#r11-whole-cell-ffv-stopping) support keeping
  the current default pending validation of grouping density. Any change
  must retain an explicit FreeVolume CLI choice for legacy cell stopping.
- [x] R12 — Investigate how sampling density affects periodic free-site
  connectivity across seeds and probe sizes. Track both mergers and new
  groups and compare old-site connectivity against production grouping.
  [R12 results](TESTING.md#r12-sampling-density-and-connectivity) show
  continued changes at the default cap. Keep cell stopping unchanged.
  Preserve an explicit legacy CLI choice for any future replacement.

## FreeVolume sampling and pocket analysis

These changes apply only to dedicated FreeVolume. Keep TraceHBondsLegacy
unchanged. Implement the two parts of FV07 separately for review.

- [x] FV07 — Separate pocket analysis from whole-cell FFV and offer
  uncertainty-based stopping.
  - [x] Default to reporting per-frame FFV, hits, draws and cap warnings
    without retaining site coordinates, grouping, integrating pocket volumes
    or writing JSON. Add `--analyze-pockets` to enable those steps and the
    existing `fv-FreeVolumeN.json` output. Document the flag in help and
    script migration guidance. With identical seeded draws, verify matching
    cell results in both modes, no JSON writes by default and unchanged
    pocket output with the flag at one and four workers.
  - [x] Add `--cell-stopping legacy|confidence` with `legacy` as the default.
    Validate the optional rule against [R11](TESTING.md#r11-whole-cell-ffv-stopping)
    for repeated checks, rare or zero hits, error rates and sample caps.
    Preserve `--max-samples` and R10 group integration. Explain that FFV
    precision alone cannot establish pocket connectivity.
- [x] FV08 — Establish pocket sampling requirements by material and probe
  radius. Extend the [R12 density series](TESTING.md#r12-sampling-density-and-connectivity)
  across seeds and cell sizes. Define the feature size to resolve, measure
  new pockets, mergers and connectivity of previously sampled sites, and
  report where a density or stability criterion is supported by the data.
  [PIB results](TESTING.md#fv08-pocket-sampling) support bulk stability
  only at 0.60 Å under the study tolerances. No tested probe resolved
  pocket turnover. Keep this distinction in FV09.
- [x] FV09 — Combine the validated stopping requirements and choose defaults.
  Apply pocket sampling requirements only with `--analyze-pockets`. Distinguish
  FFV convergence, pocket resolution and sample exhaustion in reports.
  Compare accuracy, connectivity, runtime and memory with FV07 before
  changing defaults. Keep explicit legacy cell stopping available and
  document behavior where pocket resolution remains unvalidated.
  [FV09 comparisons](TESTING.md#fv09-sampling-status) support keeping
  the FV07 defaults. No validated extra pocket minimum was available.

## Whole-cell FreeVolume performance

Preserve reader and worker overlap, frame-level threading, sampling order,
precision and both stopping rules. Compare seeded hits, draws, FFV and
stopping outcomes by frame against [FV09](TESTING.md#fv09-sampling-status).

- [x] FV10 — Profile whole-cell runs. Include cell-only runs in profiling
  output. Separate topology setup, trajectory reading and decompression,
  ID lookup and snapshot preparation, grid construction, sampling and
  worker idle time. Record elapsed time, throughput and peak memory for
  a repeatable baseline with profiling disabled. See the
  [FV10 results](TESTING.md#fv10-results) for the eight-frame PIB measurements.
- [x] FV11 — Replace repeated linear LAMMPS atom searches with an ID lookup
  built once per topology. Measure reader throughput. Test sparse IDs and
  shuffled rows with both calculations using the [R04 checks](TESTING.md#r04-lammps-frame-snapshots).
  See [FV11 results](TESTING.md#fv11-results) for timing and memory.
- [x] FV12 — Avoid retaining coordinate history in dedicated FreeVolume.
  Fill private snapshots directly in topology order using the FV11 lookup.
  Verify cutoff alignment, snapshot lifetime and peak memory on a long
  trajectory. Leave temporary hydrogen-bond indexing for R08.
  See the [501-frame memory comparison](TESTING.md#fv12-direct-snapshots).
- [x] FV13 — Optimize periodic grid storage and traversal. Compare contiguous
  atom storage and precomputed neighbor lists against the current grid.
  Include setup cost and memory in the comparison. Verify overlap decisions
  with the [grid replay](TESTING.md#fv04-periodic-atom-grid).
  See the [packed grid comparison](TESTING.md#fv13-packed-atom-grid).
- [x] FV14 — Measure the cost of generating random coordinates as a fraction
  of sampling time. Document whether further work is justified. Keep the
  generator and seeding unchanged. See the [coordinate timing results](TESTING.md#fv14-coordinate-generation).
- [x] FV15 — [Validate cumulative performance and scaling](TESTING.md#fv15-results) against FV10 on
  a full trajectory with one and multiple workers. Compare local and NFS
  input where available. Report repeated timings, frames per second,
  peak memory, exclusions and seeded results for both stopping rules.

## FreeVolume help after FV15

- [x] FV16 — [Share help formatting](TESTING.md#fv16-shared-help) across the three executables.
  1. Capture `-h`, `--help`, unknown options and missing inputs for each
     executable. Check stdout, stderr and exit status separately.
  2. Let `HelpIndented` and `HelpOption` in src/help.cpp accept an output
     stream. Preserve their current stderr behavior for TraceHBonds and
     TraceHBondsLegacy, including the 76-column wrapping and indentation.
  3. Move `FreeVolumeHelp` from src/CommandLine.cpp to src/help.cpp and
     declare it in src/help.h. Use the shared helpers and `word_wrap` for
     usage, options and examples on stdout. Pass the sample limit from
     the parser so the default has one source. Keep diagnostics on stderr.
  4. Give `--analyze-pockets` its own entry describing opt-in grouping,
     volumes and JSON. Keep the default FFV-only behavior, required radius
     mapping, units, defaults and pocket resolution caveat clear.
  5. Extend tests/check_freevolume_cli.py to check both help flags, option
     coverage, line widths, continuation indentation and separate streams.
     Run tests/compare_cli.py and compare both hydrogen-bond help outputs
     with their pre-change versions. Preserve exit codes, option scope
     and the absence of worker startup or output files on help paths.

## Reliability investigations after FV16

- [x] R07 — [Investigated periodic donor–hydrogen–acceptor angles](TESTING.md#r07-periodic-angles).
  The experimental change affected every D4out frame.
- [x] R14 — [Corrected periodic hydrogen-bond angles](TESTING.md#r14-periodic-hydrogen-bond-angles)
  in TraceHBonds for ARC and LAMMPS. Keep TraceHBondsLegacy on raw angles.
- [x] R08 — [Audited temporary LAMMPS indexing](TESTING.md#r08-temporary-lammps-indexing).
  Confirmed incorrect bonds and worker aborts.
- [x] R15 — [Fixed temporary LAMMPS indexing](TESTING.md#r15-lammps-snapshot-indexing)
  in both hydrogen-bond tools. Verified valid and rejected snapshots,
  retained-mode agreement and unchanged FreeVolume results.
- [x] R13 — [Audited reader status and queue completion](TESTING.md#r13-reader-status).
  Documented false successes, partial output, hangs and aborts. The
  [proposed contract](TESTING.md#proposed-reader-contract) separates frame
  publication from later reader and CLI status decisions.
- [x] R16 — [Validate CAR/ARC frames before publication](TESTING.md#r16-cararc-frame-validation).
  Drain earlier jobs and suppress incomplete output in both hydrogen-bond
  tools. Preserve the CLI status policy and asynchronous processing.
- [x] R17 — [Propagate trajectory reader errors](TESTING.md#r17-reader-errors).
  Distinguish complete LAMMPS frames, clean EOF and errors. Reject empty
  inputs, check compressed streams and flag partial free-volume results.
  Report filenames and one-based file lines while preserving frame context.
- [x] R18 — [Propagate dedicated CLI reader status](TESTING.md#r18-reader-exit-status).
  Both dedicated tools exit 1 on input failure. Only successful zero-bond
  runs print the no-bonds message. Verified legacy exit codes, queue
  completion and output suppression with one and four workers.

## M11 Final regression and checkpoint

- [x] M11 — Validate a specific local `master` commit and preserve it as a
  reproducible checkpoint before new development.
  1. Record the clean commit ID and verified remote revision. Review the
     unpublished commits and cumulative diff for unintended changes.
  2. Make a fresh Linux Release build. Check TraceCore linkage and all three
     CLIs using the [M10 procedure](TESTING.md#m10-final-validation) and
     [R18 reader expectations](TESTING.md#r18-reader-exit-status).
  3. With one and four workers, compare full ARC and LAMMPS hydrogen-bond
     outputs against the appropriate [angle references](TESTING.md#r14-periodic-hydrogen-bond-angles).
     Check bond identities, multiplicities, lengths, angles and lifetimes.
     Verify frame snapshots and failure handling.
  4. Check FreeVolume radius mapping, probe limits, both cell stopping rules
     and opt-in pocket JSON. Use [seeded replay](TESTING.md#fv03-deterministic-freevolume-replay)
     for numerical comparisons. Time both calculations separately with
     regular builds and record worker counts, variability and exclusions.
  5. Record results, reference revisions, logs, failures and skips in
     TESTING.md and refresh the handoff. Investigate unexplained differences
     before tagging. Revalidate any fixes on the revised candidate.
  6. Present the results and exact tested commit for separate tag approval.
     Once approved, create the GPG-signed annotated `post-roadmap-baseline`
     tag locally. Verify its signature and confirm it points to that commit.

[Regression and timing](TESTING.md#m11-final-regression-and-checkpoint)
passed on `6956135f502d2e8e1af63e7e281d64c54fabc032`. The approved local
tag `post-roadmap-baseline` passed signature and target verification.
Publication, branch deletion and build cleanup are outside M11.

## M12 Doxygen documentation audit and modernization

- [x] M12 — After the M11 checkpoint, audit and update the API documentation
  for TraceCore and all three executables. Preserve runtime behavior.
  1. Generate a baseline with the existing CMake `docs` target. Record the
     Doxygen version and warnings. Compare the generated pages with source
     declarations to find missing or inaccurate documentation.
  2. Document new and changed functions and data structures, including
     `RunCommandLine`, `AtomRadii` and `FreeVolumeOptions`. Check parameters,
     units, defaults, return values and failure behavior against the code.
  3. Explain periodic hydrogen-bond geometry, Monte Carlo sampling and
     pocket integration. Document both whole-cell stopping rules and the
     limits of their precision claims for pocket analysis.
  4. Document ownership and lifetimes of frame snapshots and borrowed
     data, reader and worker overlap, completion barriers and the use of
     chronological frame IDs for lifetime analysis.
  5. Regenerate HTML and LaTeX. Check the main page, API entries and
     cross-references. Compare warnings with the baseline. Fix broken links
     and record validation results and any unresolved warnings in TESTING.md.

See [M12 results](TESTING.md#m12-api-documentation) for the warning
comparison, generated pages, PDF checks and runtime safeguards.

## M13 Version 3.0.0 and release preparation

- [x] M13 — Adopt semantic versioning for TraceCore, TraceHBonds,
  TraceHBondsLegacy and FreeVolume. Preserve calculation and threading behavior.
  1. Define the shared major, minor and patch version `3.0.0` once in
     `CMakeLists.txt`. Preserve the current CMake minimum and compiler settings.
  2. Generate the version through `config/TraceHBondsConfig.h.in`.
  3. Add `--version` to all three executables. Print the executable name
     and version and exit successfully without inputs or worker startup.
  4. Show the same version in each help banner and in the generated
     Doxygen HTML and LaTeX documentation.
  5. Update README.md and CHANGELOG.md with migration examples from 2.2.
     Explain the hydrogen-bond-only TraceHBonds CLI, the combined legacy
     interface, required FreeVolume radii and optional pocket analysis.
     Highlight changes to angle calculations and reader exit codes.
  6. Test standalone version output, exit status and help consistency for
     each executable. Check that existing analysis invocations still work.
  7. Run a fresh Release build, the [M11 regression suite](TESTING.md#m11-final-regression-and-checkpoint)
     and [M12 documentation checks](TESTING.md#m12-api-documentation).
     Record the tested commit, results and limitations in TESTING.md.
  8. Present the exact tested commit for separate tag approval. Only after
     approval, create the local GPG-signed annotated tag `v3.0.0`, run
     `git verify-tag v3.0.0` and confirm the tag resolves to that commit.

[Validation and tag verification](TESTING.md#m13-version-and-release-preparation)
passed. The local signed tag `v3.0.0` points to tested commit `74ed28b`.
Retain all checkpoint tags. Publishing a release and pushing any refs
require separate approval.

## M14 Pre-publication repository and history audit

- [x] M14 — Review everything that would reach GitHub with `master` and
  `v3.0.0`. Complete M14 through M17 before any push.
  1. Recheck SSH authentication for `origin`. The previous SSH query failed
     with `Permission denied (publickey)`. Public HTTPS reads succeeded.
     Confirm remote refs, fast-forward ancestry and any tag conflicts.
  2. Inspect all outgoing commits, including files later removed, for
     secrets, private paths or data, large binaries and generated artifacts.
     Review authorship, signatures and the cumulative diff.
  3. Verify the signed tag and tested commit against [M13](TESTING.md#m13-version-and-release-preparation).
     Record the reviewed range, findings and blockers without copying
     sensitive values. Seek approval before any history or Git configuration changes.

[Audit results](TESTING.md#m14-publication-audit) cover local `master`
through `384b7e6` and the signed tag. SSH authentication remains a
publication blocker. Recheck access and review later changes before M18.

## M15 Release documentation and migration notes

- [x] M15 — Prepare the 3.0.0 changelog and draft GitHub release notes.
  1. Separate 3.0.0 changes from later work. Explain the executable split,
     migration from 2.2, radii, pocket output and reader exit codes.
  2. Describe numerical corrections that affect comparisons with older
     results, supported platforms, dependencies and unverified configurations.
  3. Check examples and links against the tagged source. Explain that the
     handoff in the tag predates release validation. Preserve the signed tag.
     Leave the publication date open until release.

[Draft release notes](RELEASE_NOTES.md) and [migration checks](TESTING.md#m15-release-notes)
are ready for review. The release date and publication remain open.

## M16 GitHub Actions continuous integration

- [x] M16 — Replace Travis CI and its README badge with GitHub Actions.
  1. Configure a fresh Linux Release build for pushes and pull requests.
     Check all three CLIs, version reporting, TraceCore linkage and shared state.
  2. Run self-contained regressions and generate and check the API manuals.
     Keep external trajectories, local baselines and prior builds out of CI.
  3. Validate workflow syntax and run the commands locally. Record any
     differences from the hosted environment. Verify the hosted run in M18.

[Local CI results](TESTING.md#m16-linux-ci) passed. Confirm the hosted
run and badge in M18 after publication of the branch.

## M17 Independent clean-checkout validation

- [x] M17 — Verify that a user can build the exact signed `v3.0.0` source.
  1. Confirm the tag resolves to `74ed28b`. In a fresh isolated checkout,
     follow the documented build steps without local artifacts or datasets.
  2. Check the three executables, archive, self-contained tests and manuals.
     Record the revision, environment, commands, results and limitations.
  3. Review changes since the tag and resolve outstanding publication blockers.
     If the tested code needs a fix, pause for a release decision and
     revalidate the revised candidate.

[M17 build and regression checks](TESTING.md#m17-clean-tagged-build) passed.
Authenticated SSH reads succeeded. Write access remains untested.

## M18 Controlled publication and GitHub release

- [x] M18 — Review M14–M17 evidence and refresh the audit through the final
  local `master`. Scheduling this milestone grants no publication approval.
  1. Recheck remote refs and authentication. Obtain approval for a dry run
     targeting only `master` and `v3.0.0`. Review the proposed updates.
  2. Obtain separate approval for the actual push of those two refs only.
     Keep development branches and internal checkpoint tags local.
  3. Verify the remote branch, tag object and tested commit against local
     IDs. Check the hosted CI result before requesting release approval.
  4. With separate release approval, publish the source-only GitHub release
     using the reviewed notes. Omit native binaries built with `-march=native`.
     Verify the release page and source downloads and record the release URL.

The approved atomic push published master at `ad73fc5` and `v3.0.0`.
Hosted CI passed at `822b417`. The [source-only release](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.0.0)
was published and [verified](TESTING.md#m18-release-verification).

## Scheduled molecule assignment work

### R19 LAMMPS data file molecule IDs

- [x] R19 — Let TraceHBonds and FreeVolume use the molecule
  ID in the second column of the LAMMPS data file's `Atoms # full` section.
  1. Require exactly one of `--use-molecule-ids` and `--molecules FILE` for
     LAMMPS input. Keep the file option for datasets that use residue IDs
     in that column. Implement both sources in TraceCore behind one
     interface that returns a numeric molecule ID for each original atom ID.
     Test the mapping from topology alone, without a trajectory, analysis
     settings or worker startup. Let both tools consume the same mapping.
     Preserve CAR/ARC and TraceHBondsLegacy behavior.
  2. Build fixed molecule membership before dispatch. Group atoms by ID
     even when rows are shuffled, atom IDs are interleaved or molecule IDs
     have gaps. Preserve the original IDs and reuse existing bond assignment.
     The trajectory's `mol` column does not determine membership.
  3. Assign each zero-ID atom the lowest unused positive molecule ID in
     ascending atom ID order. Report invalid IDs with the
     data filename and line number. Update both help screens and the README.
  4. Compare both tools against equivalent molecule files with one and four
     workers. Test interleaved membership, sparse IDs, zero, malformed IDs,
     conflicting or missing options and differing trajectory IDs.

[R19 verification](TESTING.md#r19-lammps-molecule-assignment) passed. Local `master` includes R19 at `1096d67`.

### R20 Automatic molecule identification from bond connectivity

- [x] R20 — Immediately after R19, add `--molecules-from-bonds` to
  TraceHBonds and FreeVolume as a third mutually exclusive LAMMPS option.
  Keep selection explicit and preserve TraceHBondsLegacy behavior.
  1. Before dispatch, use iterative depth-first search over `thbAtom::ConnectedAtom`
     to assign one molecule per connected component of the data file's
     `Bonds` section. Keep membership fixed across frames. Ignore molecule
     IDs and calculated hydrogen bonds when determining connectivity.
  2. Number components by increasing minimum atom ID, independent of input
     order. Give each isolated atom its own molecule. Warn if no bonds exist.
  3. Return the R19 mapping from TraceCore so MolAssign can reuse the
     traversal. Verify identical mappings for equivalent inputs using all
     three sources and consistent numbering after reordering atoms and bonds.
  4. Test shuffled rows, interleaved IDs, rings, branches, crosslinks,
     isolated atoms, bondless input and conflicting options. Compare both
     tools with equivalent explicit assignments at one and four workers.
  5. Document all three choices in both help screens and the README.
     Explain that crosslinks join components and changing connectivity
     during the trajectory is unsupported.

[R20 verification](TESTING.md#r20-bond-connectivity) passed. Local `master` includes R20 at `f4a7348`.

## MolAssign

MA01 through MA06 followed R20. MolAssign keeps molecule membership fixed,
preserves original atom IDs and writes separate outputs without changing inputs.

### MA01 Standalone utility and molecule map

- [x] MA01 — Add MolAssign to CMake as a separate executable linked to
  TraceCore. Accept all three R20 assignment methods. With a data file
  alone as topology input, export a deterministic two-column map via
  `--output-map FILE` with header `# AtomID MoleculeID`. Verify one row per
  atom in ascending atom ID order with sparse and shuffled IDs. Document
  reuse by external PDF and PCF programs without copying trajectories.

[MA01 verification](TESTING.md#ma01-molassign-map-export) passed. Local `master` includes MA01 at `ab62816`.

### MA02 Rewrite data file molecule IDs

- [x] MA02 — Add `--output-data FILE`. Replace only the molecule field in
  `Atoms # full` rows. Compare every other byte, including whitespace,
  comments, charges, coordinates, image flags and unrelated sections.
  Read the result back with R19 and verify the exported mapping.

[MA02 verification](TESTING.md#ma02-molassign-data-rewrite) passed. Local `master` includes MA02 at `5912eaa`.

### MA03 Rewrite trajectory molecule IDs

- [x] MA03 — Add `--output-trajectory FILE`. Stream text dumps, locating
  `id` and `mol` by header name and matching rows by atom ID in each frame.
  Preserve all other fields, precision, row order, box bounds and timesteps.
  Test combined data and dump output, shuffled rows, extra columns and
  truncated frames. Diagnose missing columns and unknown, duplicate or
  missing atoms with filename, line and frame. Fail on incomplete output.

[MA03 verification](TESTING.md#ma03-molassign-trajectory-rewrite) passed. Local `master` includes MA03 at `a9f6935`.

### MA04 Extract selected molecules from trajectories

- [x] MA04 — Support single IDs, lists and ranges with `--select-molecule`.
  Filter each frame, update its atom count and preserve original atom IDs
  and frame metadata. Test changing row order and reject invalid selections.
  Compare retained rows with the corresponding MA03 output.

[MA04 verification](TESTING.md#ma04-molassign-trajectory-selection) passed. Local `master` includes MA04 at `826e7d1`.

### MA05 Extract selected molecules from data files

- [x] MA05 — Apply the same selection to data files. Update counts and
  filter atoms, velocities, bonds, angles, dihedrals and impropers. Preserve
  required type definitions and coefficients. Reject unsupported sections
  that could leave dangling references. Verify all references, load a
  supported subset in LAMMPS and check IDs against the MA04 trajectory.

[MA05 verification](TESTING.md#ma05-molassign-data-selection) passed. Local `master` includes MA05 at `425d982`.

### MA06 Regression checks, performance and documentation

- [x] MA06 — Run end-to-end tests for all assignment sources, rewrites and
  selections. Check input integrity, failure diagnostics and supported
  compression formats. Compare wall time and throughput on short and long
  trajectories with the same topology. Repeat affected TraceCore regressions.
  Document commands, limitations and results in help, README and TESTING.

[MA06 verification](TESTING.md#ma06-molassign-regression-and-timing) passed.
Local `master` fast-forwarded from `425d982` to the signed MA06 commit
`17729fc`. CPU and RAM comparisons were removed from scope.
The trajectory lookup and frame stamps are unchanged.

## Release plan for 3.1.0

M19 supports a minor release under the
[versioning policy](MAINTENANCE.md#versioning-and-release-preparation).
Scheduling these milestones grants no approval to tag, push or publish.

### M19 Code review and backward compatibility

- [x] M19 — Review the changes since `v3.0.0` and record compatibility findings.
  1. Compare existing `--molecules` files across versions. Check repeated IDs,
     gaps, overlaps and reversed ranges. Distinguish changes to valid inputs
     from stricter rejection of malformed files.
  2. Check TraceHBondsLegacy defaults and reader behavior. Compare hydrogen
     bonds and seeded FreeVolume results by frame for equivalent assignments.
  3. Review MolAssign input protection, preserved fields, selection integrity,
     compressed streams, partial outputs and failure diagnostics.
  4. Document regressions and migration needs. Resolve any incompatibility
     or revisit the proposed version before M20.

[M19 checks](TESTING.md#m19-compatibility-review) passed. Local `master`
fast-forwarded to `3af91ac`.

### M20 Version and release documentation

- [x] M20 — Prepare the 3.1.0 release candidate after M19.
  1. Update the shared CMake project version and regenerate the configuration
     header and Doxygen project number. Verify all four `--version` reports.
  2. Consolidate the changelog and align the README, CLI help and API manuals
     with the three molecule sources and MolAssign workflows.
  3. Draft GitHub release notes covering new features, limitations, migration
     guidance from M19 and any differences from the published 3.0.0 source.

[M20 checks](TESTING.md#m20-version-and-release-documentation) passed.
The [3.1.0 draft](RELEASE_NOTES_3.1.0.md) includes the M19 migration guidance.

### M21 Clean build and regression testing

- [x] M21 — Validate the exact candidate commit in an isolated checkout.
  1. Follow the documented Release build without existing build artifacts.
     Run `bash tests/ci.sh "$B"` and confirm TraceCore linkage and version
     reporting for TraceHBonds, TraceHBondsLegacy, FreeVolume and MolAssign.
  2. Repeat numerical regressions with one and four workers. Check all three
     assignment sources and full and selected MolAssign outputs against the
     [MA06 references](TESTING.md#ma06-molassign-regression-and-timing).
     CPU and RAM comparisons remain excluded.
  3. Generate and check HTML and LaTeX documentation and build the PDF.
     Record the tested commit, environment, commands, results and limitations.
     Revalidate any revised candidate before tagging.

Local `master` fast-forwarded to M20 at `b2170c6`. The
[isolated checks](TESTING.md#m21-clean-build-and-regression-testing)
passed on that commit. Tag approval remains separate.

### M22 Publication audit and signed tag

- [x] M22 — Audit the outgoing history and prepare the local release tag.
  1. Verify remote refs and all outgoing commit signatures. Inspect the full
     unpublished history for datasets, binaries, secrets and machine-specific
     paths. Resolve blockers and account for any changes since M21.
  2. Present the exact tested commit and results for separate tag approval.
     Once approved, create a local GPG-signed annotated `v3.1.0` tag.
     Verify its signature and confirm it resolves to the tested commit.

The [publication audit](TESTING.md#m22-publication-audit) passed through
local master `1fe973d` after the M21 merge. The verified local signed tag
`v3.1.0` resolves to the tested commit `b2170c6`.

### M23 Controlled publication and GitHub release

- [x] M23 — Publish only the reviewed branch and release tag.
  1. Refresh the audit through final local `master`. Obtain approval for a
     dry run targeting only `master` and `v3.1.0`. Review the proposed refs.
  2. With separate push approval, push those two refs atomically. Verify
     the remote branch, tag object and tagged commit. Confirm hosted CI passes.
  3. With separate release approval, publish a source-only GitHub release
     using the reviewed notes. Verify both source archives, the release page
     and documentation links. Record the release URL and verification results.

Local `master` fast-forwarded to M22 at `1568fd2`. The
[refreshed audit](TESTING.md#m23-publication-audit) and atomic dry run passed.
The [atomic push and hosted CI](TESTING.md#m23-atomic-push-and-hosted-ci)
passed for both refs. The [3.1.0 release](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.1.0)
passed [source archive and release checks](TESTING.md#m23-release-verification).

## PairDist

PairDist is a standalone executable linked to TraceCore for
number-based LAMMPS pair distributions. Every atom has unit weight,
including in atom-type partials. Leave X-ray and neutron scattering to
[Debyer](https://debyer.readthedocs.io/en/latest/). PairDist needs no
scattering data, weight files or weighting options.

### PD01 Mathematical conventions and reference cases

- [x] PD01 — Specify Debyer's radial distribution R(r), pair distribution
  g(r) and reduced distribution G(r) for unit weights. Define distance units,
  bin edges, centers, shell normalization, cutoff and pair multiplicity.
  Use the frame density ρ = N/V. Document the finite-bin approximation and
  derive expected results for small systems, including periodic boundary pairs.
  See the [specification](docs/PairDist.md) and
  [reference checks](TESTING.md#pd01-pairdist-reference-cases).

### PD02 Reusable LAMMPS frame reader

- [x] PD02 — Expose validated, topology-ordered coordinates, box geometry
  and timestep from TraceCore independently of analysis dispatch. Preserve
  streaming, compressed input checks, diagnostics and clean EOF handling.
  Test shuffled IDs and rerun existing reader and snapshot regressions.
  See the [streaming API](docs/PairDist.md#streaming-input) and
  [reader checks](TESTING.md#pd02-reusable-lammps-frame-reader).

### PD03 Standalone executable and frame selection

- [x] PD03 — Add PairDist to CMake with help, version and input checks.
  Reuse the three molecule sources from TraceCore. Support one-based
  `--frames` selections such as `100`, `1,25,50`, `100-500`, `100-500:10`
  and combinations. Default to `all`. Count each selected frame once.
  Test invalid and unavailable selections and distinguish frame numbers
  from LAMMPS timesteps. See [selection rules](docs/PairDist.md#frame-selection)
  and [checks](TESTING.md#pd03-standalone-executable-and-frame-selection).

### PD04 Reference pair counting

- [x] PD04 — Implement a single-frame reference calculation for R(r), g(r)
  and G(r) from one histogram. Visit each distinct unordered atom pair once,
  account for both directions and exclude self-pairs. Use minimum-image
  distances in fully periodic orthorhombic cells. Validate `--bin-width`
  and `--rmax` and reject unsupported cells or cutoffs exceeding half the
  shortest box length in any selected frame. Verify the PD01 cases.
  See [per-frame totals](docs/PairDist.md#per-frame-totals) and
  [regression checks](TESTING.md#pd04-reference-pair-counting).

### PD05 Intramolecular and intermolecular contributions

- [x] PD05 — Classify pairs by equality of fixed topology molecule IDs.
  Normalize both contributions using the same total density. Assign the
  uniform background subtraction in G(r) to the intermolecular term alone.
  Verify that the components sum to the total in every bin for all three
  functions and all three assignment methods.
  See [component checks](TESTING.md#pd05-molecular-components).

### PD06 Frame averaging and output

- [x] PD06 — Normalize each frame using its own volume before averaging
  each function and component equally over selected frames. Write a text
  table with radius and nine distribution columns, input and selection
  metadata, frame count and conventions. Support optional per-frame output.
  Compare against independent single-frame runs with changing cell volumes.
  See [averaging checks](TESTING.md#pd06-frame-averaging-and-output).

### PD07 Periodic grid acceleration

- [x] PD07 — Use periodic cell lists to restrict the pair search to nearby
  bins. Check wrapped neighbors and cutoff boundaries for omissions and
  duplicates. Match PD04 pair counts exactly and measure elapsed time on
  representative systems. See [checks and timings](TESTING.md#pd07-periodic-grid-acceleration).

### PD08 Concurrent frame processing

- [x] PD08 — Queue selected frames as they load. Bound in-flight snapshots,
  keep histograms private to workers and accumulate results in frame order.
  Release completed snapshots and drain jobs on error. Check reproducibility
  with one and four workers and deliberately reordered completion.
  See [worker checks](TESTING.md#pd08-concurrent-frame-processing).

### PD09 Atom-type partial distributions

- [x] PD09 — Group pairs by unordered LAMMPS atom types, including like
  and unlike types. Report total, intra- and intermolecular partials for
  R(r), g(r) and G(r). Specify how each partial contributes to the overall
  normalization and background. Test reconstruction of the all-atom curves
  with unequal type populations and unchanged unit weights.
  See [partial checks](TESTING.md#pd09-atom-type-partials).

### PD10 Independent validation and documentation

- [x] PD10 — Compare total curves with Debyer on equivalent unit-weight
  snapshots using matched periodic geometry, binning and density. Validate
  components and partials against independent pair counts. Exercise PIB and
  BigTest, record tolerances and investigate discrepancies. Add small
  self-contained CI cases. Document usage, equations, averaging, limitations
  and validation results in help, README, API documentation and TESTING.
  See [PD10 results](TESTING.md#pd10-independent-pairdist-validation).

### PD11 PairDist atom-type selection

- [x] PD11 — Add mutually exclusive `--include-types 1,3,4`
  and `--exclude-types 2,5` options using LAMMPS data-file atom type IDs.
  Preserve all-atom output when neither option is given. Validate the full
  trajectory and determine molecule membership from the complete topology.
  Filter atoms before building each periodic grid. Excluding a connecting
  atom must leave the original molecule assignments intact.
  Use the retained population and original frame volume for density,
  normalization and G(r) background shares. Keep unit weights and restrict
  `--type-partials` to retained types. Document the options and test malformed
  lists, conflicting flags and empty selections. Check equivalent include
  and exclude lists against independent counts and rescaled PD09 partials
  for all nine columns, both per frame and averaged over changing volumes.
  See [type selection checks](TESTING.md#pd11-atom-type-selection).

### PD12 PairDist worker scaling and performance benchmarking

- [x] PD12 — Measure end-to-end PairDist wall time as the worker count
  increases. Keep the algorithms, reader and worker behavior unchanged.
  1. Use one Release build and the [PD07 topology and molecule files](TESTING.md#pd07-periodic-grid-acceleration).
     Process all frames of the 501-frame PIB `dump-000000.lammpstrj.xz`
     and BigTest `S0002-nve-fixed2.lammpstrj.gz`. Verify frame counts.
     Use all atoms, mean output and `--bin-width 0.1 --rmax 10` throughout.
  2. Test 1, 2, 4 and 8 workers where CPU allocation permits. Set
     `SLURM_CPUS_PER_TASK` and verify the actual worker count. Record CPU
     affinity, storage location, compression and any skipped configurations.
  3. Run three timed trials per dataset and worker count, one process at
     a time. Vary worker-count order between rounds. Include startup,
     reading, calculation and output. Require successful exits and compare
     each stdout file byte for byte with that dataset's one-worker reference.
     Preserve all attempts and explain any exclusions.
  4. Record commands, individual times and median wall times in TESTING.md.
     For each dataset, report speedup `T1 / Tp` and parallel efficiency
     `100 × T1 / (p × Tp)` percent using median times at 1 and p workers.
     Identify where additional workers stop improving elapsed time, if observed.

All 18 trials passed. See [PD12 results](TESTING.md#pd12-pairdist-worker-scaling).

### PD13 PairDist plots

- [x] Compare up to three runs in aligned total, intra and inter panels.
  Overlay only intra and inter for a single run. Use solid lines, editable filenames
  and ticks inward on all sides. See the [plot checks](TESTING.md#pd13-pairdist-plots).

## PairDist release preparation

M24 supports 3.2.0 under the [versioning policy](MAINTENANCE.md#versioning-and-release-preparation).
Each local merge, tag creation, push dry run,
push and GitHub release requires separate approval.

### M24 Code review and backward compatibility

- [x] M24 — Review changes since `v3.1.0` before finalizing the version.
  1. Review the LAMMPS reader, shared periodic grid and worker dispatch.
     Check frame ownership, memory lifetime, ordered results, error reporting
     and draining pending jobs on failure.
  2. Compare existing CLI behavior and numerical results with `v3.1.0`.
     Include legacy defaults and seeded FreeVolume calculations.
  3. Review PairDist implementation provenance and Debyer attribution for
     mathematical definitions and validation. Record findings, resolve
     regressions and reassess the version if compatibility changes.

[M24 checks](TESTING.md#m24-compatibility-review) found no migration
requirement for the four existing executables.

### M25 Version and release documentation

- [x] M25 — Prepare the 3.2.0 candidate after M24.
  1. Update the top-level CMake project version, regenerate the configuration
     header and Doxygen version, and verify all five `--version` reports.
  2. Consolidate the changelog and align the README, CLI help and API manuals.
     Draft `RELEASE_NOTES_3.2.0.md` covering PairDist conventions, limitations,
     validation, measured scaling and any migration guidance from M24.

Local `master` includes M24 at `99c2be0`. The [3.2.0 draft](RELEASE_NOTES_3.2.0.md)
and [M25 checks](TESTING.md#m25-version-and-release-documentation) are ready for review.

### M26 Clean build and final regression testing

- [x] M26 — Test the exact candidate in an [isolated clone](TESTING.md#m21-clean-build-and-regression-testing).
  1. Build Release from scratch. Run `bash tests/ci.sh "$B"`, verify TraceCore
     linkage and version reports, check HTML and LaTeX and build the PDF manual.
  2. Compare TraceHBonds bonds, chains and lifetimes, TraceHBondsLegacy
     behavior, seeded FreeVolume cell and pocket results, and MolAssign maps,
     rewrites and subsets against 3.1.0. Check one and four workers where applicable.
  3. Repeat PairDist [reference comparisons](TESTING.md#pd10-independent-pairdist-validation),
     molecular components, type partials, filters and one-/four-worker output
     checks. Reuse [PD12 timings](TESTING.md#pd12-pairdist-worker-scaling)
     unless calculation or threading code changes.
  4. Record the tested commit, environment, commands, results and limitations.
     Revalidate a revised candidate before tagging.

Local `master` includes M25 at `a0c8790`. This candidate passed the
[M26 checks](TESTING.md#m26-clean-build-and-final-regression-testing).

### M27 Publication audit and signed tag

- [x] M27 — Audit all outgoing revisions and prepare the local release tag.
  1. Verify remote refs and outgoing commit signatures. Inspect intermediate
     revisions for datasets, binaries, secrets and machine-specific paths.
     Account for changes since M26 and resolve blockers.
  2. Present the tested commit and results for tag approval. Once approved,
     create the GPG-signed annotated `v3.2.0` tag, verify its signature and
     confirm it resolves to the exact M26-tested commit.

Local `master` includes M26 at `acf4282`. The [publication audit](TESTING.md#m27-publication-audit)
passed through that commit. The verified local signed tag `v3.2.0`
points to the M26-tested commit `a0c8790`.

### M28 Controlled publication and GitHub release

- [x] M28 — Publish only the approved branch and tag.
  1. Refresh the [publication audit](TESTING.md#m23-publication-audit)
     through final local `master` and the tag. After dry-run approval, review
     an atomic push dry run using explicit refspecs for `master` and `v3.2.0`
     with `--no-follow-tags`. Repeat the audit if either ref changes.
  2. After push approval, push those same refs atomically. Verify the remote
     branch, tag object and peeled commit. Confirm hosted CI passes for both refs.
  3. After release approval, publish a source-only release using the reviewed
     notes and verified tag. Check the release page and links, compare both
     source archives with the tagged tree, and record the URL and results.

Local `master` includes M27 at `5fe0447`. The [M28 audit](TESTING.md#m28-publication-audit)
passed for that commit and the signed release tag.

**CI exception.** The original tag run failed the Doxygen manual link
check. [Hosted CI](TESTING.md#m28-atomic-push-and-hosted-ci) passed on
corrected `master` at `637d550`. Publication was approved with the signed
tag unchanged. [Release verification](TESTING.md#m28-release-verification)
passed on 25 December 2026.

## Scheduled work after M28

### R21 Compiler warning investigation

- [x] R21 — Investigate the [Release compiler warnings](TESTING.md#m25-version-and-release-documentation).
  Reproduce them in a clean build and check for additional warnings.
  Test repeated inclusion of `src/sizehistPrint.h` with its mismatched
  guard macros. Trace ownership through callers of `DeleteVectorPointers`
  in `src/deleteVectorPointers.cpp`. Determine whether ignoring the
  `std::remove_if` result on a copied vector affects cleanup or leaves
  dangling pointers in use. Record the impact and propose focused fixes
  and regression tests without suppressing diagnostics.

[R21 results](TESTING.md#r21-compiler-warning-investigation) confirmed both
warnings and a separate legacy leak. Keep the four follow-ups independently
reviewable. Preserve the C++ dialect, optimization flags, algorithms,
numerical results and threading behavior throughout.

### R21a Histogram header guard

- [x] R21a — Use `TRACEHBONDS_SIZEHISTPRINT_H` consistently in
  `src/sizehistPrint.h`. Repeat the [double inclusion test](TESTING.md#header-guard).
  Require a warning-free syntax check and exactly one preprocessed
  declaration of each histogram function. Verify the Release build
  no longer emits the header guard warning.

[R21a checks](TESTING.md#r21a-histogram-header-guard) passed with both
compilers for the probe and GCC for the full Linux CI suite.

### R21b Pointer cleanup

- [x] R21b — Pass the owning vector to `DeleteVectorPointers` by reference,
  delete each pointee in a loop and clear the vector. Consolidate the
  declarations in `src/deleteVectorPointers.h`, update all seven explicit
  instantiations and remove the obsolete predicate and redundant clears.
  Keep hydrogen-bond duplicate filtering separate.
  Run the [ownership checks](TESTING.md#pointer-ownership) with the updated
  expectation that the caller's vector is empty. Cover all seven types,
  null entries, empty vectors, repeated cleanup and exactly one destructor
  call per object. Run Linux CI and sanitizer checks on valid and malformed
  inputs. Confirm the ignored-result warnings are gone.

[R21b checks](TESTING.md#r21b-pointer-cleanup) passed for all seven types.
The Release build emitted no compiler warnings.

### R21c Legacy topology leak

- [x] R21c — Centralize topology cleanup in a private helper in
  `src/TraceHBonds.cpp`. Release bonds, molecules and atoms in that order
  at all four cleanup sites in `doArcFile`, including the early return
  when no calculation is selected. Preserve worker completion barriers.
  Repeat both [legacy leak probes](TESTING.md#separate-legacy-leak) and
  require no reported leaks. Check successful runs and input failures
  for unchanged output and ordinary exit status.

Both [R21c leak probes](TESTING.md#r21c-legacy-topology-leak) passed.
Six ordinary cases matched R21b, including failures at each cleanup stage.

### R21d Boost discovery

- [x] R21d — Prefer Boost package configuration and link TraceCore publicly
  to `Boost::iostreams` in `src/CMakeLists.txt`. Preserve CMake 3.10
  support and test a fallback where older installations require it.
  Verify fresh Release builds locally and on Ubuntu 24.04, all five
  executables, compressed input support and [Linux CI](TESTING.md#m16-linux-ci).
  Before R22, require a clean local Release build with no compiler warnings
  and no CMP0167 configuration warning, without suppressing diagnostics.

All five [R21d builds](TESTING.md#r21d-boost-discovery) passed Linux CI.
Both local CMake 4.3.6 builds were warning-free.

### R22 Shared code audit

- [x] R22 — Audit similar code in two or more executables for possible reuse
  through TraceCore. Compare CLI parsing, validation, topology setup,
  frame selection and output handling. Cite files and functions, identify
  intentional differences (including legacy behavior), and recommend
  what to share or keep local and why. Propose small follow-up changes
  with regression checks for each affected executable. Keep the audit
  separate from implementation.

The [R22 audit](docs/SharedCodeAudit.md) recommends sharing PairDist's
selection rules first. R24 and R25 follow R26. No implementation changed.

### R23 Frame selection for FreeVolume and TraceHBonds

- [x] R23 — Reuse [PairDist frame selection](docs/PairDist.md#frame-selection)
  in dedicated FreeVolume and TraceHBonds. Use one-based file positions.
  Preserve all-frame defaults and the legacy CLI.
  1. Allow disjoint selections for independent analyses. Preserve original
     frame numbers and validate skipped frames. Cover lists, ranges, strides,
     overlaps and unavailable frames using the [PD03 checks](TESTING.md#pd03-standalone-executable-and-frame-selection).
  2. For lifetime analysis, require all frames or one contiguous selection.
     Accept `100-500` and adjacent ranges. Reject gaps such as `1-5,7-10`
     before dispatch with a clear error and nonzero exit. Gaps can hide
     bond breaks and distort lag times. Use the first selected frame as
     the [lifetime origin](TESTING.md#r03-lifetime-indexing).
  3. Update help and examples. Test LAMMPS in both tools and CAR/ARC in
     TraceHBonds with one and four workers. Check that omitting `--frames`
     preserves existing results.

[R23 checks](TESTING.md#r23-frame-selection) cover the shared TraceCore parser,
LAMMPS FreeVolume, LAMMPS TraceHBonds and CAR/ARC TraceHBonds, including
the pre-dispatch lifetime check and original output numbering.

### FV17 Single JSON file for a FreeVolume trajectory

- [x] FV17 — Add opt-in JSON output for dedicated FreeVolume with the
  option `--json FILE`. Include every selected frame in one file,
  defaulting to the full trajectory.
  1. Write a single JSON array with one object per frame. Include the
     one-based frame number, cell geometry, probe radius, fractional free
     volume, sampling counts, stopping rule and convergence status. Reuse
     the field names and units from `saveFreeVolume` in src/freeVolume.cpp.
  2. Support whole-cell output without grouping. With `--analyze-pockets`,
     include the existing pocket data in each frame object and suppress
     separate per-frame files when the combined output is requested.
     Preserve stdout, existing behavior without the option and the legacy CLI.
  3. Keep workers processing frames as they load. Handle out-of-order
     completion without interleaved writes or retaining all frames in RAM.
     Report read and write failures and prevent incomplete output from
     appearing to be a complete trajectory.
  4. Update help and examples. Parse multi-frame results with one and four
     workers, check each selected frame occurs exactly once
     with its original number and compare seeded results
     by frame ID against stdout and the existing pocket JSON. Cover capped
     estimates, zero hits and failed reads and writes.

[FV17 checks](TESTING.md#fv17-trajectory-json) cover whole cells, pockets,
original numbering, failed reads and failed writes. Each run needs a
fresh destination. Array order follows worker completion.

### FV18 Compressed FreeVolume trajectory JSON

- [x] FV18 — Extend [FV17](#fv17-single-json-file-for-a-freevolume-trajectory)
  to compress dedicated FreeVolume `--json FILE` output by filename suffix.
  1. Support `.json.gz`, `.json.bz2` and `.json.xz` using Boost.Iostreams and
     existing compression libraries. Recommend gzip for general use.
     Preserve plain `.json`, per-frame pocket files and other executables.
  2. Stream complete frame objects through one compressor as workers finish.
     Keep original frame numbers, bounded memory and overlapping input
     and analysis. Avoid an uncompressed intermediate file.
  3. Publish only after successful input, worker completion, compressor
     finalization and file close. Preserve existing destinations and clean
     up temporary files on failure.
  4. Extend the [FV17 checks](TESTING.md#fv17-trajectory-json). Decompress
     each format and compare seeded JSON by frame ID with plain output for
     whole cells and pockets, all and selected frames, and one and four
     workers. Exercise read, write and finalization failures.
  5. Update help and examples. Record file sizes and elapsed time against
     plain JSON on the same PIB input for each format.

[FV18 validation](TESTING.md#fv18-compressed-trajectory-json) covers codec
availability, read and write failures, and 24 seeded PIB runs.

### FV19 Zstd JSON output

- [x] FV19 — Add optional Zstd compression for FreeVolume `--json results.json.zst`.
  1. Detect usable Zstd support in CMake. Keep builds without it working
     and reject a requested `.zst` output clearly without creating a file.
  2. Use the default compression level and the FV18 streaming writer.
     Preserve existing formats, worker behavior and publication safeguards.
  3. Extend the [FV18 checks](TESTING.md#fv18-compressed-trajectory-json).
     Independently decompress and compare seeded cells and pockets by frame
     ID for all and selected frames with one and four workers. Test read,
     write and finalization failures.
  4. Update help and examples. Repeat the two-frame PIB comparison against
     plain JSON, gzip, bzip2 and XZ for file size and elapsed time.

[FV19 checks](TESTING.md#fv19-zstd-json-output) cover enabled and disabled
builds, failure handling and 30 seeded PIB trials.

### R26 Shared Zstd input

- [x] R26 — Reuse FV19's optional Zstd detection in TraceCore's shared reader.
  1. Recognize Zstd by file signature regardless of filename. Stream input
     through `openfile` and check completion in `completeInputStream`.
     Diagnose unsupported Zstd input clearly when built without the codec.
  2. Compare compressed and plain LAMMPS and CAR/ARC fixtures across the
     tools that use the shared reader. Retest the existing input formats.
  3. Test corrupt and truncated streams, including truncation after the last
     complete trajectory frame. Preserve [reader diagnostics](TESTING.md#r17-reader-errors),
     [exit status](TESTING.md#r18-reader-exit-status) and worker draining.
     Document optional dependencies and supported inputs.

[R26 validation](TESTING.md#r26-shared-zstd-input) covers all five tools,
decoder completion, disabled builds and a seeded PIB comparison.

### R24 Molecule source validation

- [x] R24 — Share [source validation](docs/SharedCodeAudit.md#proposed-changes-and-regression-gates)
  in TraceCore. Keep option letters, help and diagnostics with each CLI.
  1. Start with MolAssign and PairDist. Validate the source kind and
     optional filename. Reject missing, empty, repeated and mixed sources.
  2. Adopt the helper for dedicated LAMMPS analyses where compatible.
     Preserve CAR/ARC, legacy row grouping and existing option prefixes.
  3. Run molecule ID, MolAssign, PD03, FreeVolume exclusion, help and
     version checks across the five tools. Compare errors and exit codes.

[R24 validation](TESTING.md#r24-molecule-source-validation) covers CLI compatibility,
legacy range selection and concurrent reader diagnostics.

### R25 Topology cleanup

- [x] R25 — Consolidate [topology cleanup](docs/SharedCodeAudit.md#proposed-changes-and-regression-gates)
  for the three owning vectors of atoms, molecules and bonds in TraceCore.
  1. Preserve deletion order and each caller's cleanup point. Keep broader
     ownership changes separate.
  2. Repeat pointer cleanup and [legacy leak checks](TESTING.md#r21c-legacy-topology-leak).
     Run all five tools under sanitizers with valid and malformed input.
  3. Include a missing radius, ARC failure, PairDist failure with queued
     jobs and MolAssign map output after cleanup. Check outputs and exits.

[R25 checks](TESTING.md#r25-topology-cleanup) cover partial setup,
worker failures, leak detection and map output after cleanup.

## CLI usability

UX01 through UX07 cover all nine findings. The review using the [CLI rubric](UX_REVIEW.md)
at `ed7cd98` compared all five tools with `v3.2.0`. Finding numbers below
refer to that review. Preserve scientific results for valid inputs, worker
concurrency and Legacy behavior. Add focused regression tests at each step.

### UX01 TraceHBonds argument validation

- [x] UX01 — Reject missing or malformed cutoffs and stray arguments in
  dedicated TraceHBonds before worker startup (findings UX01 and UX02).
  1. Require explicit `-r` and `-a`. Check the entire token, finiteness and
     physical range. Report the option, offending value and expected units.
  2. Reject `-r 2,5`, `-a oops` and `--frames 2 5` with status 1.
     Verify `--frames 2,5` produces list labels 1 and 4.
  3. Compare valid ARC and LAMMPS runs, including successful zero-bond
     cases. Keep lifetime selections contiguous.

[UX01 checks](TESTING.md#ux01-tracehbonds-argument-validation) cover both input
formats, Legacy compatibility and comparisons with the pre-UX01 build.

### UX02 Output failure reporting

- [x] UX02 — Propagate TraceHBonds and FreeVolume output failures to
  the process exit status (finding UX03).
  1. Validate required output arguments before calculation. Check file
     creation, writes and closure. Report the path and frame when applicable.
  2. Drain queued jobs and return 1 for incomplete output. Test a missing
     parent directory, a blocked per-frame JSON path and a failed write.
     Preserve successful zero-bond runs that legitimately omit a list.

[UX02 checks](TESTING.md#ux02-output-failure-reporting) cover blocked paths,
short writes, frame completion, zero bonds and comparisons with UX01.

### UX03 Output collisions and partial results

- [x] UX03 — Protect existing results across dedicated tools and document
  migration for scripts that reuse filenames (findings UX04 and UX07).
  1. Reject collisions by default. Define explicit `--overwrite` behavior
     for replaceable results. Protect inputs and flag stale files when a
     zero-result rerun produces no replacement.
  2. Preflight all MolAssign destinations before rewriting. Retain exclusive
     creation and identify partial outputs after later failures.
  3. Test sentinel preservation, intentional replacement, zero-bond reruns,
     conflicts at each destination and failures after output begins.

See [migration guidance](README.md#reusing-output-paths) and
[UX03 checks](TESTING.md#ux03-output-collisions-and-partial-results).

### UX04 Required filename arguments

- [x] UX04 — Detect recognized options consumed as missing filenames
  across dedicated tools (finding UX05). Name the option missing its value.
  1. Reject FreeVolume `--json --analyze-pockets` without creating a file.
     Verify `--json results.json --analyze-pockets` includes pockets.
  2. Cover filenames with spaces, compression suffixes and explicit paths
     such as `./--analyze-pockets`.

[UX04 checks](TESTING.md#ux04-required-filename-arguments) cover each parser,
including literal filenames and the unchanged Legacy path.

### UX05 FreeVolume worker messages

- [x] UX05 — Publish complete frame summaries without interleaving worker
  messages (finding UX06). Distinguish whole-cell FFV percentages from
  integrated pocket-volume fractions.
  1. Preserve asynchronous frame completion and overlap with trajectory I/O.
  2. Stress one and four workers repeatedly. Check message boundaries,
     warnings and seeded JSON results by frame, including capped estimates.

[UX05 checks](TESTING.md#ux05-freevolume-worker-messages) cover merged
console streams, warning counts, units and seeded JSON comparisons.

### UX06 Help and migration examples

- [x] UX06 — Make shared help examples directly runnable and correct
  Legacy ARC guidance (findings UX08 and UX09).
  1. Keep prose wrapping and use shell continuations for multiline commands.
     Add a PairDist calculation and show migration from both Legacy modes
     with the required inputs, including the full ARC filename.
  2. Exercise examples on synthetic fixtures from 80-column terminal and
     redirected help. Preserve help streams and exit codes.
  See [UX06 checks](TESTING.md#ux06-help-and-migration-examples).

### UX07 Cross-executable CLI regression suite

- [x] UX07 — Consolidate the focused checks for all nine findings into
  a repeatable suite for all five executables and reconcile documentation.
  1. Run synthetic success, failure and recovery cases in clean directories.
     Verify stdout, stderr, exit status, file effects, frame identities,
     JSON schemas, PairDist numeric output and Legacy compatibility.
  2. Check standalone `--version` and verbose `--v`. Run Release CI and
     compare help, README, migration guidance and testing instructions
     with observed behavior. Record remaining gaps against the review.

[UX07 checks](TESTING.md#ux07-cross-executable-cli-regression-suite) map
the nine findings to the standalone suite and document remaining limitations.

### UX08 LAMMPS molecule count and source option naming

- [x] UX08 — [Report](TESTING.md#ux08-lammps-molecule-totals) the total number of distinct molecules once after
  successful topology assignment in TraceHBonds, FreeVolume, PairDist
  and MolAssign. Cover `--molecules FILE` (`-m`), `--use-molecule-ids`
  and `--molecules-from-bonds`.
  1. Count the complete topology before selections. Merge repeated range
     IDs, count each zero-ID atom after assignment and include isolated
     atoms in bond mode. Keep the summary visible without verbose mode
     on stderr so machine-readable stdout stays unchanged.
  2. Use `--molecules-from-file FILE`, `--molecules-from-ids` and
     `--molecules-from-bonds` as the preferred spellings. Retain
     `--molecules FILE`, `-m FILE` and `--use-molecule-ids` as aliases.
     Check missing filenames and review [option prefix compatibility](TESTING.md#m19-compatibility-review).
  3. Check all sources across the four tools, including sparse IDs,
     multiple frames, invalid inputs and exactly one source per run.
     Update shared help, examples and the CLI regression suite.

## Release plan for 4.0.0

Retire TraceHBondsLegacy in 4.0.0. Keep the signed [v3.2.0 release](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.2.0)
at `a0c8790` as the final published version containing the combined tool.
Preserve Git history, historical tests and release records. Run M29 through
M35 in order, merging each approved milestone before starting the next.

### M29 Compatibility audit and Legacy dependencies

- [x] M29 — Establish a reproducible baseline before removing the combined tool.
  1. Compare current commands with v3.2.0. Record affected scripts, defaults,
     exit statuses, output collisions and scientific differences. Document
     the known Legacy crash on incomplete molecule assignments.
  2. Trace the build, entry points, readers, workers, shared state, tests,
     CI and manuals. Identify callers of each proposed removal. Distinguish
     Legacy-only behavior from features still used by the four dedicated tools.
  3. Record the pre-removal commit, build settings, fixtures, seeded outputs
     and timings for M32. Keep the five-tool build working through this audit.

The [M29 audit](docs/LegacyRetirement.md) identifies the affected callers,
migration risks and test dependencies. The [five-tool baseline](TESTING.md#m29-compatibility-and-retirement-baseline)
records the tagged comparison and M32 replay procedure.

### M30 Remove the TraceHBondsLegacy executable and build target

- [x] M30 — Remove the entry point, CMake target and any packaging references.
  1. Update active CI, linkage, version and CLI checks, agent instructions
     and current build documentation for TraceHBonds, FreeVolume, MolAssign
     and PairDist. Retain historical reproduction instructions.
  2. Verify a fresh build produces the four tools linked to TraceCore and
     passes Linux CI. Leave internal cleanup for M31.

See [M30 results](TESTING.md#m30-four-tool-build) for the linkage and regression checks.

### M31 Remove Legacy-only code from TraceCore

- [x] M31 — Use the M29 inventory to remove obsolete dispatch, parsing,
  reader and calculation paths in reviewable steps.
  1. Preserve dedicated FreeVolume's default `--cell-stopping legacy`,
     confidence mode and explicit radii. Retain history needed by hydrogen
     bond analyses and preserve frame identity, I/O overlap and barriers.
  2. Check remaining callers and regression coverage after each removal.
     Keep algorithms, precision, sampling and worker behavior unchanged.

See [M31 results](TESTING.md#m31-tracecore-cleanup) for the incremental and baseline checks.

### M32 Clean build, numerical regression and performance checks

- [x] M32 — Compare a fresh Release build with the M29 dedicated-tool baseline.
  1. Run Linux CI and compare ARC and LAMMPS bonds, chains and lifetimes,
     seeded FreeVolume cell and pocket results by frame, MolAssign maps
     and rewrites, and PairDist tables. Use one and four workers where supported.
  2. Repeat representative timings with matching inputs and settings.
     Record variation, failed runs and exclusions. Investigate unexplained
     numerical changes or slowdowns before advancing.

See [M32 results](TESTING.md#m32-dedicated-tool-regression) for comparisons and timing variation.

### M33 Version 4.0.0 and migration documentation

- [x] M33 — Set the CMake project version to 4.0.0. Update help, README,
  changelog, manuals and release notes.
  1. Show both migration paths, required cutoffs, radii, output protection
     and error handling. Explain periodic angles and sampling differences.
     Point researchers reproducing historical results to their original
     revision and document how to build v3.2.0 separately.
  2. Reconfigure and rebuild from a clean checkout. Verify all four versions,
     CLI examples, Release CI, HTML and PDF manuals. Repeat affected M32
     comparisons and identify the exact tested release commit.

See the [tested candidate and M33 results](TESTING.md#m33-version-400-and-migration-documentation).

### M34 Publication audit and signed tag

- [x] M34 — Verify remote refs and outgoing signatures. Review all outgoing
  revisions for secrets, datasets, binaries and local paths. Resolve blockers
  and account for changes since M33.
  1. Present the tested commit and results for separate tag approval.
  2. Once approved, create and verify the local GPG-signed annotated
     `v4.0.0` tag. Confirm its peeled commit matches the tested revision
     and the signed `v3.2.0` tag remains unchanged.

### M35 Controlled publication and GitHub release

- [x] M35 — Refresh the audit through final local `master` and `v4.0.0`.
  1. After dry-run approval, review an atomic push dry run with explicit
     refspecs for only those two refs and `--no-follow-tags`. Recheck any changes.
  2. After separate push approval, push those refs atomically. Verify the
     remote branch, tag object, peeled commit and hosted CI for both refs.
     The push and verification succeeded. Both refs failed the manual
     check. The follow-up run passed on `master` with the signed tag unchanged.
  3. After separate release approval, publish the source-only GitHub release.
     Verify the notes, migration links and both source archives against the
     tagged tree. Record the release URL and results.

## Decisions and deferred work

Both dedicated CLIs share input and verbosity options. Reject incompatible
options with a nonzero exit and direct users to the appropriate executable.
Existing per-frame FreeVolume filenames remain fixed. Legacy-specific fixes
and changes to historical exit codes, seeding and numerical parameters are
outside the retirement plan.

Blender rendering checks passed for [hydrogen-bond chains](TESTING.md#bl06-blender-workflow)
and [FreeVolume pockets](TESTING.md#bl13-blender-5-cleanup). The project
has retired POV-Ray support and no longer requires POV-Ray render checks.

Unscheduled work and open decisions include the following.

- Support builds without pthreads and free-volume calculations on CAR/ARC input.
- Verify Windows builds and serial fallback.
- Validate pocket resolution and sampling density beyond the FV08 study.
