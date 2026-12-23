# Executable split roadmap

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

- [ ] M08 — Add a free-volume CLI. Compare with TraceHBonds --freevolume.

### Remaining milestones

- [ ] M09 — Add a hydrogen-bond CLI. Compare individual modes, --all and
  output modifiers. Verify all three executables link the same library.
- [ ] M10 — Repeat the full matrix and timings, investigate deviations and
  update user documentation with verified invocations and limitations.

## Proposed and deferred

M07 uses TraceCore for the library. FreeVolume and HydrogenBonds remain
proposed names. Decide how the dedicated CLIs handle conflicting options
before M08.

Track separately the retained-coordinate concurrency risk, temporary LAMMPS
ID indexing, lifetime frame-zero assumptions, unused free-volume HB allocations,
reader error propagation, non-pthread support, CAR free-volume support and
the misleading empty-bond diagnostic. Changes to random seeding or numerical
parameters require a separate decision.
