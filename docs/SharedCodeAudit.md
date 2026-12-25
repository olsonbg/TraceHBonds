# R22 shared code audit

Reviewed local `master` at `8c3bdcd`. This is a design review. No CLI,
reader, output format or worker behavior changed.

**First recommendation for R23** — Move PairDist's frame rules into
TraceCore and test them with PairDist alone. Then add selection to the
two dedicated analysis tools. Keep the existing reader and worker paths.
They already overlap reading with calculation, and only some results
need ordered processing.

## What is already shared

[The build](../src/CMakeLists.txt) links all five executables privately
to the same static TraceCore target. Code in CommandLine.cpp and
TraceHBonds.cpp is already in the library. Moving it between files alone
would not increase reuse.

| Entry point | Validation and setup | Processing and output |
| --- | --- | --- |
| [TraceHBonds](../src/main.cpp) | `main` selects HydrogenBonds. Requires an analysis mode, hydrogen and acceptor types. Uses periodic angles. | LAMMPS or CAR/ARC. Workers return bonds. The coordinator starts postprocessing after collection. |
| [FreeVolume](../src/freeVolumeMain.cpp) | `main` selects FreeVolume. Requires LAMMPS and an explicit radii file. | Workers report cell results. Only `--analyze-pockets` requests grouping and per-frame JSON. A failed trajectory can leave partial results. |
| TraceHBondsLegacy (`src/legacyMain.cpp` at `8c3bdcd`) | `main` selects Combined. Preserves range-file membership, historical angle handling and built-in LAMMPS radii. | LAMMPS dispatches volume jobs when that flag is set. CAR/ARC dispatches hydrogen bonds only. A validated no-mode invocation can stop after topology setup. |
| [MolAssign](../src/molAssignMain.cpp) | Its own `main` requires at least one output. Trajectory input and output must be paired. | Map or data operations need no trajectory. Optional trajectory rewriting is synchronous. No worker pool. |
| [PairDist](../src/pairDistMain.cpp) | Its own `main` requires a trajectory. Width and cutoff must occur together. | `selectFrames` validates and counts without workers when both are omitted. Calculations retire jobs in selected file order and write tables to stdout. |

### CLI and validation

[CommandLine.cpp](../src/CommandLine.cpp) shares `RunCommandLine`,
`ParseCommandLine`, `FreeVolumeOption` and `ValidateCommandLine` across
the first three entries as applicable. Preserve the mode-specific
`getopt_long` tables, including their null terminators and the dedicated
`--molecule` aliases. Combined stops before the new molecule options.
Only Combined converts a returned `doArcFile` failure to success. Parse
and validation failures can still exit nonzero.

MolAssign and PairDist repeat source counting and choice in their
`main` switches. Together with the dedicated modes they require exactly
one source for LAMMPS. TraceHBonds must still accept a CAR/ARC invocation
without one. [ReadLAMMPS.h](../src/ReadLAMMPS.h) already defines
`LammpsMoleculeSource`. [help.cpp](../src/help.cpp) already provides
`HelpMoleculeSources`, `HelpOption` and `HelpIndented`. Keep the option
tables and tool-specific diagnostics local. A universal parser would
couple unrelated short options, prefixes and validation order.

Keep these apparent duplicates separate.

- PairDist's `positive` and `TypeFilter::parse` reject zero. MolAssign's
  `readID` and `selectMolecules` permit literal zero from a range file
  and require every requested ID to exist. Its `main` rejects exporting
  a retained zero label to data where zero would change its meaning.
  The file-token `readID` in [ReadLAMMPS.cpp](../src/ReadLAMMPS.cpp)
  requires whitespace or end of input after an ID.
- PairDist's `lengthOption` parses with `strtold` and checks double
  representability. FreeVolume parses a double probe radius, warns
  outside the suggested range and separately bounds integer sample
  counts. Preserve precision, accepted syntax and warning thresholds.
- The three standalone version checks are short. Keep `--version`
  outside long-option matching so `--v` continues to mean verbose.

### Topology, lifetime and ownership

[TraceHBonds.cpp](../src/TraceHBonds.cpp) uses `doArcFile` and
`prepareTopology`. CAR/ARC needs `ConnectionsMDF` in
[ReadCarMdf.cpp](../src/ReadCarMdf.cpp). The LAMMPS paths converge on
`ReadLAMMPSConnections` in [ReadLAMMPS.cpp](../src/ReadLAMMPS.cpp).
It calls `ReadLAMMPSData`, `assignMolecules` and
`ReadLAMMPSBondsToMolecule`. Preserve that single implementation.

- Dedicated range rows with the same ID share a molecule. Legacy creates
  one per row. Data IDs come from topology, with zero IDs assigned unused
  positive labels. `numberComponents` handles bonded connectivity.
- PairDist requests a numeric map and aligns it with snapshot slots.
  MolAssign also requests atom line numbers for data output. The analysis
  path needs atom pointers, optional donor/acceptor selections and the
  index. Avoid imposing map or line-number storage on every caller.
- `releaseTopology` and the two standalone mains repeat the same deletion
  order through [DeleteVectorPointers](../src/deleteVectorPointers.cpp).
  Bonds, molecules and atoms own distinct allocations. Selections, index
  entries and workers borrow pointers. The numeric map survives deletion
  for MolAssign's final `writeMap`. A shared cleanup helper must tolerate
  partial setup and must never run while jobs can still access the data.

### Frame reading and dispatch

`ReadLAMMPSFrames` and `ReadLAMMPSPositions` use the same `streamFrames`
and `ReadLAMMPSFrame` in [ReadLAMMPS.cpp](../src/ReadLAMMPS.cpp).
PairDist requires explicit periodic orthorhombic bounds. Existing analysis
accepts unspecified boundaries. Preserve both policies and the
topology-ordered duplicate check. MolAssign's `RewriteLAMMPSTrajectory`
and `rewrite` in [RewriteLAMMPS.cpp](../src/RewriteLAMMPS.cpp) validate
IDs with frame stamps, including excluded rows, and preserve raw tokens
and line endings. A coordinate snapshot cannot reproduce that input.
Keep [openfile and completeInputStream](../src/OpenFile.cpp) shared.

[WorkerThreads.cpp](../src/WorkerThreads.cpp) defines the process queues,
`WorkerPool` and `MyThread::run`. [flags.cpp](../src/flags.cpp) defines
`THB_VERBOSE`. Avoid a second pool or independent consumer of the same
completion queue. The consumers assume different job types.

- `dispatchReader` queues an analysis reader. `ReadLAMMPSPositions` and
  `PositionsCAR` publish complete snapshots while reading continues.
  Only the reader appends history. `collectFrames` releases snapshots
  and waits for the reader report and every queued frame, including on
  failure. Keep the topology, radii and index alive through completion.
- PairDist reads on the caller thread. `selectFrames` queues stable
  [PairJob](../src/PairJob.h) slots. `PairJob::run` releases coordinates.
  The caller marks returned slots ready, consumes the oldest first,
  averages normalized frames equally and drains pending work on errors.
  Sharing this scheduler would change analysis ordering and memory use.

### Output boundaries

- `postprocessHydrogenBonds` rebuilds `TrajectoryIndexIterator` ranges
  after duplicate removal, then runs lifetime or chain work as requested.
  Bond lists use zero-based trajectory indices. [sizehist](../src/sizehist.cpp)
  uses one-based filenames. Keep lengths, angles and identities aligned
  even if frame groups finish out of order.
- [freeVolume and saveFreeVolume](../src/freeVolume.cpp) use one-based
  labels and `fv-FreeVolumeN.json` names. For FV17, consider returning
  compact results to a single writer. Multiple workers must not append
  independently to one JSON document. Preserve existing per-frame output.
- PairDist's `main` temporarily redirects process-wide `std::cout` during
  calculations. `writeTables` uses the saved output stream. Keep setup
  diagnostics separate from numeric output and restore the stream only
  after workers finish. Avoid moving redirection into a shared reader.
- MolAssign uses exclusive creation and checks writes and close failures
  in `writeMap`, `writeData` and `RewriteLAMMPSTrajectory`. Its output order
  is trajectory, data, then map. Earlier files may survive later failure.
  The hydrogen-bond and volume writers use ordinary output streams.
  Changing overwrite or error behavior requires a separate decision.

## Proposed changes and regression gates

Recommendations 1–3 belong to R23. After FV17 and
[FV18](../TASKS.md#fv18-compressed-freevolume-trajectory-json), follow up on 4 in
[R24](../TASKS.md#r24-molecule-source-validation) and 5 in
[R25](../TASKS.md#r25-topology-cleanup).

1. **Extract selection rules in R23.** Move `Range::contains`,
   `parseFrames`, union membership and the last-required-frame check
   from PairDist into a value type. Keep diagnostics and I/O at the call
   sites. Store intervals without expanding large ranges. For `1-9:3`,
   the last required frame is 7. Cover omitted selection, `all`, overflow,
   overlaps, malformed strides, missing frames and corrupt skipped rows
   with [PD03](../tests/check_pairdist_frames.py). Compare ordered
   tables and errors with [worker tests](../tests/check_pair_workers.py).
2. **Add dedicated selection incrementally.** Wire LAMMPS FreeVolume,
   LAMMPS TraceHBonds and then CAR/ARC TraceHBonds in separate reviews.
   Use one-based positions independent of LAMMPS timestep values.
   Validate skipped input before filtering. Track source position
   independently from the dense selected slot. For selected frames 2
   and 5, use slots 0 and 1, list labels 1 and 4, and volume or size
   filenames 2 and 5. Count only dispatched jobs at the barrier.
   CAR/ARC currently passes `Cell->frames + 1` to `ReadCar`. Give it an
   independent source counter so errors after skips retain the correct
   location. Keep file lines, frame lines and compressed EOF checks.
   Test omitted selection, unavailable frames and malformed skipped
   frames with [reader errors](../tests/check_reader_errors.py),
   [ARC frames](../tests/check_arc_frames.py) and
   [snapshot indexing](../tests/audit_lammps_indexing.py). Compare
   [seeded sampling](../TESTING.md#freevolume-sampling-limits) and
   pocket names by source frame at one and four workers. An unavailable
   request may only become apparent at EOF. Drain published jobs, return
   failure and identify partial results. Do not buffer the entire input.
3. **Gate the TraceHBonds step on lifetime safety.** Check
   the effective [LIFETIME flag](../src/flags.h), including `--all`.
   Accept a contiguous union even if terms overlap or arrive out of
   order. For example, `1-5:2,2-4:2` covers every frame through 5.
   Reject actual gaps before dispatch, including `1-5,7-10`.
   [Lifetime and LifetimeThread](../src/Lifetime.cpp)
   must use the first selected frame as slot zero, including when it
   has no bonds. Extend the [six-frame test](../tests/lifetime.cpp)
   with a nonzero source offset, adjacent ranges, gaps, an empty first
   selected frame and out-of-order completion at one and four workers.
   Keep Legacy's option table unchanged and rerun
   [legacy cleanup](../tests/check_legacy_cleanup.sh) and
   [CLI compatibility](../tests/compare_cli.py).
4. **Consider a source-choice helper.** Start with MolAssign and PairDist,
   then adopt it in dedicated analysis modes if it preserves diagnostics.
   Pass the source kind and optional filename, independent of option
   letters. Reject missing, empty, repeated and mixed sources. Exercise
   [molecule IDs](../tests/check_molecule_ids.py), [MolAssign](../tests/check_molassign.py),
   PD03, [FreeVolume exclusions](../tests/check_freevolume_cli.py) and
   [version and help](../tests/check_version.py) across all five programs.
   Include legacy row grouping and dedicated prefix compatibility.
5. **Consider a small topology cleanup helper.** Share only the three
   owning vector arguments. Keep each caller's cleanup point. Exercise
   [pointer cleanup](../tests/pointer_cleanup.cpp), repeat the
   [legacy leak probes](../TESTING.md#r21c-legacy-topology-leak) and run
   all five under sanitizers on valid and malformed inputs. Include a
   missing FreeVolume radius, ARC failure, queued PairDist failure and
   MolAssign map output after cleanup. Defer a broader owner redesign.
