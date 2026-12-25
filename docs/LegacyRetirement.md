# M29 compatibility audit for 4.0.0

The proposed removal is a breaking change. The [signed 3.2.0 release](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.2.0)
at `a0c8790` remains the last published combined tool. For historical
reproduction, keep the actual revision, inputs, compiler and command used.
A new stochastic run need not reproduce an earlier draw sequence.
M29 keeps all five programs at `3b1f713`. Both builds print version 3.2.0,
so use commit IDs to distinguish them.

## What changes for scripts

The [comparison](../TESTING.md#m29-compatibility-and-retirement-baseline)
separates changes already on master from the planned removal. Use the
[paired migration examples](../README.md#migrating-from-22) before M30.

| Task | Observed behavior and migration |
| --- | --- |
| Run a combined command | Switch to TraceHBonds for bonds or FreeVolume for LAMMPS free volume. Remove `--freevolume`. CAR/ARC with matching MDF dispatches only hydrogen bonds. |
| Assign molecules | Legacy requires ranges for LAMMPS and creates one molecule per row. Dedicated tools merge disjoint rows sharing an ID, which can change switch counts. Supply exactly one source and cover every atom once with ranges. Check [other sources](../README.md#molecule) before substituting topology IDs or connectivity. |
| Request a list | Supply force fields, an analysis, nonempty prefix and suffix, positive distance in Å and angle in [0, 180) degrees. Missing cutoffs, `-r 2,5` and a stray token returned 0 in tagged TraceHBonds and 1 on master. A valid zero-bond run may still omit its list. |
| Interpret bond results | Both policies use minimum-image H–A distance. Legacy uses raw coordinates for D–H–A angles. Dedicated TraceHBonds uses periodic images. With identical range inputs and cutoffs, BigTest yielded 4,539 Legacy rows versus 4,793 dedicated rows. The single ARC frame yielded 496 versus 649. Each policy matched its own tagged results. |
| Reproduce PIB sampling | Legacy uses built-in radii for types 1–5, a 0.75 Å probe, uncapped sampling and automatic pockets. Verify the type mapping before using `--atom-radii examples/PIB.radii`. FreeVolume defaults to 0.75 Å, 10,000,000 draws per estimate and cell-only output. Specify `--analyze-pockets` for groups. |
| Compare volumes | Keep `--cell-stopping legacy` as the dedicated default. It controls the cell test only. Dedicated periodic placement and confidence-based group integration can change pocket volumes. With seed 2 the sparse second frame had four hits in 20,000 draws in both programs. The integrated volume was 2.00443 Å³ in Legacy and 1.99914 Å³ in FreeVolume. |
| Select frames or parse output | New TraceHBonds and FreeVolume `--frames` selections use one-based file positions. Lifetime selections must be contiguous. Bond list indices remain zero-based. FreeVolume `--json FILE` can combine frames with optional compression. Prefer its frame IDs over console order. TraceHBonds `--json` remains a flag. |
| Rerun safely | Tagged TraceHBonds and FreeVolume replaced existing files in the tested cases. Current dedicated tools returned 1 and preserved them. Use fresh paths or explicit `--overwrite` where supported. A failed pocket run still wrote frame 2. MolAssign rejected occupied map paths in both builds. PairDist redirection is controlled by the shell. |
| Check status | With an absent output directory, tagged TraceHBonds returned 0 and current TraceHBonds returned 1. Legacy returned 0 in both builds on that write failure and on missing trajectory input. Dedicated reader failures returned 1. Help returns 1, version returns 0 and `--v` remains verbose. |

### Incomplete assignment hazard

With synthetic atoms 11, 29 and 51, omitting acceptor 51 from the range file
caused SIGSEGV in both Legacy builds with `--list`. Each left an empty
list. Dedicated TraceHBonds returned 1, identified atom 51 on topology
line 15 and created no list. In `src/ReadLAMMPS.cpp`, `assignMolecules`
skips the completeness check for `LegacyRanges`. The unbonded acceptor
passes bond association. In `src/TraceHBonds.cpp`,
`postprocessHydrogenBonds` reads the acceptor molecule name without a
null check. This source path explains the observed failure. Preserve
the dedicated validation and test when removing Legacy. Validate old
range files before using a historical binary.

## M30 entry point and consumers

- Remove `src/legacyMain.cpp` and the executable and link declarations in
  `src/CMakeLists.txt`. No separate CMake installation rule was found.
  Keep the static TraceCore target and the four other entry points.
  Use an empty build tree to exclude leftover executables.
- Update `tests/check_archive.py`, `check_version.py`, `check_docs.py`
  and `docs/include/mainpage.dox` together. The manual checker expects
  both generated formats and a Legacy implementation page. Check the
  workflow through `tests/ci.sh` and `tests/cli.sh`. Retire the active
  `check_legacy_cleanup.sh` invocation and update tool counts.
- Separate Legacy cases in the following Python drivers under `tests/`.
  Keep equivalent coverage for all surviving tools.

| Area | Drivers |
| --- | --- |
| Options and files | `check_molecule_sources`, `check_freevolume_cli`, `check_filename_arguments`, `check_analysis_output`, `check_help_examples` |
| Readers and history | `audit_lammps_indexing`, `audit_reader_status`, `check_analysis_frames`, `check_arc_frames`, `check_lammps_ids`, `check_molecule_ids`, `check_zstd_input` |
| Sampling | `check_probe_radius` supplies `probes/legacy-1/dump` to `check_help_examples`. Switch the consumer to the identical `default-1/dump` before dropping its producer. Keep explicit legacy cell-rule tests. |

- Update current instructions in AGENTS, README, MAINTENANCE, TESTING,
  UX_REVIEW and the handoff. Keep tagged release notes, past results and
  historical comparisons identifiable. Preserve the per-frame JSON
  contract used by `blender/freevolume.py` and chain data for `blender/hbchain.py`.

## M31 TraceCore boundaries

This inventory records the M29 code before retirement. M30 removed the
executable and M31 completed the cleanup below. See the [regression results](../TESTING.md#m31-tracecore-cleanup).

1. **Dispatch.** In `src/CommandLine.h` and `src/CommandLine.cpp`, only
   `legacyMain.cpp` requests `CommandLineMode::Combined`. Remove the combined
   option-table terminator, permissive parsing, validation bypasses,
   built-in radii and forced success return in `ParseCommandLine`,
   `ValidateCommandLine` and `RunCommandLine`. Simplify `Help` in
   `src/help.cpp`. Keep the dedicated error for misplaced `--freevolume`,
   molecule aliases, standalone version handling and output protection.
2. **Topology.** `ReadLAMMPSConnections` calls `ReadLAMMPSMolDefs` and
   `assignMolecules` in `src/ReadLAMMPS.cpp`. Remove the `LegacyRanges`
   enum in the header and its permissive parsing and per-row grouping.
   Keep `MoleculeSourceChoice`, mapping by atom ID and all three dedicated
   sources. MolAssign reads topology directly without workers. PairDist
   uses the same map and `ReadLAMMPSFrames` with its own periodic box checks.
   The separate frame policy for existing analyses remains in use.
3. **Readers and workers.** `doArcFile` in `src/TraceHBonds.cpp` calls
   `prepareTopology` and `dispatchReader`. `MyThread::run` in
   `src/WorkerThreads.cpp` routes to `PositionsCAR` in `src/ReadCarMdf.cpp`
   or `ReadLAMMPSPositions` in `src/ReadLAMMPS.cpp`. Remove retained
   Legacy volume history and mixed-mode assumptions. Preserve private
   snapshots, selected source frame numbers, histogram history and the
   ability to queue jobs during input. Keep both queues in `src/WorkerThreads.cpp` and one
   `THB_VERBOSE` definition in `src/flags.cpp`. PairDist calculations use
   the worker pool too. Drain queued jobs even on reader failure.
   `collectFrames` releases snapshots. Keep topology, policy, radii and
   output owners alive through reader, frame and postprocessing barriers.
4. **Angles.** Only the combined executable needs the raw branch of
   `HBs` in `src/HydrogenBonds.cpp`. Update its declaration, worker call,
   `Flags::PERIODIC_ANGLES`, both readers and direct tests together.
   Check `tests/angle_controls.cpp`, `arc_snapshot.cpp` and
   `lammps_snapshot.cpp` for explicit and implicit angle choices.
   Keep boundary-crossing, strict cutoff and lifetime checks.
5. **Sampling.** In `src/freeVolume.h` and `src/freeVolume.cpp`,
   `FreeVolumeOptions::maxSamples == 0` selects uncapped behavior in
   `freeVolume`, `groupBox` and `MonteCarloIntegration`. Retire the
   predecessor placement, old group stopping and Legacy formatting.
   Preserve positive caps, both cell rules, site order and index fallbacks.
   `tests/freevolume_groups.cpp` calls `groupFreeVolume(..., false)`
   to compare indexed neighbors with `legacyNeighbors`. Retain a test-only
   exhaustive reference before removing that production branch. Audit
   default-constructed options in snapshot, replay and connectivity probes.
6. **Output.** Trace the nullable policy from `RunCommandLine` through
   `doArcFile`, `OutputStatus` in `src/OutputStatus.h` and pocket writing.
   Remove unchecked Legacy writes only after checking direct test callers.
   Keep staged publication, error aggregation, stale-result detection and
   separate combined JSON publication after successful completion.
