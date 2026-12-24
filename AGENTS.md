# Working on TraceHBonds

Start with `git status --short --branch` and the applicable agent instructions.
Read [the handoff](PROJECT_STATUS.md), its active [milestone](TASKS.md),
[recent changes](CHANGELOG.md) and the relevant [testing](TESTING.md) or
[maintenance](MAINTENANCE.md) sections. Preserve staged, unstaged and
untracked user work. Check outstanding approvals before acting.

## Executables and shared code

- Keep TraceHBonds usable at each step. Preserve CMake, the current compiler
  dialect and flags, algorithms, precision, random sampling and worker behavior.
  Keep fixes separate from extraction.
- Keep TraceHBonds (src/main.cpp), TraceHBondsLegacy (src/legacyMain.cpp)
  and FreeVolume (src/freeVolumeMain.cpp) linked to TraceCore. Follow
  dispatch through RunCommandLine(), doArcFile(), both trajectory readers
  and MyThread::run(). LAMMPS dispatches both calculations.
  CAR/ARC currently dispatches only hydrogen-bond jobs.
- Keep new free-volume options and requirements scoped to FreeVolume.
  Change TraceHBondsLegacy only when necessary. Preserve its combined CLI
  and defaults when editing shared code in TraceCore.
- Keep the shared atom, molecule, bond and PBC types in `src/MolecularData.h`
  distinct from chain analysis. Both calculations use retained coordinates.
  CAR/ARC and LAMMPS workers use private frame snapshots. Set snapshotIndex
  before queuing jobs. Retained LAMMPS snapshots follow topology order,
  even for shuffled dump rows. Only the reader accesses growing history.
  Release snapshots in collectFrames and use history after both barriers.
- Queue frames as they load so analysis overlaps trajectory I/O. Workers
  may finish out of order. Use chronological frame IDs for lifetime analysis.
  Size lifetime tables and bound worker reads by the hydrogen–acceptor
  pairs in frame zero. Use the maximum bond count only for diagnostics.
  An empty first frame yields no lifetime file.
- Preserve one definition of each queue and THB_VERBOSE per process. Keep
  reader completion, frame completion and postprocessing barriers intact.
  Worker jobs borrow pointers and iterators. Keep their owners alive until
  all corresponding jobs finish. Preserve the order of duplicate removal
  and iterator reconstruction.
- Treat datafiles as external read-only inputs. Leave prior builds and
  results intact. Use separate ignored directories for builds and each run.

## Regression checks

- See [split validation](TESTING.md#m10-final-validation) for archive and CLI
  checks. The original combined TraceHBonds reference is tagged
  `pre-split-baseline`. The current TraceHBonds is hydrogen-bond only.
- For the full 1,000-frame ARC `--all` fixture, run
  `python3 -B tests/check_arc.py REFERENCE_DIRECTORY CANDIDATE_DIRECTORY`
  with Python 3.10+ and a one-worker reference. Compare bond identities,
  lengths and angles together, preserving duplicates across reordered rows.
  Use a post-R03 reference for lifetimes and verify the D4out-NPT331
  fixture with `python3 -B tests/check_lifetimes.py CANDIDATE_DIRECTORY`.
- For lifetime changes, run the [six-frame test](TESTING.md#r03-lifetime-indexing)
  with one and four workers. It covers frame zero finishing last and an
  empty first frame.
- `Point::minimumImage` returns a displacement. Its magnitude is the
  periodic distance. Run the [geometry checks](TESTING.md#r05-minimum-image-distance)
  and [ARC snapshot test](TESTING.md#r02-arc-frame-snapshots) when changing
  this calculation. CLI tables omit the stored donor–acceptor distance.
- When changing frame ownership, run the [LAMMPS snapshot check](TESTING.md#r04-lammps-frame-snapshots)
  and [ARC snapshot check](TESTING.md#r02-arc-frame-snapshots) with one and
  four workers.
- Run the [sampling regression](TESTING.md#freevolume-sampling-limits)
  for FreeVolume sampling or output changes. Keep positive limits independent
  per frame and per integrated group. Zero is internal to the legacy path.
- Preserve free-site DFS order. `groupBox` uses consecutive points.
  Run the [small-stack regression](TESTING.md#r01-grouping-stack-overflow)
  when changing grouping.
- Retain failed attempts and partial outputs even when retries pass.
  Report exclusions from timing summaries.

## Branches and signing

- Keep both tools, TraceHBondsLegacy and TraceCore in one repository.
  Start each independently reviewable objective from up-to-date `master`
  on a short-lived branch named `fix/`, `feature/`, `refactor/`, `test/`
  or `perf/` followed by a descriptive slug. Track unrelated fixes separately.
- Sign every new commit and verify the signature. If signing fails,
  stop and report the error.
  Never bypass signing or fall back to an unsigned commit.
- Before merging, verify remote state, review the full change against
  `master` and run the relevant checks. Merge completed work into `master`
  preserving individual commits. Start the next branch from updated `master`.
- Use annotated tags for significant checkpoints. Retain both
  `pre-split-baseline` and `post-split-baseline`. Treat release approval
  separately from merging.

## Milestone workflow

Work on one small milestone at a time. Add focused regression coverage and
validate incrementally. Before closing a task, check every acceptance criterion,
investigate failures or unexpected skips and record actual checks, limitations
and remaining manual work. Update the roadmap, changelog and affected guides.
Update these instructions when a durable convention changes.

At a substantial pause or completion, refresh the handoff in place, keeping
historical milestones below it. For session changes or compaction, retain the
goal, decisions, changed paths and ownership, evidence, blockers, approvals
and one next action. Summarize results and point to logs instead of copying them.
