# Working on TraceHBonds

Start with `git status --short --branch` and the applicable agent instructions.
Read [the handoff](PROJECT_STATUS.md), its active [milestone](TASKS.md),
[recent changes](CHANGELOG.md) and the relevant [testing](TESTING.md) or
[maintenance](MAINTENANCE.md) sections. Preserve staged, unstaged and
untracked user work. Check outstanding approvals before acting.

## Boundaries for the executable split

- Keep TraceHBonds usable at each step. Preserve CMake, the current compiler
  dialect and flags, algorithms, precision, random sampling and worker behavior.
  Keep fixes separate from extraction.
- Keep TraceHBonds (src/main.cpp), TraceHBondsLegacy (src/legacyMain.cpp)
  and FreeVolume (src/freeVolumeMain.cpp) linked to TraceCore. Follow
  dispatch through RunCommandLine(), doArcFile(), both trajectory readers
  and MyThread::run(). LAMMPS dispatches both calculations.
  CAR/ARC currently dispatches only hydrogen-bond jobs.
- Keep the shared atom, molecule, bond and PBC types in `src/MolecularData.h`
  distinct from chain analysis. Both calculations use retained coordinates.
  Only some hydrogen-bond modes use temporary frame vectors.
- Preserve one definition of each queue and THB_VERBOSE per process. Keep
  reader completion, frame completion and postprocessing barriers intact.
  Worker jobs borrow pointers and iterators. Keep their owners alive until
  all corresponding jobs finish. Preserve the order of duplicate removal
  and iterator reconstruction.
- Treat datafiles as external read-only inputs. Leave prior builds and
  results intact. Use separate ignored directories for builds and each run.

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
