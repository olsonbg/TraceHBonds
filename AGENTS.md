# Working on TraceHBonds

Start with `git status --short --branch` and the applicable agent instructions.
Read [the handoff](PROJECT_STATUS.md), the [roadmap](TASKS.md),
[recent changes](CHANGELOG.md) and the relevant [testing](TESTING.md) or
[maintenance](MAINTENANCE.md) sections. Preserve staged, unstaged and
untracked user work. Check outstanding approvals before acting. If the
handoff lists a pending merge, check the latest history and run
`git merge-base --is-ancestor BRANCH master` before asking again.

## Blender scripts

- Keep Blender optional. Both launchers require Blender 5 or newer.
  POV-Ray support is retired. No POV-Ray render check is required.
- Share camera, lighting, palette and Outliner collapse through
  [hbond_presentation.py](blender/hbond_presentation.py). For shared changes,
  run `bash tests/blender.sh` and the [pocket checks](TESTING.md#bl11-pocket-colors-and-filters).
  Compare [both sets of renders](TESTING.md#bl13-blender-5-cleanup).
- Keep `HBonds → Chains` and `HBonds → Loops` grouped by numeric `Length###`
  in ascending order. Count all input atoms, including repeated endpoints.
- Use one point cloud for a FreeVolume preview or one mesh per selected
  group with `--surface`. Filter before meshing. Preserve per-group voxel
  and import-wide face limits. Use source counts and volumes for
  [filters and color scales](README.md#pocket-colors-and-filters).
  For memory changes, run `bash tests/pocket_imports.sh` and
  [summarize the completed run](TESTING.md#bl12-pocket-import-benchmarks).

## Executables and shared code

- Keep TraceHBonds usable at each step. Preserve CMake, the current compiler
  dialect and flags, algorithms, precision, random sampling and worker behavior.
  Keep fixes separate from extraction.
- Keep TraceHBonds (src/main.cpp)
  and FreeVolume (src/freeVolumeMain.cpp) linked to TraceCore. Follow
  dispatch through RunCommandLine(), doArcFile(), both trajectory readers
  and MyThread::run(). LAMMPS dispatches both calculations.
  CAR/ARC currently dispatches only hydrogen-bond jobs.
- [PairDist](src/pairDistMain.cpp) links TraceCore and selects LAMMPS
  frames by one-based position. Preserve [equal frame weighting](docs/PairDist.md#frame-averaging)
  by normalizing each frame before averaging.
- For LAMMPS, require exactly one of `--molecules-from-file FILE`,
  `--molecules-from-ids` or `--molecules-from-bonds` in dedicated tools.
  Keep `--molecules FILE`, `-m FILE` and `--use-molecule-ids` as aliases.
  Call `ReportMoleculeCount` in the CLI after successful topology assignment
  and before selections. Pass the [full count](TESTING.md#ux08-lammps-molecule-totals)
  from `molecules.size()` once per run. Keep the summary on stderr.
  Use `MoleculeSourceChoice` in src/ReadLAMMPS.h for [validation](TESTING.md#r24-molecule-source-validation).
  Keep diagnostics local and share descriptions through `HelpMoleculeSources` in src/help.cpp.
  Preserve [3.0.0 option prefixes](TESTING.md#m19-compatibility-review)
  including `--molecule` in TraceHBonds and FreeVolume. Range files must
  cover every atom exactly once. Repeated molecule IDs join disjoint
  ranges, affecting `--sizehist` switch counts.
  Keep the raw second `Atoms # full` field in `ResidueNum`. Only data-ID
  mode uses it for membership. Reserve positive IDs, then assign zero-ID
  atoms the lowest unused positive IDs in ascending atom ID order.
  Ignore trajectory `mol` values.
- Reuse the topology-only `ReadLAMMPSConnections` mapping in TraceCore.
  Run the [R19 checks](TESTING.md#r19-lammps-molecule-assignment) without
  a trajectory or workers for map changes, including shuffled atom and
  bond rows. Keep [R20](TESTING.md#r20-bond-connectivity) iterative.
  Traverse `thbAtom::ConnectedAtom` and number components from 1 by
  minimum atom ID. Never use calculated hydrogen bonds for membership.
- Keep [MolAssign](src/molAssignMain.cpp) linked to TraceCore. Export
  the topology map by original atom ID without analysis workers. Require
  fresh output paths. Run [MA01 checks](TESTING.md#ma01-molassign-map-export).
  For [data rewrites](TESTING.md#ma02-molassign-data-rewrite), use the
  atom line numbers from ReadLAMMPSConnections and keep the input stable
  across all passes. For [trajectory rewrites](TESTING.md#ma03-molassign-trajectory-rewrite),
  reuse the topology map and locate id and mol by name in every frame.
  Stream rewrites by original atom ID and preserve untouched fields verbatim.
  For [selections](TESTING.md#ma04-molassign-trajectory-selection), validate
  excluded atoms too. Keep frame stamps and preserve original atom IDs.
  For [data subsets](TESTING.md#ma05-molassign-data-selection), run
  PlanLAMMPSSubset before creating outputs. Keep an interaction only
  when all its atoms survive. Reject unrecognized sections.
  The analysis reader converts coordinates and discards extra columns.
- Keep new free-volume options and requirements scoped to FreeVolume.
  Require an explicit
  `--atom-radii FILE` for dedicated FreeVolume. Validate all used types before
  dispatch. Keep cutoffs in snapshot order and run the [mapping checks](TESTING.md#fv01b-atom-radii).
- Keep the shared atom, molecule, bond and PBC types in `src/MolecularData.h`
  distinct from chain analysis. CAR/ARC and LAMMPS workers use private
  frame snapshots. Set snapshotIndex before queuing jobs. Dedicated FreeVolume
  and temporary LAMMPS hydrogen-bond jobs fill snapshots directly in
  topology order without atom history. Never use an external ID as a slot.
  Run the [indexing audit](TESTING.md#r15-lammps-snapshot-indexing) when
  changing these paths. Preserve
  retained history for hydrogen-bond modes that need it.
  Reuse LammpsAtomIndex for direct and retained rows, including shuffled
  dumps. Keep the index alive through reader completion and run
  the [ID checks](TESTING.md#fv11-lammps-atom-lookup) when changing lookup.
  Validate a complete topology-ordered snapshot before updating history
  or cell metadata. Distinguish a frame, clean EOF and failure. Check
  compressed stream completion and reject empty trajectories. Run the
  [reader checks](TESTING.md#r17-reader-errors) and
  [Zstd input checks](TESTING.md#r26-shared-zstd-input) for trajectory changes.
  Only the reader accesses growing history.
  Release snapshots in collectFrames and use history after both barriers.
- For CAR/ARC, validate the box, exact MDF atom count and double end
  before updating cell metadata or retained history. Report only queued
  frames and drain them on error. Run the [R16 checks](TESTING.md#r16-cararc-frame-validation).
- Share [frame selection](TESTING.md#r23-frame-selection) through FrameSelection.
  Validate skipped frames. Count queued jobs only. Use dense selected
  slots for retained history and original file positions for output.
  Reject gaps before dispatch for both `--lifetime` and `--all`.
- Queue frames as they load so analysis overlaps trajectory I/O. Workers
  may finish out of order. Use chronological frame IDs for lifetime analysis.
  Size lifetime tables and bound worker reads by the hydrogen–acceptor
  pairs in the first selected frame. Use the maximum bond count only for diagnostics.
  An empty first frame yields no lifetime file.
- Preserve one definition of each queue and THB_VERBOSE per process. Keep
  reader completion, frame completion and postprocessing barriers intact.
  Worker jobs borrow pointers and iterators. Keep their owners alive until
  all corresponding jobs finish. Preserve the order of duplicate removal
  and iterator reconstruction.
- Use [DeleteTopology](src/deleteVectorPointers.h) only on the owning
  bond, molecule and atom vectors after all borrowers finish. Preserve
  MolAssign's independent numeric map. Repeat the [cleanup checks](TESTING.md#r25-topology-cleanup)
  for changes to ownership or release timing. Run LeakSanitizer with
  process inspection available and without an attached tracer.

## Local builds and archives

- For [Boost discovery](TESTING.md#r21d-boost-discovery), prefer BoostConfig
  and retain the FindBoost fallback for CMake 3.10. Test both in fresh builds.
- Detect compressed inputs by signature. FreeVolume selects `--json`
  compression by filename suffix. For [Zstd checks](TESTING.md#fv19-zstd-json-output),
  install libzstd development files, Boost.Iostreams with Zstd and the
  `zstd` CLI. Verify `TRACE_ZSTD:INTERNAL=ON` in `CMakeCache.txt` before
  testing support. In that build, link standalone TraceCore probes with
  `-lzstd`. Repeat input and JSON checks with `-DENABLE_ZSTD=OFF`.
- Treat datafiles as external read-only inputs. Use `build/work/<milestone>/`
  (for example, `build/work/r19/`) with a fresh subdirectory for each build
  and run. Leave prior builds and results intact until archived.
- Keep `build/baseline/`, `build/release/`, `build/m11-work/` and
  `build/m13-work/` available as references. For older paths in testing
  notes, see `build/archives/RESTORE.md` when local archives are available.
- After a milestone merges, archive its work under `build/archives/` as
  a uniquely named `.tar.zst`. Preserve scripts, logs and results. Store
  symlinks without following them. Update `RESTORE.md`, then record
  checksums for both the guide and the new archive in `SHA256SUMS`.
  Compare the archive with the originals and run
  `(cd build/archives && sha256sum -c SHA256SUMS)` before removing the
  archived working copy. Keep these artifacts out of Git.
- Test restores in a fresh `build/work/restore.XXXXXX` directory created
  with `mktemp -d`. Extract the main archive first, then any companion
  listed in `RESTORE.md` from `build/archives/runs/` into the restored
  milestone directory. Use `tar --zstd --keep-old-files` to avoid overwrites.
  Configure fresh builds because archived CMake caches can contain old paths.

## Regression checks

- For focused [CLI regressions](TESTING.md#ux07-cross-executable-cli-regression-suite),
  run `bash tests/cli.sh BUILD_DIRECTORY`. Keep shared CLI checks there
  so the standalone suite and full CI exercise the same commands.
- Run [Linux CI checks](TESTING.md#m16-linux-ci) with
  `bash tests/ci.sh BUILD_DIRECTORY` after a fresh Release build. Keep
  hosted checks independent of external data and local reference builds.
  For [MolAssign regression](TESTING.md#ma06-molassign-regression-and-timing),
  CI generates the topology fixtures before running `tests/check_molassign.py`.
  Check full and selected exports for all three sources, including
  compressed inputs, byte preservation and map readback.
- For [cross-source comparisons](TESTING.md#external-comparisons), verify
  each reported molecule ID against its source's reference map. Compare
  sorted tuples of frame, atom IDs, length and angle with duplicates intact.
- Keep [the project version](MAINTENANCE.md#versioning-and-release-preparation)
  in the top-level CMake `PROJECT` declaration. After a version change,
  reconfigure to regenerate TraceHBondsConfig.h and the Doxygen project
  number. Rebuild the executables and manuals and run the
  [release checks](TESTING.md#m25-version-and-release-documentation).
  Use `HelpExample` in src/help.cpp for runnable commands and `HelpIndented`
  for prose. Run the [help examples](TESTING.md#ux06-help-and-migration-examples)
  after editing examples or wrapping.
  For CLI changes, also check version reporting with
  `python3 -B tests/check_version.py BUILD_DIRECTORY EXPECTED_VERSION`.
  Preserve standalone `--version` and the `--v` abbreviation for `--verbose`.
  Check new dedicated filename options with `MissingFilename` immediately
  after parsing and extend the [filename cases](TESTING.md#ux04-required-filename-arguments).
- See [split validation](TESTING.md#m10-final-validation) for archive and CLI
  checks. The original combined TraceHBonds reference is tagged
  `pre-split-baseline`. The current TraceHBonds is hydrogen-bond only.
- Use the signed `post-roadmap-baseline` tag for the [M11 regression](TESTING.md#m11-final-regression-and-checkpoint).
  It points to the tested code before the M12 documentation changes.
  Compare seeded FreeVolume results by frame ID across one and four workers.
- For the full 1,000-frame ARC `--all` fixture, run
  `python3 -B tests/check_arc.py REFERENCE_DIRECTORY CANDIDATE_DIRECTORY`
  with Python 3.10+ and a one-worker reference. Compare bond identities,
  lengths and angles together, preserving duplicates across reordered rows.
  Use a post-R03 reference for lifetimes and verify the D4out-NPT331
  fixture with `python3 -B tests/check_lifetimes.py --periodic CANDIDATE_DIRECTORY`
  for TraceHBonds. Use a [periodic reference](TESTING.md#r14-periodic-hydrogen-bond-angles)
  for both readers.
- Preserve the filename and one-based file line in reader diagnostics.
  Also retain frame and frame line for trajectories. Assemble each
  diagnostic locally and emit it in one stream insertion to reduce
  interleaving with [worker warnings](TESTING.md#r24-molecule-source-validation). Run the
  [reader location checks](TESTING.md#r17-reader-errors) for reader changes.
- Preserve [reader exit status](TESTING.md#r18-reader-exit-status).
  Dedicated tools exit 1 on input failure. Valid zero-bond runs exit 0
  without a list when no stale output exists.
- For lifetime changes, run the [six-frame test](TESTING.md#r03-lifetime-indexing)
  with one and four workers. It covers frame zero finishing last and an
  empty first frame.
- `Point::minimumImage` returns a displacement. Its magnitude is the
  periodic distance. Run the [geometry checks](TESTING.md#r05-minimum-image-distance)
  and [ARC snapshot test](TESTING.md#r02-arc-frame-snapshots) when changing
  this calculation. CLI tables omit the stored donor–acceptor distance.
- When changing frame ownership, run the [LAMMPS snapshot check](TESTING.md#r04-lammps-frame-snapshots)
  and [ARC snapshot check](TESTING.md#r02-arc-frame-snapshots) with one and
  four workers. For FreeVolume also run the [long memory check](TESTING.md#fv12-direct-snapshots).
- For [output collisions](TESTING.md#ux03-output-collisions-and-partial-results),
  keep dedicated analysis files private until close. Require full
  `--overwrite` for replacement and protect inputs and stale results.
  Preflight all MolAssign destinations and retain exclusive creation.
- Run the [sampling regression](TESTING.md#freevolume-sampling-limits)
  for FreeVolume sampling or output changes. Keep positive limits independent
  per frame and per integrated group.
- Assemble dedicated FreeVolume frame summaries privately. Use
  `freevolume::console` for complete messages and keep calculations outside
  its lock. Run the [worker message checks](TESTING.md#ux05-freevolume-worker-messages).
- Dedicated FreeVolume reports cell FFV without retaining sites by default.
  Pass `--analyze-pockets` for grouping and integration. For
  [trajectory JSON](TESTING.md#fv17-trajectory-json), serialize complete
  objects by source frame and publish only after both completion barriers
  and a successful close. Finalize the [output compressor](TESTING.md#fv18-compressed-trajectory-json)
  before publication. Compare decompressed results by frame ID. Preserve
  `--cell-stopping legacy` (default) and the independent cap in both modes.
  Run the [R11 trials](TESTING.md#r11-whole-cell-ffv-stopping)
  and compare seeded draws, sites and groups with one and four workers.
- FFV convergence alone cannot establish that pockets are resolved.
  Keep [sampling status](TESTING.md#fv09-sampling-status) separate for
  the cell, pocket resolution and capped group integrations.
  Use the [R12 density series](TESTING.md#r12-sampling-density-and-connectivity)
  for each material and probe radius. Track both mergers and new groups
  and check group membership against production DFS.
- For integration stopping changes run the [R10 trials](TESTING.md#r10-integration-stopping).
  Preserve the error budget across repeated checks. Keep frame search and
  legacy stopping separate from dedicated group integration.
- PairDist reads on the coordinator thread. Keep one stable PairJob slot
  per worker, release coordinates before returning each job, and consume
  results in selected frame order. Drain all queued work before releasing
  slots, molecule IDs or type ranks. Run the [worker checks](TESTING.md#pd08-concurrent-frame-processing).
- For [PairDist scaling](TESTING.md#pd12-pairdist-worker-scaling), set
  `SLURM_CPUS_PER_TASK` on Linux. Rotate one, two and four workers across
  rounds. Compare stdout byte for byte with the one-worker reference
  for each input before reporting median wall times.
- For [PairDist type selection](TESTING.md#pd11-atom-type-selection) determine
  membership from the complete topology. Validate full frames before
  compacting coordinates in the same order as retained IDs and type ranks.
- For PairDist normalization changes run the [PD10 checks](TESTING.md#pd10-independent-pairdist-validation).
  Compare Debyer totals at the midpoint using double-precision square roots.
  Keep external datasets and Debyer optional for local validation.
- PairDist and FreeVolume share [PeriodicGrid](src/PeriodicGrid.h).
  When changing it, run both the [pair count checks](TESTING.md#pd07-periodic-grid-acceleration)
  and the FreeVolume replay. PairDist uses an exclusive distance cutoff.
- Run the [grid replay](TESTING.md#fv04-periodic-atom-grid) for spatial
  search changes. Keep periodic grids private to each frame and visit each
  wrapped bin once. Atom overlap uses a strict cutoff. Site grouping
  includes equality at twice the probe radius. Check each candidate pair
  once and traverse neighbors in ascending site order.
- [Periodic placement](TESTING.md#r09-periodic-placement) in dedicated
  FreeVolume must preserve overlaps under translation and count each
  point once, including winding groups. Keep ordinary distances and
  strict sphere membership after placement. Keep the index group-local.
- Preserve free-site DFS order for output.
  Run the [small-stack regression](TESTING.md#r01-grouping-stack-overflow)
  when changing grouping.
- Retain failed attempts and partial outputs even when retries pass.
  Report exclusions from timing summaries.

## API documentation

- Maintain [the Doxygen main page](docs/include/mainpage.dox) for both HTML
  and LaTeX. Keep file comments on implementations linked from call graphs.
- For [documentation checks](TESTING.md#m12-api-documentation), configure a
  fresh build directory with Doxygen available. Run
  `cmake --build "$B" --target docs` and `python3 -B tests/check_docs.py "$B"`
  with `B` set to that directory. Use matching `latex` and `dvips` on PATH.
  Inspect the build log even on success because formula rendering can fail.
- On Ubuntu 24.04 with `--no-install-recommends`, include
  `texlive-plain-generic` and check `kpsewhich listofitems.sty` before
  building the [PDF manual](TESTING.md#m18-ubuntu-manual-dependency).
- Check [PeriodicGrid manual compatibility](TESTING.md#periodicgrid-manual-compatibility)
  with Ubuntu 24.04's Doxygen 1.9.8 and TeX Live 2023. For TeX Live 2026,
  use Doxygen 1.16.1. Keep `@cond` and `@endcond` around only the private
  `Axis` definition so `visitBins` and `visitUntil` appear in both manuals.

## Git workflow and safety

Keep all four executables and TraceCore in one repository. Use the
[historical build](MAINTENANCE.md#historical-combined-tool) for TraceHBondsLegacy.
Preserve FreeVolume’s `--cell-stopping legacy` independently of that tool.
Development, integration and publication require separate authorization.
Sandbox permissions may still apply to allowed operations.

### Local development allowed without asking

- Inspect repository state and history, compare branches, verify commit
  and tag signatures, query remotes with `git ls-remote` and fetch without
  pruning (`git fetch --no-prune --no-prune-tags`).
- Check staged, unstaged and untracked files before starting. Preserve user
  work. Never automatically stash, discard or overwrite it. Ask before
  including any related pre-existing changes in a commit.
- For each distinct objective or risky experiment, create and switch to a
  short-lived local branch from up-to-date local `master`. Use `feature/`,
  `fix/`, `refactor/`, `perf/`, `test/`, `docs/` or `experiment/` followed by
  a descriptive slug. Keep unrelated work separate.
- Run relevant checks and update affected documentation. Stage only the
  intended changes by explicit path or hunk. Avoid `git add .` and
  `git add -A`. Review the entire staged diff before committing.
- Commit completed logical units on the current local task branch. Keep
  commits small, focused and atomic. Explain what changed and why. Prefer
  concise prefixes such as `feat:`, `fix:`, `refactor:`, `test:` or `docs:`.
- GPG-sign every new commit and verify it immediately with
  `git verify-commit HEAD`. Stop and report any signing or verification
  failure. Never fall back to an unsigned commit.

### Actions requiring explicit approval

- **Integration.** Verify remote state, review the full diff against the
  target branch, run relevant checks and present the results. Ask before
  merging (including a local fast-forward), rebasing or cherry-picking
  into `master`, `main`, `develop` or any other shared branch. Preserve
  individual commits when merging. If a milestone awaits integration,
  `$project-next` must request merge approval before proceeding to the
  dependent milestone. Start it from updated local `master`.
- **Publication.** Ask separately before every push to any remote,
  including feature branches and tags. Obtain separate release approval.
- Ask before amending commits, interactive rebases, deleting branches or
  tags, or moving or replacing tags. Branch cleanup requires separate
  approval after a merge.
- Ask before creating milestone or release tags. Use GPG-signed annotated
  tags for significant checkpoints and verify them with `git verify-tag`.
  Compare `git rev-parse 'refs/tags/TAG^{commit}'` with the approved tested
  commit. Later documentation commits can put the branch tip ahead of it.
  Retain `pre-split-baseline`, `post-split-baseline` and `post-roadmap-baseline`.
- Ask before changing Git configuration, remotes or hooks.

### Source releases

- Test the exact candidate in an [isolated clone](TESTING.md#m26-clean-build-and-final-regression-testing).
  Keep versioned release notes with the source. Audit
  [all outgoing revisions](TESTING.md#m28-publication-audit), including
  intermediate files, signatures and the tag. Refresh the audit if the
  proposed refs change.
- Obtain separate approval for the atomic dry run. Limit it and the
  separately approved push to explicit branch and tag refspecs with
  `--no-follow-tags`. Verify the remote branch, tag object and peeled
  commit. Check [hosted CI](TESTING.md#m28-atomic-push-and-hosted-ci) for both refs.
  Record tag and branch results separately. List fixes made after tagging
  under unreleased changes and identify any failed tag checks when
  requesting release approval.
- For an approved source-only release, use `gh release create` with
  `--verify-tag` and `--notes-file`. Compare the
  [public release](TESTING.md#m28-release-verification) with the prepared
  notes and both source archives with the tagged tree byte for byte.

### Hard stops

- Never force-push, including `--force-with-lease`, or bypass hooks or
  signing checks. Never commit directly to `main`, `master`, `develop` or
  another shared branch. Switch to a local task branch first.
- Never run destructive history or working-tree commands such as
  `git reset --hard`, `git clean -fd` or `git checkout -- .` unless the
  user explicitly requests that action in the current prompt.
- Never stage or commit secrets, credentials, `.env` files, large binaries
  or unrelated pre-existing changes.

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
