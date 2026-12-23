# TraceHBonds handoff

M05 is complete on `refactor/split-calculations`. TraceHBonds remains the
only executable. [MolecularData.h](src/MolecularData.h) owns PBC, thbBond,
thbMolecule and thbAtom. HydrogenBond and ListOfHBonds remain in
[src/ListOfHBonds.h](src/ListOfHBonds.h).

**Next action** — [M06](TASKS.md#m06-calculation-orchestration) separates
topology setup, reader dispatch, completion handling and hydrogen-bond
postprocessing in doArcFile. Preserve the reader and frame barriers, borrowed
object lifetimes and duplicate removal before rebuilding iterators. Verify
both readers and all six hydrogen-bond modes in a fresh build.

## Decisions and open questions

- Use the local tag `pre-split-baseline` at `2fb1d1a` for both calculations.
  It includes the existing CMake, CPU selection, free-volume and Blender work.
  The original freevolume branch was left at `921477f`.
- Retain the compatibility executable and add two CLIs linked to one static
  library. Preserve the existing build, numerical and threading behavior.
  The proposed target names and dedicated CLI option policies remain open.
- Keep baseline outputs local. Establish variability before setting numerical
  or performance thresholds. See [maintenance](MAINTENANCE.md) for recovery.

## Validation

**M05 automated results** — Layouts and default initialization matched.
Standalone header checks, CLI and worker comparisons, both coordinate paths
and full ARC and PIB runs passed. See [M05 checks](TESTING.md#m05-checks).

**M05 manual review** — Verified the declaration move, include dependencies,
worker counts and output differences. Frame ordering varied in threaded ARC.
PIB sampling varied with no volume warnings. Repeated timings remain for M10.

**M04 automated results** — Both calculations completed with one and four
workers. Linux thread counts matched the banners plus main. All CLI, worker,
focused, full ARC and PIB checks passed under the [M04 comparison rules](TESTING.md#m04-checks).

**M04 manual review** — Checked queue and verbosity definitions, shutdown
order, chain index differences and PIB sampling variability. The one-worker
PIB trial exceeded prior wall times and sample counts. Repeated comparisons
remain scheduled for M10. Stable CPU allocation and successful thread
creation and joins are still assumed.

**M03 automated results** — All 20 CLI comparisons and 17 focused cases
matched. Both full ARC runs passed. Both PIB frames passed structural checks.
See the [M03 results](TESTING.md#m03-checks) for timing and artifacts.

**M03 manual review** — Checked option lifetimes, dispatch, build settings,
mixed-mode output and five PIB warnings for three-site groups. Numerical
variability and the earlier threaded discrepancy remain open.

**M02** — The separate Release build matched the baseline compiler and link
settings and machine instructions. Single-worker ARC files matched exactly.
The four-worker comparison matched after normalizing chain indices. Both PIB
frames passed structural checks with one volume warning. See the
[M02 checks](TESTING.md#m02-checks) for scope and artifacts.

**M01 repository checks** — The four-file checkpoint and local tag were verified.
The checkpoint is unsigned because the configured signing key was unavailable.
Git signing settings were left intact.

**M01 automated results** — Verified input and executable hashes. The Release
build and all timed invocations finished. All six one-worker ARC outputs
matched exactly. Use `build/baseline/arc1-0` as the reference. Keep
`arc4-4` as evidence of one missing bond in frame zero. All 24 PIB JSON
files passed structural checks. See the [M01 report](TESTING.md#m01-results)
for comparison rules, timing ranges, warnings and artifact locations.

**M01 manual review** — Inspected worker logs, the missing bond and output diffs.
The threaded discrepancy first appears before duplicate removal. Its cause
is unresolved. The PIB estimates include nine group-volume warnings. Keep
investigations separate from the extraction. No numerical tolerance was set.

**Pending** — Windows, serial fallback and visual rendering remain unverified.

## History

- M05 separated shared declarations and added tests/molecular_layout.cpp.
- M04 extracted worker ownership and moved the verbosity definition out of main.
- M03 extracted the compatibility CLI and added tests/compare_cli.py.
- M02 replaced the source glob without changing the compiled source order.
- M01 measured the tagged build. The [testing guide](TESTING.md) records
  the procedure and limitations.
- M00 established the checkpoint and documentation workflow. See the
  [changelog](CHANGELOG.md) and [agent guide](AGENTS.md).
