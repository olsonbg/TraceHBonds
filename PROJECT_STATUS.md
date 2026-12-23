# TraceHBonds handoff

M03 is complete on `refactor/split-calculations`. TraceHBonds remains the
only executable. The new src/CommandLine.h and src/CommandLine.cpp handle
options, validation and summary output. main owns the options through shutdown.

**Next action** — [M04](TASKS.md#m04-worker-lifecycle) extracts worker startup,
shutdown and verbosity. Preserve the single THB_VERBOSE definition and the
timing of its assignment in ValidateCommandLine. Keep queue ownership, exit
jobs and join order intact. Use a fresh build and retain baseline, m02 and m03.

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

- M03 extracted the compatibility CLI and added tests/compare_cli.py.
- M02 replaced the source glob without changing the compiled source order.
- M01 measured the tagged build. The [testing guide](TESTING.md) records
  the procedure and limitations.
- M00 established the checkpoint and documentation workflow. See the
  [changelog](CHANGELOG.md) and [agent guide](AGENTS.md).
