# TraceHBonds handoff

M02 is complete on `refactor/split-calculations`. TraceHBonds remains the
only target executable. Its 28 sources are explicit in src/CMakeLists.txt.

**Next action** — [M03](TASKS.md#m03-command-line-parsing) extracts argument
parsing and validation. Preserve option storage lifetimes, repeated matches,
mixed flags, help and exit behavior. Add new compilation units to the CMake
list explicitly. Keep build/baseline and build/m02 intact.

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

- M02 replaced the source glob without changing the compiled source order.
- M01 measured the tagged build. The [testing guide](TESTING.md) records
  the procedure and limitations.
- M00 established the checkpoint and documentation workflow. See the
  [changelog](CHANGELOG.md) and [agent guide](AGENTS.md).
