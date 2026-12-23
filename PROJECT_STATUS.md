# TraceHBonds handoff

M01 is complete on `refactor/split-calculations`. TraceHBonds is still the
only executable target. No changes to build inputs or algorithms were made.

**Next action** — [M02](TASKS.md#m02-explicit-source-list) replaces the glob
in src/CMakeLists.txt with the same explicit source list. Compare sources,
flags and link settings in a separate build, then repeat the
[baseline checks](TESTING.md#m01-results). Preserve build/baseline.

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

**Repository checks** — The four-file checkpoint and local tag were verified.
The checkpoint is unsigned because the configured signing key was unavailable.
Git signing settings were left intact.

**Automated results** — Verified input and executable hashes. The Release
build and all timed invocations finished. All six one-worker ARC outputs
matched exactly. Use `build/baseline/arc1-0` as the reference. Keep
`arc4-4` as evidence of one missing bond in frame zero. All 24 PIB JSON
files passed structural checks. See the [M01 report](TESTING.md#m01-results)
for comparison rules, timing ranges, warnings and artifact locations.

**Manual review** — Inspected worker logs, the missing bond and output diffs.
The threaded discrepancy first appears before duplicate removal. Its cause
is unresolved. The PIB estimates include nine group-volume warnings. Keep
investigations separate from the extraction. No numerical tolerance was set.

**Pending** — No candidate build yet. Windows, serial fallback and visual
rendering were outside the Linux baseline. No additional M01 approval is pending.

## History

- M01 measured the tagged build. The [testing guide](TESTING.md) records
  the procedure and limitations.
- M00 established the checkpoint and documentation workflow. See the
  [changelog](CHANGELOG.md) and [agent guide](AGENTS.md).
