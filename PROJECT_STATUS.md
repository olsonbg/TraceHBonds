# TraceHBonds handoff

The current CMake target is TraceHBonds. The local branch
`refactor/split-calculations` contains the user’s checkpoint and project guides.
The executable split has not started.

**Next action** — Obtain approval for [M01](TASKS.md#m01-baseline) before
building or running anything. Then verify the reference source and prepare
the isolated Release build described in [TESTING.md](TESTING.md).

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

**Manual review** — Source inspection traced both paths and checked sample
headers. [Testing notes](TESTING.md) identify assumptions to verify.

**Pending** — No configure, build, execution, numerical comparison or timing
has been performed for this baseline. The existing Travis configuration
only describes a build.

## History

- M00 established the checkpoint and documentation workflow. See the
  [changelog](CHANGELOG.md) and [agent guide](AGENTS.md).
