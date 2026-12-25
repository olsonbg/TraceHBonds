# TraceHBonds command-line usability review

Review from the perspective of a molecular dynamics researcher who knows
LAMMPS and basic shell commands but has never read TraceHBonds source.
Can they choose the right tool, run a calculation, spot incomplete results
and reproduce their interpretation in a script?

Use this rubric with `$cli-ux-review` or for a manual review. A preview
plans the work. A review gives findings in chat. Save a report only on
request. Keep implementation and roadmap changes separate.

```text
$cli-ux-review preview changes since v3.2.0
$cli-ux-review help-messages
$cli-ux-review FreeVolume diagnostics
$cli-ux-review PairDist
$cli-ux-review report
$cli-ux-review refresh PairDist
```

## Evidence and scope

- Start with [usage and migration](README.md), [recent changes](CHANGELOG.md)
  and the relevant [regression checks](TESTING.md). For a release comparison,
  record tag, target commit, local changes and actual build provenance.
  Distinguish changes since a release from changes since the last push.
- Run the [CLI regression suite](TESTING.md#ux07-cross-executable-cli-regression-suite)
  for repeatable coverage of the original nine findings. Inspect the generated
  `help-examples/` captures and compare them with the guide for the current review.
- Compare [shared help](src/help.cpp) with [analysis parsing](src/CommandLine.cpp),
  [MolAssign](src/molAssignMain.cpp) and [PairDist](src/pairDistMain.cpp).
  Check the rendered help at a typical 80-column terminal and when piped.
  Can a user find prerequisites, defaults, units, conflicts and an example?
- Use a verified build and disposable copies of small synthetic fixtures
  outside the checkout. Keep `datafiles/` and previous results untouched.
  Capture command, worker count, stdout, stderr, status and output files.
  Use [test sources](tests/) as fixture recipes. Some test drivers write
  into their build directory, so inspect them before reuse.

## Tasks for a full review

For a focused review, select the relevant rows and shared contracts.
For each task try a successful run, a likely mistake and the suggested recovery.

| Tool | Researcher's task | What to verify |
| --- | --- | --- |
| TraceHBonds | Get a bond list from LAMMPS or ARC/MDF, then calculate lifetimes. | Explain hydrogen and acceptor force fields, distance and angle conventions and the contiguous selection required by `--lifetime` and `--all`. A successful zero-bond run can omit the list. |
| FreeVolume | Measure whole-cell fractional free volume (FFV), then add pockets. | Identify missing atom types in the required plain-text `--atom-radii` file. Distinguish `--probe-radius` in Å from a diameter. Separate legacy and confidence stopping, capped estimates, pocket resolution and group integration. |
| MolAssign | Export a map, rewrite data and dump files, then extract one molecule. | Verify original atom IDs and map readback. Explain existing destination errors and which earlier outputs can survive a later failure. Check malformed rows even for excluded atoms. |
| PairDist | Validate a trajectory, calculate a mean, then compare per-frame and type-filtered curves. | Omitting both `--bin-width` and `--rmax` validates input. Providing both calculates curves. Explain periodic cutoff limits, partial final bins, population changes and the difference between type partials and molecule components. |
| TraceHBondsLegacy | Reproduce an older combined command and migrate it to a dedicated tool. | Identify legacy range-file requirements, row grouping, defaults and historical exit behavior. Check that migration examples specify newly required inputs. |

## Shared contracts and interpretation

- **Molecule membership.** The four dedicated tools require exactly one
  LAMMPS source. Compare `--molecules FILE`, `--use-molecule-ids` and
  `--molecules-from-bonds`. Explain zero IDs and disconnected atoms.
  Membership comes from topology. Changing dump `mol` values cannot change it.
- **Frame identity.** Try `--frames 2,5` on a five-frame trajectory with
  nonconsecutive timesteps. Positions are one-based in file order.
  TraceHBonds list labels are 1 and 4. FreeVolume JSON identifies frames
  2 and 5 even if workers finish out of order. Verify skipped frames are
  validated and lifetime gaps rejected. See [frame checks](tests/check_analysis_frames.py).
- **FreeVolume output.** Compare cell-only, `--analyze-pockets` and combined
  `--json FILE` runs. Check that a failed run preserves an existing destination
  and withholds new combined JSON. Input compression follows file signatures.
  Combined output compression follows the suffix. Check how unavailable
  codecs are explained. See [JSON checks](tests/check_volume_json.py).
- **PairDist interpretation.** Check column order and dimensions against
  [the mathematical conventions](docs/PairDist.md). For distance in Å,
  R(r) is in Å⁻¹, g(r) is dimensionless and G(r) is in Å⁻². Check equal
  averaging of individually normalized frames, unit weights and component
  sums. The intermolecular G(r) term carries the background subtraction.
  Keep numeric stdout usable when setup messages go to stderr.
- **Failure and recovery.** Try a malformed second frame and a truncated
  compressed file. Look for the filename, one-based file line, frame and
  frame line where applicable. Check for interleaved warnings with four
  workers. Dedicated tools exit 1 on input failure. Flag any ambiguity
  about partial stdout or files. See [reader status cases](tests/audit_reader_status.py).
- **Compatibility.** [Version checks](tests/check_version.py) specify
  standalone `--version` on stdout with status 0 and `--v` as verbose.
  Help currently exits 1 and uses stderr for TraceHBonds and Legacy,
  stdout for the other three. Describe script impact before proposing changes.

## Priority and reporting

| Priority | Impact |
| --- | --- |
| P0 | Silent scientific misinterpretation, data loss or incomplete results presented as complete |
| P1 | A common task is blocked or a script cannot reliably detect failure |
| P2 | A recoverable error, ambiguous unit or missing example causes avoidable retries |
| P3 | Wording or layout polish with little effect on task completion |

Rank by demonstrated consequences. Mark suspected numerical defects for
separate scientific validation. For each finding include an ID, affected
tool and task, exact evidence, impact, proposed wording or behavior,
compatibility risk and a regression check. Separate observed failures from
source-only concerns and identify untested cases. On refresh reuse finding IDs.
