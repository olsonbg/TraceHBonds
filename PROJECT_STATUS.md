# TraceHBonds handoff

**4.1.0 candidate tested** on `docs/v4.1.0-release`. Request approval
to fast-forward local master from `00b1d04`. The proposed signed tag
targets [tested commit](TESTING.md#version-410-candidate) `706e96e`.
The following commit records validation only. Tagging, atomic dry run,
push and source release each require separate approval. Refresh the
publication audit for the final branch and tag.

**PD13 merged** into local master at `00b1d04`. The
[plotter](scripts/plot_pairdist.py) uses solid lines for all curves.

**Rendering support merged** into local master at `3b7646c`.
Blender checks are complete for chains and pockets.
POV-Ray support is retired. The legacy export and example remain available.
[Deferred work](TASKS.md#decisions-and-deferred-work) still includes
Windows builds and serial fallback. No scheduled tasks remain.

The [agent guide](AGENTS.md#blender-scripts) summarizes the Blender checks
and memory limits.

**UX08 merged** into local master at `1edb88d`.
The archive matched the originals and checksums passed in
`build/work/ux08-archive.ZMMFgq/check.log`.
All four tools report the full LAMMPS count on stderr and accept the
[consistent option names and aliases](README.md#molecule). Shared
abbreviations such as `--molecules-from-` are now ambiguous.
[Release CI, CLI and stdout comparisons](TESTING.md#ux08-lammps-molecule-totals)
passed with Zstd enabled. See `build/work/ux08/docs.SOlpJa/` for the
successful documentation checks and nine existing warnings for
undocumented members in ResultFile.h and OutputStatus.h.

**BL12, BL13 and UX08 roadmap merged** on local master at `1401a4d`.
The BL12 and BL13 archives matched the originals. All checksums passed
in `build/work/ux08/archive.4SBURC/check.log`.

**BL13 integrated** from `2b6022f`.
Both Blender launchers now require version 5. The old renderers and
`tubewithcaps.py` are retired. The shared color map retains the Moreland
implementation and credits. [Checks](TESTING.md#bl13-blender-5-cleanup)
passed on 5.3.1 with twelve identical rendered views.

**BL12 integrated** from `0176d04`.
The [example](README.md#try-the-freevolume-example) and
[measurements](TESTING.md#bl12-pocket-import-benchmarks) cover points,
unwrapped surfaces and a 331,776-probe lattice. See `build/work/bl12/`
under `run.Qow6Zb/` and `check.Rxvwih/`. Use the saved PIB export in
`pib.mm6LRj/` to repeat the comparison. Its largest group exceeds the
default voxel budget even at resolution 4. Filter before baking.

**BL11 merged** at `0b117a3` from `32b730f`.
Archive `build/archives/bl11-0b117a3.tar.zst` matched the originals and
checksums passed in `build/work/bl12/archive.xRKsg2/check.log`.
[Colors and filters](README.md#pocket-colors-and-filters) live in
`blender/pocket_style.py` and `blender/freevolume_preview.py`.
[Blender checks](TESTING.md#bl11-pocket-colors-and-filters) passed in
`build/work/bl11/test.XG7ZJc/`. Colored clouds require Material Preview
to show per-point colors. The ID palette repeats every 32 groups.

FreeVolume now shares the chain orbit and lighting in
`blender/hbond_presentation.py`. Frames 1 and 31 passed for both modes
in `build/work/bl11/test.ewRZqR/` and chains in `build/work/bl06/run.jhCqNG/`.

Matching filter bounds now set color endpoints. Omitted endpoints use
the full frame. Blender 5.3.1 suites and both render modes passed in
`build/work/bl11/test.lB5q2w/`.

Volume and count use the same diverging palette as chains. The optional
`--white` uses source units. Blender 5.3.1 checks and renders passed in
`build/work/bl11/test.Gf3lQ1/` and `build/work/bl06/run.w5KPzg/`.

**BL10 merged** at `32b730f` from `fbcc18a`.
Archive `build/archives/bl10-32b730f.tar.zst` matched the originals and
checksums passed in `build/work/bl11/archive.YNcFUH/check.log`.
The [surface importer](README.md#periodic-pocket-placement) supports
`--placement cell` and `--placement unwrap`. Exported positions remain
the default. See `blender/pocket_placement.py` for the R09 axis rules.
[Replay and mesh checks](TESTING.md#bl10-periodic-pocket-placement) passed
in `build/work/bl10/`. Clipping uses extra memory. A full-period axis
can occur without a winding cycle.

**BL09 merged** at `fbcc18a` from `1cd0e6e`.
Archive `build/archives/bl09-fbcc18a.tar.zst` matched the originals and
checksums passed in `build/work/bl10/archive.ml40gE/check.log`.
[Surface mode](README.md#freevolume-pocket-meshes) uses
`blender/freevolume_preview.py` and `blender/pocket_mesh.py` to bake
one sparse SDF mesh per group. Point preview remains the default.
[Checks](TESTING.md#bl09-freevolume-pocket-meshes) passed in Blender
5.3.1. See `build/work/bl09/run.D2Vfb5/` for the saved scene and
331,776-probe run. Process RSS varies within the geometry budgets. Positions
remain as exported and groups can span cell boundaries.

**BL08 merged** at `1cd0e6e` from `d6f7377`.
Archive `build/archives/bl08-1cd0e6e.tar.zst` matched the originals and
checksums passed in `build/work/bl09/archive.pBEFWk/check.log`.
[Blender 5.3.1 comparison](TESTING.md#bl08-pocket-surface-comparison)
covers an isolated sphere, overlapping pair and 110,592-probe lattice.
See `build/work/bl08/run.LEq4ZC/` and `run.vj0XAI/` for individual logs.
Recommend Points to SDF Grid at eight voxels per radius for surface
accuracy when memory permits. BL07 remains the user-facing preview.

**BL07 merged** at `d6f7377` from `b11a45d`.
Archive `build/archives/bl07-d6f7377.tar.zst` matched the originals and
checksums passed in `build/work/bl08/archive.alRWPw/check.log`.
The [FreeVolume importer](README.md#freevolume-point-preview) dispatches
to `blender/freevolume_preview.py` on Blender 5. It streams plain JSON
and stores group IDs on one point cloud. [Checks](TESTING.md#bl07-freevolume-preview)
passed on 5.3.1 including a million probes. See `build/work/bl07/test.7JUw9u/`
for the saved scene, screenshots and logs. The preview uses exported
positions and requires native PointCloud.resize support.

**BL06 merged** at `b11a45d` from `5872073`.
Archive `build/archives/bl06-b11a45d.tar.zst` matched the originals and
checksums passed in `build/work/bl07/archive.s1RrSe/check.log`.
The [workflow](README.md#blender) includes a small fixture and
`bash tests/blender.sh`. [Checks](TESTING.md#bl06-blender-workflow) passed
in Blender 5.3.1 on synthetic, historical and freshly exported inputs.
Under `build/work/bl06/`, see `run.bvJ10Q/` and `run.k7eA1y/` for PNGs
and `build.U8ormN/ci.log` for Linux CI. Visual comparison is qualitative.

**BL05 merged** at `5872073` from `dbb407f`.
Archive `build/archives/bl05-5872073.tar.zst` matched the originals and
checksums passed in `build/work/bl06/archive.LKMJou/check.log`.
`blender/hbond_structure.py` handles the optional structure file.
Length collections now sort numerically. [Blender checks](TESTING.md#bl05-chemical-overlay)
passed on synthetic inputs and the full reference pair. See
`build/work/bl05/gui.uzchoF/Overlay.blend` and `preview.EZjyTU/view1.png`
under the same milestone. Periodic images can differ. Hide Structure
to see obscured chains.

**BL04 merged** at `dbb407f` from `a7afdce`.
Archive `build/archives/bl04-dbb407f.tar.zst` matched the originals and
checksums passed in `build/work/bl05/archive.vPIndX/`.
`blender/hbond_presentation.py` restores the palette, cell and orbit.
[Blender checks](TESTING.md#bl04-blender-presentation) passed on 199 meshes.
See `build/work/bl04/render.bH2W7P/` for previews and `gui.dPI1Np/` for
the saved scene and matching collapsed Outliner screenshots. Background
imports skip UI changes. Chemical overlays remain pending.

**BL03 merged** at `a7afdce` from `15f73eb`.
Archive `build/archives/bl03-a7afdce.tar.zst` matched the originals and
checksums passed in `build/work/bl04/archive.hvJDLR/`.
The Blender importer groups paths by original atom count. `blender/tubes.py`
joins loop rings without caps. [Checks](TESTING.md#bl03-chain-and-loop-collections)
passed on 197 chains and two loops in Blender 5.3.1. See
`build/work/bl03/test.PYkpUI/`. Closure is inferred from matching endpoint
coordinates and labels. Periodic displacements remain open. A future
explicit writer flag would require a separate compatibility review.

**BL02 merged** at `15f73eb`. Archive `build/archives/bl02-15f73eb.tar.zst`
matched the original and all checksums passed in `build/work/bl03/archive.S9HLQ6/`.
BL02 was developed on `feature/bl02-capped-tubes` from local master
`0458e57`. The Blender 5 importer uses `blender/tubes.py` for smooth
meshes with shared hemisphere rings. [Geometry checks](TESTING.md#bl02-capped-tubes)
passed on synthetic paths and all 199 reference meshes. See
`build/work/bl02/test.hqv92A/`. Loop ends remain capped until BL03.

**BL01 merged** by local fast-forward from `ffdb9e5` to `0458e57`.
Archive `build/archives/bl01-0458e57.tar.zst` compared successfully and
the full checksum check passed in `build/work/bl02/archive.ZjpYow/`.
The [Blender roadmap](TASKS.md#blender-visualization) covers BL01–BL12.
The Blender 5 path in `blender/hbchain.py` uses `blender/hbond_scene.py`
for isolated curve previews. [Headless checks](TESTING.md#bl01-blender-import)
and the 199-chain import passed on 5.3.1. See `build/work/bl01/verify.yUKazJ/`.
The separate agent-guidance branch remains independent.

**M35 complete.** [TraceHBonds 4.0.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v4.0.0)
was published on 25 December 2026 UTC. [Release verification](TESTING.md#m35-release-verification)
confirmed the notes and both source archives. The signed tag at `40918ad`
retains the Doxygen 1.9.8 link issue. GitHub master passed CI after
the [manual fix](TESTING.md#m35-manual-compatibility) at `a80766d`.

M35 verification merged at `4c8cd2e` and is in `origin/master` at `ffdb9e5`.

[TraceHBonds 3.2.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.2.0)
was published on 25 December 2026 UTC. The signed tag `v3.2.0` points to
`a0c87905e87e938d9c3daeb7c3d528433d1d48f1`. [M28 verification](TESTING.md#m28-release-verification)
confirmed the notes and both source archives.

[TraceHBonds 3.1.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.1.0)
was published on 25 December 2026 UTC. The signed tag `v3.1.0` points to
the M21-tested commit `b2170c60f307b71dc5b9bab442309e3794e8f23f`.

[TraceHBonds 3.0.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.0.0) was published on 24 December 2026.
The published signed tag `v3.0.0` points to
`74ed28ba807115e1449aba7a4001a5debb7e3f0f`.
The verified local signed tag
`post-roadmap-baseline` still points to `6956135f502d2e8e1af63e7e281d64c54fabc032`.

TraceHBonds (main.cpp)
and FreeVolume (freeVolumeMain.cpp)
link TraceCore. Their entry points select a mode for RunCommandLine in
[src/CommandLine.cpp](src/CommandLine.cpp), which owns options and workers.
[MolAssign](src/molAssignMain.cpp) links TraceCore and calls
ReadLAMMPSConnections directly without starting analysis workers.

[PairDist](src/pairDistMain.cpp) uses TraceCore to select LAMMPS frames
and calculate [molecular components](docs/PairDist.md#molecular-components)
and [type partials](docs/PairDist.md#atom-type-partials) alongside totals
as [means or individual tables](docs/PairDist.md#frame-averaging).

**PairDist complete.** All twelve [PairDist milestones](TASKS.md#pairdist)
are on local `master`. The PD12 merge fast-forwarded `master` from
`e024329` to the verified, GPG-signed benchmark commit `813782c`.
The release includes PairDist.

[Hosted CI](TESTING.md#m28-atomic-push-and-hosted-ci) passed on GitHub
`master` at `637d550`. The original tag run failed the manual link check.
The tagged sources lack the later Doxygen fix.

**M35 publication** — M34 fast-forwarded local `master` to `771a998`.
The approved atomic push updated GitHub `master` and created `v4.0.0`
at `40918ad`. Both CI runs passed builds and calculation tests but failed
the manual link check. Only `master` received the subsequent fix.

**M34** — Local `master` fast-forwarded from `c48957c` to
M33 at `67dd504`. The [publication audit](TESTING.md#m34-publication-audit)
found no blockers across 50 outgoing commits. All 119 archive checksums
passed, including `build/archives/m33.tar.zst`. The signed
annotated `v4.0.0` tag verified at the M33-tested commit `40918ad`.
The signed `v3.2.0` tag remains unchanged.

**M33** — Local `master` fast-forwarded from `3143552` to M32 at `c48957c`.
All 118 archive checksums passed, including `build/archives/m32.tar.zst`.
The [4.0.0 release notes](RELEASE_NOTES_4.0.0.md) and migration guidance
are in the tested, signed candidate `40918ad9a5f9b3650bd06c57bf92df9d363bb849`.
[Isolated Release CI, manuals and numerical checks](TESTING.md#m33-version-400-and-migration-documentation)
passed. The subsequent evidence commit is outside the candidate.
The signed `v3.2.0` tag still resolves to `a0c8790`.

**M32** — Local `master` fast-forwarded from `bcf01fa` to M31 at `3143552`.
All 117 archive checksums passed, including `build/archives/m31.tar.zst`.
[Release CI and numerical regression](TESTING.md#m32-dedicated-tool-regression)
passed. All 33 replay trials and 80 follow-up runs matched. One-worker
BigTest remained slightly slower by median in paired runs. Keep the
timing ranges and affinity check in view when comparing later builds.
Version remains 3.2.0 pending M33.

**M31** — Local `master` fast-forwarded from `2b6551d` to M30 at `bcf01fa`.
All 116 archive checksums passed, including `build/archives/m30.tar.zst`.
Four commits through `6370ba3` removed combined-only code from TraceCore.
FreeVolume retains both cell stopping rules. The [M31 checks](TESTING.md#m31-tracecore-cleanup)
include a single replay per configuration. Keep the M29 baseline and
inputs for the full M32 regression and repeated timings.

**M30** — Local `master` fast-forwarded from `3b1f713` to `2b6551d`.
All 115 archive checksums passed, including `build/archives/m29.tar.zst`.
M30 removed the combined target and entry point. No TraceCore
code changed. [Release CI and baseline comparisons](TESTING.md#m30-four-tool-build)
passed. Keep the historical test script out of active CI. Follow the
[M31 inventory](docs/LegacyRetirement.md#m31-tracecore-boundaries) for cleanup.

**M29** — Local `master` fast-forwarded from `a6f2e9a` to the 4.0.0
roadmap at `3b1f713`. M29 tested all five tools. The [audit](docs/LegacyRetirement.md)
records the incomplete-assignment crash in both Legacy builds and the
dedicated validation. The help test now uses the
fixture `default-1/dump`. Retain exhaustive grid checks during M31.
Release CI, 86 reader comparisons and the [M32 baseline](TESTING.md#m29-compatibility-and-retirement-baseline)
passed. Keep `build/work/m29/` and its replay inputs available for M32.

**CLI usability roadmap complete.** Local `master` includes all seven
[CLI milestones](TASKS.md#cli-usability). The UX07 merge fast-forwarded
`master` from `60c7311` to the verified, GPG-signed commit `2d1dcb8`.
All 114 archive checksums passed after archiving `build/archives/ux07.tar.zst`.
No further CLI milestones are scheduled. The changes remain local.

**UX07** — Local `master` fast-forwarded from `1e969b0` to UX06 at
`60c7311`. All 113 archive checksums passed after archiving UX06.
The [CLI suite](TESTING.md#ux07-cross-executable-cli-regression-suite)
covers all nine findings across five executables. The standalone run
and full Release CI passed. See `build/work/ux07/final-cli.log` and
`build/work/ux07/ci.log`. No application code changed.

**UX06** — Local `master` fast-forwarded from `25cd528` to UX05 at
`1e969b0`. All 112 archive checksums passed after archiving UX05.
All five tools print shell continuations. Legacy demonstrates both
migration paths and specifies the full ARC filename and companion MDF.
Release CI, the [16 example runs](TESTING.md#ux06-help-and-migration-examples) and
comparison with UX05 passed. See `build/work/ux06/`.

**UX05** — Local `master` fast-forwarded from `4ea69ec` to UX04 at
`25cd528`. All 111 archive checksums passed after archiving UX04.
FreeVolume publishes complete summaries and labels cell percentages
and pocket fractions separately. Release CI and [UX05 checks](TESTING.md#ux05-freevolume-worker-messages)
passed. The reader audit now uses a valid positive cutoff for zero bonds.
See `build/work/ux05/` for comparisons and the original failed control.

**UX04** — Local `master` fast-forwarded from `1faaf6b` to UX03 at
`4ea69ec`. All 110 archive checksums passed after archiving UX03.
All four dedicated tools reject recognized options used as separate
filename values. Explicit paths and attached values remain available.
Legacy parsing is unchanged. Both Release CI runs and [UX04 checks](TESTING.md#ux04-required-filename-arguments)
passed. See `build/work/ux04/final-ci.log` and `compare/`.

**UX03** — Local `master` fast-forwarded from `529e8d3` to UX02 at
`1faaf6b`. All 109 archive checksums passed after archiving UX02.
TraceHBonds and FreeVolume require explicit `--overwrite` to replace
results. Publication is per file. MolAssign checks all paths first and
still requires new files. Release CI and [UX03 comparisons](TESTING.md#ux03-output-collisions-and-partial-results)
passed. See `build/work/ux03/`.

**UX02** — Local `master` includes UX01 at `529e8d3`. All 108 archive
checksums passed after archiving UX01. Dedicated TraceHBonds and FreeVolume
report incomplete output after draining jobs. Partial files can remain.
See [UX02 checks](TESTING.md#ux02-output-failure-reporting) and
`build/work/ux02/`.

**UX01** — Local `master` includes the [CLI roadmap](TASKS.md#cli-usability)
at `5d5b1e7`. Dedicated TraceHBonds rejects missing and malformed cutoffs
and positional arguments before worker startup. The strict angle comparison
requires a cutoff below 180 degrees. Legacy parsing is unchanged.
Release CI and [UX01 checks](TESTING.md#ux01-tracehbonds-argument-validation)
passed. See `build/work/ux01/`.

**R25** — The [topology cleanup](TASKS.md#r25-topology-cleanup) merge
fast-forwarded local `master` from R24 at `b228af5` to the verified,
GPG-signed commit `c928a22`. All 107 archive checksums passed after
archiving R25. TraceCore now releases the three owning vectors in
`DeleteTopology`. Callers retain their cleanup points.
Release CI and all five tools' sanitizer checks passed. See
[R25 results](TESTING.md#r25-topology-cleanup) and `build/work/r25/`.
No push authorized.

**R24** — Local `master` includes R26 at `dbabea0`. All 105 archive
checksums passed after archiving R26. The four dedicated tools share
molecule source validation in TraceCore. Legacy parsing stays separate.
The first CI run exposed interleaved worker and reader messages, fixed
separately in `128bb89`. See [R24 results](TESTING.md#r24-molecule-source-validation)
and `build/work/r24/`. No push authorized.

**R26** — Local `master` includes FV19 at `8125ba3`. All 104 archive
checksums passed after archiving FV19. TraceCore recognizes Zstd input
by signature and checks decoder completion. See [R26 validation](TESTING.md#r26-shared-zstd-input)
and `build/work/r26/`. No push authorized.

**FV19** — Local `master` includes FV18 and the roadmap at `8c735b9`.
All 103 archive checksums passed after archiving FV18. FreeVolume now
supports optional Zstd JSON output. All 30 seeded PIB results matched FV18
by frame ID. See [FV19 checks](TESTING.md#fv19-zstd-json-output) and
`build/work/fv19/`. No push authorized.

**FV18** — Local `master` includes FV17 and the roadmap at `1f70e81`.
FreeVolume streams gzip, bzip2 and XZ output based on the final filename
suffix. All 24 seeded PIB runs matched by frame ID. See [FV18 checks](TESTING.md#fv18-compressed-trajectory-json)
and `build/work/fv18/`. All 102 archive checksums passed after archiving
FV17. No push authorized.

**FV17** — R23 and the audit roadmap fast-forwarded local `master` to
`4626c6a`. All 101 archive checksums passed after archiving R23.
FreeVolume now accepts `--json FILE` for one array of selected cells with
optional pockets. Workers stream in completion order. Publication requires
a fresh path and hard link support. See [FV17 validation](TESTING.md#fv17-trajectory-json)
and `build/work/fv17/`. The R23 comparison fix is separate at `ed73df7`.
No push authorized.

**R23** — Local `master` includes R22 at `0ac2137`. The feature branch
includes the signed audit schedule `458aebf`. TraceCore shares one parser
across PairDist, FreeVolume and TraceHBonds. Both readers validate all
frames and queue selected snapshots as they load. Lifetime analysis
uses the first selected slot and rejects gaps before workers start.
See [R23 validation](TESTING.md#r23-frame-selection) and `build/work/r23/`.
All 100 archive checksums passed after archiving R22. No push authorized.

**R22** — The [shared code audit](docs/SharedCodeAudit.md) recommends
extracting PairDist's frame rules first. Keep source positions distinct
from selected slots and check lifetime continuity for `--all` as well as
`--lifetime`. No executable behavior changed.

Focused checks using the R21d Release binaries passed for linkage, CLI,
molecule sources, MolAssign rewrites, PairDist selection and job ordering,
FreeVolume radii, legacy cleanup, reader diagnostics and 160 malformed
CAR/ARC cases. The initial molecule check lacked the test driver. The
rerun used the R21d driver and seed shim in a fresh directory. See
`build/work/r22/`. All 99 local archive checksums passed.

**R21d** — Local `master` includes `8c3bdcd`. TraceCore now links
Boost.Iostreams publicly through its CMake target. The [Boost discovery checks](TESTING.md#r21d-boost-discovery)
cover current CMake, 3.10.3 and Ubuntu 24.04. The local Release build
has no compiler or CMP0167 warnings. The forced CMake 3.10.3 fallback
warns about Boost 1.91. See `build/work/r21d/`.

**R21c** — Local `master` includes `9f6d8d9`. All four exits from doArcFile
now release the owned topology in the same order. Both [legacy leak probes](TESTING.md#r21c-legacy-topology-leak)
and Linux CI passed. Output and exit status matched R21b. See
`build/work/r21c/`.

**R21b** — Local `master` includes `fef053a`. [Pointer cleanup](TESTING.md#r21b-pointer-cleanup) now empties
the owning vector. Release, Linux CI, sanitizer and manual checks passed.
The separate sanitizer build reproduced an existing MDF reader warning.
Evidence is in `build/work/r21b/`.

**R21a** — Local `master` includes `f948c80`. The [histogram header check](TESTING.md#r21a-histogram-header-guard)
passed with GCC and Clang. The GCC Release build and Linux CI passed.
All 24 histogram files matched the R21 baseline. See `build/work/r21a/`.

**R21** — Local `master` includes the report and roadmap at `a154a08`. Release and
Linux CI passed. Both compiler warnings reproduced. LeakSanitizer confirmed
a separate leak when TraceHBondsLegacy loads topology without selecting a
calculation. See the [R21 report](TESTING.md#r21-compiler-warning-investigation)
and local evidence in `build/work/r21/`.

**MolAssign complete.** Local `master` fast-forwarded
from MA05 (`425d982`) to [MA06](TASKS.md#ma06-regression-checks-performance-and-documentation)
(`17729fc`). The 3.1.0 release includes these changes.

**Previous release.** [M18 verification](TESTING.md#m18-release-verification)
confirmed the release notes and both source archives. Hosted CI passed
after the manual dependency fix for 3.0.0.

Preserve legacy behavior and overlap between reading and calculation.

## Decisions and open questions

- [MA05](README.md#extract-molecules-from-a-data-file) shares the MA04
  selection across all outputs. PlanLAMMPSSubset checks references and
  counts before writing. Keep input stable across all three data reads.
- [MA04](README.md#extract-molecules-from-a-trajectory) selects assigned
  molecule IDs once. Validate every input row before filtering.
- Keep frame stamping for duplicate detection.
- [MA03](README.md#rewrite-a-lammps-trajectory) uses RewriteLAMMPSTrajectory
  in TraceCore. Reuse its per-frame column lookup and ID validation when
  filtering rows. All input frames currently require the full topology.
- [MA02](README.md#rewrite-a-lammps-data-file) streams a second pass
  using atom lines from TraceCore. Keep input stable. Range IDs must
  be positive for data output so readback preserves the map.
- [MA01](README.md#molassign) supports `--output-map FILE` with any
  of the three topology sources. It writes a new file in ascending atom
  ID order.
- [R20](TASKS.md#r20-automatic-molecule-identification-from-bond-connectivity)
  adds `--molecules-from-bonds`. Iterative traversal of the original
  topology numbers components by minimum atom ID, starting at 1.
  Crosslinks join components. Membership stays fixed across frames.
- [R19](TASKS.md#r19-lammps-data-file-molecule-ids) exposes a fixed
  `LammpsMoleculeMap` through TraceCore's `ReadLAMMPSConnections`.
  `--use-molecule-ids` preserves positive data IDs. Zero-ID atoms get
  separate unused IDs in ascending atom ID order. Dump molecule IDs are ignored.
- [PairDist](TASKS.md#pairdist) has [PD01 conventions](docs/PairDist.md)
  and [PD03 frame selection](docs/PairDist.md#frame-selection).
  Average each function and component over selected LAMMPS frames
  after normalizing each frame separately.
  Use unit weights throughout, including atom-type partials. Leave X-ray
  and neutron scattering to Debyer.
  [Type selection](docs/PairDist.md#atom-type-selection) preserves molecule
  IDs from the complete topology and normalizes by the retained population.
- TraceHBonds and FreeVolume exit 1 on topology or trajectory failure.
  Valid zero-bond runs exit 0 without a list. TraceHBondsLegacy still
  ignores coordinator failures. Changing that policy requires a separate decision.
- FV08 found bulk stability only for the 0.60 Å probe in the PIB study.
  Every radius still showed mergers and new pockets. Keep pocket resolution
  unverified unless separately validated. No universal density was established.
- FV07 reports FFV on stdout. Add `--analyze-pockets` for grouping and JSON.
  FV09 retains legacy cell stopping by default. Optional
  `--cell-stopping confidence` targets FFV precision alone. Report the
  cell outcome separately from pocket resolution and group caps.
- Use the local tag `pre-split-baseline` at `2fb1d1a` for both calculations.
  It includes the existing CMake, CPU selection, free-volume and Blender work.
  The original freevolume branch was left at `921477f`.
- Keep the legacy CLI intact, including mixed flags. Dedicated CLIs share
  input and verbosity options and reject conflicting flags with guidance.
  FreeVolume requires -i, -t, --atom-radii FILE and one molecule source
  (`-m FILE`, `--use-molecule-ids` or `--molecules-from-bonds`). Only LAMMPS
  dispatches free volume. It accepts --freevolume and uses fixed output filenames. The
  dedicated TraceHBonds rejects --freevolume and requires an explicit mode.
  See [migration](README.md#free-volume) and [validation](TESTING.md#m10-final-validation).
- Keep baseline outputs local. Establish variability before setting numerical
  or performance thresholds. See [maintenance](MAINTENANCE.md) for recovery.

## Validation

**M28** — Verified 30 outgoing commit signatures and the release tag.
The audit found no publication blockers. Evidence is in `build/work/m28/`.

**M27** — Local master includes the audit and tag verification at
`5fe0447`. Verified the archive `build/archives/m27.tar.zst`.

**M26** — [Isolated regression](TESTING.md#m26-clean-build-and-final-regression-testing)
passed for Linux CI, manuals, 3.1.0 comparisons and independent PairDist
references. Verified the archive `build/archives/m26.tar.zst`.
The M26 changes are documentation only.
Revalidate any revised candidate before tagging.

**M25** — [Version and documentation checks](TESTING.md#m25-version-and-release-documentation)
passed for all five tools, Linux CI, both manual formats and the PairDist
example. Verified the archive
`build/archives/m25.tar.zst` including logs and example output. Only the
version and PairDist help changed in the executables.

**M24** — [Compatibility checks](TESTING.md#m24-compatibility-review)
against signed `v3.1.0` passed for all four existing tools. Added coverage
for unspecified LAMMPS boundaries and legacy failure status. No production
code changed. Verified the comparison archive
`build/archives/m24.tar.zst`.

**PD12** — [Worker scaling](TESTING.md#pd12-pairdist-worker-scaling)
and Linux CI passed. All 18 runs matched the corresponding one-worker
output. Four workers gave a 3.88× median speedup on both the 501-frame PIB
and 459-frame BigTest trajectories. The host had six CPUs, so eight
workers were skipped. The verified local archive `build/archives/pd12.tar.zst`
contains the trial logs, scripts and results.

**PD11** — [Type selection checks](TESTING.md#pd11-atom-type-selection)
passed for both filters, changing volumes and bond-derived membership.
Filtered PIB and BigTest agreed with independent counts and Debyer.
Unfiltered output matched PD10. The focused regression passed again
before the merge. The verified local archive `build/archives/pd11.tar.zst`
contains the Linux CI, external comparison and documentation results.

**PD10** — [Independent validation](TESTING.md#pd10-independent-pairdist-validation)
passed on two PIB and two BigTest frames. Independent counts matched every
table. Debyer totals matched after midpoint conversion with double-precision
square roots. See `build/work/pd10/` for the initial boundary discrepancy,
repeat runs, Linux CI and documentation checks. No calculation changed.

**PD09** — [Type partial checks](TESTING.md#pd09-atom-type-partials)
and Linux CI passed. All 15 PIB type tables reconstructed all nine curves.
Mean and per-frame output matched across one and four workers. See
`build/work/pd09/`.

**PD08** — [Worker checks](TESTING.md#pd08-concurrent-frame-processing)
and Linux CI passed, including forced out-of-order returns and failures.
PIB and the 1,056-frame fixture matched PD07 byte for byte with one and
four workers. See `build/work/pd08/`.

**PD07** — [Grid checks and timings](TESTING.md#pd07-periodic-grid-acceleration)
passed with exact integer counts, identical FreeVolume replays and Linux CI.
Median speedups for frame 1 at cutoff 10 were 2.61× on PIB and 5.50× on
BigTest. See `build/work/pd07/`.

**PD06** — [Averaging checks](TESTING.md#pd06-frame-averaging-and-output)
passed for changing volumes and all three molecule sources. PIB frames
1 and 501 matched PD05 individually and their calculated means agreed.
Linux CI, HTML and LaTeX checks and PDF generation passed.
See `build/work/pd06/`.

**PD05** — [Component checks](TESTING.md#pd05-molecular-components)
passed for all three molecule sources. All 100 PIB bins retained PD04
totals. Linux CI passed. Documentation passed after matching the TeX
tools and documenting individual fields. See `build/work/pd05/`.

**PD04** — [Reference checks](TESTING.md#pd04-reference-pair-counting)
passed for all 11 analytical bins, decimal edges and changing boxes.
Linux CI and manuals passed. Frame 1 of the 501-frame PIB dump produced
100 bins. See `build/work/pd04/`.

**PD03** — [Selection checks](TESTING.md#pd03-standalone-executable-and-frame-selection)
passed with all three molecule sources. The 501-frame PIB dump yielded
43 distinct requested frames. Linux CI, all five version and linkage
checks and the manuals passed. Logs are in `build/work/pd03/`.

**PD02** — [Reader checks](TESTING.md#pd02-reusable-lammps-frame-reader)
passed, including Linux CI, snapshot and indexing checks, trajectory
errors, diagnostic locations and exit status. All 501 seeded PIB frames
matched the M21 reference with one and four workers. See
`build/work/pd02/final-*.log`.

**PD01** — The [independent reference check](TESTING.md#pd01-pairdist-reference-cases)
matched all 11 bins in six cases exactly.

**M23** — The [refreshed audit](TESTING.md#m23-publication-audit)
covered the signed tag and all 23 commits through the M22 merge at
`1568fd2`. The [atomic push and hosted checks](TESTING.md#m23-atomic-push-and-hosted-ci)
passed for both `master` and `v3.1.0`.
The verified M22 archive is `build/archives/m22.tar.zst`.

**M22** — The [audit](TESTING.md#m22-publication-audit) found no blockers
through `1fe973d`. All 21 outgoing signatures verified. The verified M21 archive is
`build/archives/m21.tar.zst`.

**M21** — [Isolated Release checks](TESTING.md#m21-clean-build-and-regression-testing)
passed in `build/work/m21/`. All 36 MolAssign outputs matched MA06.
One- and four-worker numerical results matched 3.0.0 after checking
source-dependent molecule labels separately against MA06 maps.

**M20** — [Release checks](TESTING.md#m20-version-and-release-documentation)
passed in `build/work/m20/`, including all four version and help reports,
Linux CI, the MolAssign example and both manuals. The verified
archive is `build/archives/m20.tar.zst`.

**M19** — [Compatibility checks](TESTING.md#m19-compatibility-review)
against signed `v3.0.0` passed after restoring range option prefixes,
positive signs and trailing comments. Repeated IDs now join ranges in
TraceHBonds and can change switch counts. Incomplete files can still
crash TraceHBondsLegacy. This predates M19 and is tracked separately.
The verified private archive is `build/archives/m19.tar.zst`.

**MA06** — [Regression and timing](TESTING.md#ma06-molassign-regression-and-timing)
passed at `17729fc`. All 36 PIB and BigTest outputs matched MA03
or MA05. The verified archive `build/archives/ma06.tar.zst` contains
the logs and scripts from `build/work/ma06/`. CPU and RAM comparisons
were dropped by request. No alternative lookup was implemented.

**MA05** — [Data selection checks](TESTING.md#ma05-molassign-data-selection)
matched MA04 maps and trajectories for all three methods on PIB and BigTest.
LAMMPS loaded all six data files. Local scripts and logs are in
`build/work/ma05/`. The isolated LAMMPS and MPI tools there are for
local validation only.

**MA04** — [Trajectory selection checks](TESTING.md#ma04-molassign-trajectory-selection)
passed for all sources on fixtures, PIB and BigTest. Filtered rows and
maps matched MA03. Logs and comparison scripts are in `build/work/ma04/`.

**MA03** — [Trajectory checks](TESTING.md#ma03-molassign-trajectory-rewrite)
passed for all three sources on fixtures, PIB and BigTest, including
combined outputs. See `build/work/ma03/` for CI, reader and CLI checks.

**MA02** — [Byte and map checks](TESTING.md#ma02-molassign-data-rewrite)
passed for all sources on fixtures, PIB and BigTest. Linux CI, CLI and
reader regressions passed. See `build/work/ma02/`.

**MA01** — [Map export checks](TESTING.md#ma01-molassign-map-export)
passed, including all three sources, input protection, Linux CI and
comparisons with R20 on PIB and BigTest. See `build/work/ma01/`.

**R20** — [Connectivity tests](TESTING.md#r20-bond-connectivity) passed
for all three sources, both dedicated tools and one and four workers.
BigTest matched its range file. PIB has 26 connected components even
though its range file defines one molecule. See `build/work/r20/`.

**R19** — [Molecule checks](TESTING.md#r19-lammps-molecule-assignment) passed,
including topology-only maps, both tools at one and four workers, Linux CI,
reader and CLI regressions and the generated documentation. Evidence is
under `build/work/r19/`.

**M17** — [Clean tagged build](TESTING.md#m17-clean-tagged-build) passed
all local checks, including the self-contained regressions and manuals.
Only the compile time and ELF build ID differed from the M13 binaries.
The signed tag is unchanged. Keep `build/m17-work` for evidence.

**M16** — [Linux CI](TESTING.md#m16-linux-ci) passed local syntax,
build, regression and manual checks in isolation. The first hosted run failed
during PDF generation. See M18 for the Ubuntu test results.

**M15** — [Draft release notes](RELEASE_NOTES.md) and changelog prepared.
[Migration examples and tag links](TESTING.md#m15-release-notes) passed
local checks. The public links also passed after the approved push.

**M14** — [Publication audit](TESTING.md#m14-publication-audit) covered
93 commits and 663 file versions. No suspected secrets were found. The
signed tag and tested commit verified. Preserve the 15 older unsigned commits.

**M13** — [Version and regression checks](TESTING.md#m13-version-and-release-preparation)
passed for all three executables. The generated manuals report 3.0.0.
See `build/m13-work` for local evidence.

**M12** — [API documentation](TESTING.md#m12-api-documentation) passed
the HTML and LaTeX checks with zero Doxygen warnings. The PDF built with
layout and repeated label warnings. C++ tokens matched M11. See
`build/m12-work/validated/docs` and `build/m12-work/regression`.

**M11** — At one and four workers, both angle policies matched D4out and
BigTest references, including lifetimes. All 86 reader cases agreed with
R18. Both cell rules reproduced FV09 on all 501 PIB frames. See the
[report](TESTING.md#m11-final-regression-and-checkpoint) for timings,
the corrected probe invocation and the unsupported timing input.

**R18** — [Reader status](TESTING.md#r18-reader-exit-status) passed the
86-case matrix on Release and diagnostic builds. All 40 dedicated input
failures exited 1. Zero-bond controls exited 0 without lists. All eight
successful bond lists matched R17. See build/r18-work/final.

**R17** — [Reader errors](TESTING.md#r17-reader-errors) passed 160 new
checks and the R13 matrix. All invalid FreeVolume runs failed as intended.
At R17 both hydrogen-bond CLIs exited zero on reader errors. D4out, BigTest
and seeded PIB matched references. See build/r17-work for evidence,
including two early XZ crashes fixed before final validation.
The diagnostics follow-up passed all 18 file and line checks. See
build/r17-lines/final for the Release runs. No CLI exit policy change.

**R16** — [CAR/ARC validation](TESTING.md#r16-cararc-frame-validation)
passed 160 malformed cases and both snapshot checks. All 86 reader cases
finished without hangs or aborts. Full D4out tables and lifetimes matched
for both tools at one and four workers. See build/r16-work for logs.
Existing build warnings and false success exit codes remain.

**R13** — [Reader audit](TESTING.md#r13-reader-status) at 0f3e7af.
Of 68 invalid runs, 44 returned success, 12 timed out, four aborted and
eight returned failure. All 18 controls succeeded. The diagnostic build
reproduced these outcomes. See build/r13-work/{release,traced}/results.tsv.
Production behavior remains unchanged.

**R15** — [Temporary LAMMPS fix](TESTING.md#r15-lammps-snapshot-indexing)
in both hydrogen-bond tools. All 36 audit comparisons and 32 malformed
CLI cases passed. BigTest matched R14 retained results. All 501 seeded
PIB frames matched at one and four workers. See build/r15-work for logs.
Existing compiler warnings remain.

**R08** — [Temporary LAMMPS indexing](TESTING.md#r08-temporary-lammps-indexing)
could silently corrupt bonds or abort in both tools before R15.
The original audit exits 1 on a0c17b7.
A scratch topology-order trial passed all comparisons. Production is
unchanged. See build/r08-audit/{final,trial-final}.log.

**R14** — [Periodic angles](TESTING.md#r14-periodic-hydrogen-bond-angles)
for TraceHBonds only. Keep separate R07 periodic and raw references.
All four full ARC comparisons, lifetime tables, geometry, snapshots,
LAMMPS boundary crossing, CLI, archive and mapping checks passed.
See build/r14-work for outputs and existing compiler warnings.

**R07** — [Periodic angle experiment](TESTING.md#r07-periodic-angles)
in build/r07.gYXGkv. Both formulas matched across one and four workers.
Wrapping both vectors from H changed final bonds in all 1,000 D4out
frames and 499 lifetime rows. No production changes.

**FV16** — [Shared help](TESTING.md#fv16-shared-help) in src/help.cpp.
FreeVolume keeps stdout and uses the shared formatting helpers. The
other tools retain stderr. All 15 before/after cases, archive, CLI and
mapping checks passed. See build/fv16.0hGF2c/{capture,checks}.log.
Existing compiler warnings remain.

**FV15** — [Full PIB trajectory](TESTING.md#fv15-results) in
build/fv15.h3ivMh/local.log. All ten seeded checks matched by frame.
All 24 timing runs converged. Throughput improved 2.82–2.93× at one
worker and 7.23–7.36× at four over FV10 on local NVMe. No NFS mount
was available. See tests/profile_trajectory.py to repeat the comparison.

**FV14** — [Coordinate timing](TESTING.md#fv14-coordinate-generation)
estimated 18.7% of sampling time for legacy and 18.8% for confidence.
Five one-worker pairs per rule matched FV13 counters and repeated
coordinate sums. See build/fv14.mKaJkF/results.log. Keep the generator
and seeding unchanged. The isolated estimate includes checksum overhead.

**FV13** — [Packed atom bins](TESTING.md#fv13-packed-atom-grid) cut median
elapsed time by 12–17% on eight PIB frames with higher peak RSS. Both
rules matched FV12 at one and four workers. See build/fv13.4yZE7x/
for screen.log, rss.log, pair.log and run.log. All 18 replays, 60 probe
JSON files per build, CLI, archive, mapping, ID, snapshot and small-stack
checks passed (checks.log and groups.log). Existing compiler warnings remain.

**FV12** — [Direct snapshots](TESTING.md#fv12-direct-snapshots) matched
all 501 capped frames and both seeded stopping rules on the short run.
See build/fv12.sYwYpY/{long,run}.log. Peak RSS fell 49% at one worker
and 89% at four. Archive, CLI, ID, snapshot, mapping, sampling and grid
checks passed (checks.log). BigTest matched nine files and 4,539 bonds
at one and four workers (big.log). Existing compiler warnings remain.

**FV11** — [PIB results](TESTING.md#fv11-results) in build/fv11.3fEFIC/run.log.
Both rules matched FV10. BigTest matched all nine files and 4,539 bonds
with one and four workers (big.log). Archive, CLI, sparse ID, snapshot,
mapping, sampling and grid checks passed (checks.log). TraceHBonds still
returns success after reader errors. The first ID test assumed otherwise.
Existing compiler warnings remain. Full-trajectory and NFS checks await FV15.

**FV10** — [Eight-frame PIB baseline](TESTING.md#fv10-results) in
build/fv10.ivHKeE/run.log. Both seeded rules matched FV09. ID searches
used about 92% of four-worker reader time. Archive, CLI, mapping, probe,
sampling, snapshot and grid checks passed. The first archive check ran
during linking and failed in nm. It passed after build completion.
See extra.log for snapshots, grid replay and instrumented sampling.
Existing compiler warnings remain. Full trajectory and NFS checks await FV15.

**FV09** — [Sampling status checks](TESTING.md#fv09-sampling-status)
passed in build/fv09.Ns5XNh. All 60 existing JSON payloads and eight
seeded PIB comparisons matched FV07 excluding the three new fields.
See pib.log for timing and peak memory.

**FV08** — [Density checks](TESTING.md#fv08-pocket-sampling) in
build/fv08.RLL0AC cover two PIB frames, three seeds, three radii and
two periodic volumes. No production changes.

**FV07** — [Cell and pocket checks](TESTING.md#fv07-cell-sampling) passed
in build/fv07.jViWut. Seeded pocket JSON matched the baseline. The R11
trials and density tables reproduced the original results.

**R12** — [Connectivity checks](TESTING.md#r12-sampling-density-and-connectivity)
covered two PIB frames, three seeds and three radii. Groups continued to
merge and appear even as FFV stabilized. See build/r12 for measurements.

**R11** — [Cell stopping](TESTING.md#r11-whole-cell-ffv-stopping) covered
70,000 paired trials and two PIB frames at three seeds. Doubling draws
after the candidate stop reduced group counts by 31–42% despite similar
FFV. Seed 2 matched across worker counts. See build/r11.

**R10** — [Stopping checks](TESTING.md#r10-integration-stopping) passed.
Dedicated group integration targets 2% relative error with 5% total
false convergence risk per group. At 80,000 draws 776 of 1,102 groups
remained capped including the R09 warning. Worker outputs matched.
See build/r10 for logs. No unrestricted benchmark was run.
The documented Chernoff parameters reproduced the original R10 trial
summary and replay outputs. See build/r10-doc for the comparison.

**R09** — [Placement checks](TESTING.md#r09-periodic-placement) passed
17 geometry cases and eight R06 replays. Seeded PIB results matched
across one and four workers. One capped interior estimate still exceeded
the bound at 80,000 samples. Early stopping remains unchanged for R10.
See build/r09 for logs and comparisons.

**R06** — [Volume bound checks](TESTING.md#r06-freevolume-volume-bounds)
show that groupBox loses an overlap for FV02 frame 2, group 267.
The split geometry raises the expected volume and variance. Equal batch
hit counts can pass convergence above the bound. Five controlled replays
and all 13 existing cases passed. The original draws were unavailable.
See build/r06. Production code is unchanged.

**FV06** — [Measurements](TESTING.md#fv06-measurements) show mixed
PIB wall times and faster integration for large connected groups in a
synthetic box. The seeded 80,000-draw PIB comparison used 37.8% fewer
site checks. All 13 replays, 48 seeded outputs per build and both PIB
frames at both budgets matched FV05. See build/fv06 for logs. Existing
above-bound warnings persist. No unrestricted convergence trial was run.

**FV05** — [Bounded PIB measurements](TESTING.md#fv05-measurements)
show about 54× faster grouping at 0.75 Å with little end-to-end change.
At 0.25 Å median wall time fell 39% and 27% at one and four workers.
All 11 replays, 48 seeded outputs per build and seeded PIB frames at
both radii matched FV04. See build/fv05 for logs. Above-bound warnings
persist. No unrestricted convergence trial was run.

**FV04** — [Bounded PIB measurements](TESTING.md#fv04-measurements)
show 3.41× and 2.23× median speedups at one and four workers. All 11
replays, 48 seeded outputs and both seeded PIB frames matched FV03.
See build/fv04 for tests and timings. The above-bound volume issue
persists. No unrestricted convergence benchmark was run.

**FV03** — [Deterministic replay](TESTING.md#fv03-deterministic-freevolume-replay)
passed seven cases and detected the intentional cutoff change in a test
copy. See build/fv03 for traces, negative controls and Release checks.
All 48 seeded outputs matched FV02. FV04 extended the original tiny-cell cases to the grid.

**FV02** — Atom sampling consumed about 95% of summed stage time in
[bounded PIB runs](TESTING.md#fv02-measurements). The benchmark and
48 seeded JSON comparisons passed. See build/fv02 for logs and the
separate-stream replay after mixed output split a diagnostic. No full
convergence benchmark was run. Investigate group 267 in frame 2 of
4-5-profile separately. Its volume exceeded the upper bound despite
meeting the convergence criterion.

**FV01b** — The explicit [PIB mapping](examples/PIB.radii) reproduced both
bounded reference JSON files byte for byte at one and four workers. Release
archive, CLI, snapshot, grouping, mapping and sampling checks passed.
See [FV01b checks](TESTING.md#fv01b-atom-radii) and build/fv01b-final for
the corrected legacy ARC path, fixture retry and bounded run limitations.
No unrestricted timing series was run.

**Sampling limits** — FreeVolume defaults to 10 million samples per estimate.
Warnings and optional sampling metadata distinguish capped estimates.
The Release checks, 48 replay outputs and two bounded PIB frames passed.
See [sampling evidence](TESTING.md#freevolume-sampling-limits) and build/limits.
No full PIB benchmark was run. TraceHBondsLegacy remains uncapped.

**FV01** — FreeVolume accepts `--probe-radius R` in angstroms. The default
remains 0.75 Å. Release archive, parser, snapshot and fixed-seed two-frame
checks passed. Default JSON matched R04 byte for byte. See [FV01 checks](TESTING.md#fv01-probe-radius)
and build/fv01 for the tiny-volume rounding finding and replay limits.
The sampler can fail to converge at zero hits. The subsequent sampling change addresses both in FreeVolume.

**R04** — ThreadSanitizer confirmed reader reallocation races in both
retained LAMMPS calculations. Frame jobs now own private snapshots.
The corrected BigTest and bounded PIB replay had no sanitizer reports.
Both snapshot tests, archive, 86 CLI cases, full ARC, BigTest and six
Release PIB JSON files passed. See [R04 evidence](TESTING.md#r04-lammps-frame-snapshots)
and build/r04 for interrupted runs and limitations. Snapshot memory
depends on queue depth. Full PIB sampling was checked in Release only.

**R03** — The old lifetime table included 38 extra rows on D4out-NPT331.
The six-frame regression, empty-first-frame CLI check, archive and 86 CLI
cases passed. Both full runs matched an independent calculation at all
500 lags. Use build/r03/dedicated1 as the corrected ARC reference.
Only lifetimes changed from R05. See [R03 checks](TESTING.md#r03-lifetime-indexing).

**R05** — All ten distance cases failed before the fix and passed after.
The ARC snapshot checks passed with one and four workers. Both full runs
matched the baseline, and archive and 86 CLI checks passed. An independent
frame-zero calculation found that periodic angles would add 176 candidates
before duplicate removal. Angle handling remains unchanged and is tracked
separately. See [R05 evidence](TESTING.md#r05-minimum-image-distance) and build/r05.

**R02** — ThreadSanitizer confirmed overlapping reads and reallocation.
A controlled pause reproduced the exact M10 missing bond. ARC jobs now
use frame snapshots. The two-frame check, archive and 86 CLI checks passed.
All full ARC comparisons matched. See [R02 evidence](TESTING.md#r02-arc-frame-snapshots)
and build/r02. Queue backlog can increase memory use.

**R01** — GDB confirmed recursive stack exhaustion on the PIB input with
a reduced worker stack and on a dense replay with the normal 8 MiB stack.
The shared traversal in src/freeVolume.cpp now stores pending scans in a
vector. Ordered replay matched exactly. The archive, 86 CLI cases,
tests/freevolume_groups.cpp and four PIB JSON outputs passed. See
[checks and limitations](TESTING.md#r01-grouping-stack-overflow) and
build/r01. The historical crashes cannot be individually attributed.

**M10 automated results** — Source d19d8dc passed linkage, 86 CLI and
51 focused cases. Of 76 benchmark attempts including four supplements,
36 ARC and 36 PIB runs passed output checks. The original, legacy and
dedicated free-volume programs each crashed once. One four-worker legacy
ARC run missed one bond. See build/m10/series.log and finish.log. Earlier
M02–M08 local artifacts were removed with approval.

**M10 manual review** — Checked the missing row, PIB logs, shared sampling
and grouping code, frame lifetimes and worker access. Stack exhaustion and
concurrent vector growth remain hypotheses. LifetimeThread uses the maximum
frame count of bonds when indexing frame zero. No production fixes or
release actions were made. Windows, serial and rendering remain unverified.

**M09 automated results** — Verified all three targets, 33 legacy, 18
hydrogen-bond and 35 free-volume CLI cases, both sets of 17 focused cases
and all full workloads at one and four workers. See [M09 checks](TESTING.md#m09-checks)
for results in build/m09, build/m09-legacy and build/m09-fv.

**M09 manual review** — Checked compile and link settings, actual help,
worker counts, ARC differences and PIB warnings. Three group-volume
warnings reached at most 0.71% excess. Some sample fractions and timings
fell outside measured M01 ranges. Keep monitoring in M10. The earlier
threaded ARC discrepancy did not recur.

**M08 automated results** — Both linkage checks, 35 dedicated option cases,
33 compatibility comparisons, 17 focused cases and the full ARC and PIB
checks passed. See [M08 checks](TESTING.md#m08-checks) for the local
build/m08 and build/m08-fv results.

**M08 manual review** — Checked compiler flags, worker ownership, thread
counts and sampling logs. Three group-volume warnings occurred on FreeVolume
at four workers. Combined one-worker PIB exceeded the M01 wall-time range.
Keep the estimator and earlier threaded ARC discrepancy under observation.

**M07 automated results** — Archive and linkage checks, 33 CLI comparisons,
17 focused cases and both full workloads at one and four workers passed.
See [M07 checks](TESTING.md#m07-checks) for comparisons and timing.

**M07 manual review** — Verified shared symbols, dependency order and
thread counts. The external library set was unchanged. PIB variability
and the earlier threaded ARC discrepancy remain open.

**M06 automated results** — All 33 CLI comparisons and 17 focused cases
passed. ARC and PIB completed with one and four workers. See the
[M06 results](TESTING.md#m06-checks) for output differences and timing.

**M06 manual review** — Reviewed reader and frame completion, storage
lifetimes, duplicate removal, iterator rebuilding and early returns.
PIB variability and the earlier threaded ARC discrepancy remain open.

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

- R09 corrected dedicated FreeVolume placement before Monte Carlo integration.

- R06 investigated FreeVolume estimates above the sphere-volume sum.

- FV06 indexed integration groups of 16 or more sites in dedicated FreeVolume.

- FV05 indexed free sites and preserved the original DFS order.

- FV04 indexed nearby atoms in a private grid for each FreeVolume frame.

- FV03 added explicit point replay and full-precision group checks.

- FV02 measured the three FreeVolume stages on bounded PIB frames.

- FV01b required explicit atom radii in FreeVolume and prepared worker cutoffs.

- Bounded FreeVolume sampling and corrected small group volume formatting.

- FV01 passed the probe radius by value through reader and frame jobs.

- R04 isolated LAMMPS frame workers from growing coordinate history.

- R03 restricted lifetime tracking to hydrogen–acceptor pairs in frame zero.

- R05 corrected retained donor–acceptor distances in TraceCore.

- R02 isolated CAR/ARC workers from retained coordinate vector growth.

- R01 replaced recursive free-site grouping after reproducing stack overflow.

- M10 completed repeated comparisons and documented unresolved failures.
- M09 renamed the combined CLI to TraceHBondsLegacy and added the dedicated TraceHBonds.
- M08 added FreeVolume and tests/check_freevolume_cli.py alongside TraceHBonds.
- M07 introduced TraceCore and added tests/check_archive.py.
- M06 separated calculation stages and added mode and early-return tests.
- M05 separated shared declarations and added tests/molecular_layout.cpp.
- M04 extracted worker ownership and moved the verbosity definition out of main.
- M03 extracted the compatibility CLI and added tests/compare_cli.py.
- M02 replaced the source glob without changing the compiled source order.
- M01 measured the tagged build. The [testing guide](TESTING.md) records
  the procedure and limitations.
- M00 established the checkpoint and documentation workflow. See the
  [changelog](CHANGELOG.md) and [agent guide](AGENTS.md).
