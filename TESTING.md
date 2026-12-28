# Regression and timing plan

The [M01 results](#m01-results) cover the current Linux reference.
Use a separate directory for each [subsequent milestone](TASKS.md).
Run [Linux CI](#m16-linux-ci) for self-contained checks. There is no registered CTest suite.

## BL12 pocket import benchmarks

From the repository root on Linux with Blender 5.3.1, run the following.
Use the directory printed on the first line in the second command.

```bash
bash tests/pocket_imports.sh
python3 -B tests/summarize_pocket_imports.py build/work/bl12/run.XXXXXX
```

The [driver](tests/pocket_imports.sh) checks the [example](README.md#try-the-freevolume-example)
in both modes and generates three dense 48³ lattices at 0.5 Å spacing
with a 1 Å probe radius. Their volume fields are illustrative. It rotates
the order of ID-colored points and exported surfaces at four and eight
voxels per radius over three rounds. Each import uses a fresh four-thread
background process with factory settings and default geometry budgets.
Keep the per-process logs, input checksums and `results.jsonl`.
The [summary](tests/summarize_pocket_imports.py) checks completeness and
stable counts. Run it only after the driver exits successfully.

For an optional local comparison, pass one plain single-frame pocket JSON
file with groups of 10–100 probes to the driver. This adds the entire
count-colored cloud and only the 10–100 probe groups as unwrapped meshes
at resolution 4. To reproduce the local setup with the external PIB files,
set `B` to a Release build directory and run

```bash
mkdir -p build/work/bl12
out=$(mktemp -d build/work/bl12/pib.XXXXXX)
p=datafiles/PIB
SLURM_CPUS_PER_TASK=1 "$B/src/FreeVolume" -i "$p/4000000-final.data" \
  -m "$p/molecules.txt" -t "$p/dump-000000-2timesteps.lammpstrj.gz" \
  --frames 1 --atom-radii examples/PIB.radii --analyze-pockets \
  --probe-radius 0.5 --max-samples 1000000 --json "$out/frame.json"
bash tests/pocket_imports.sh "$out/frame.json"
```

The [measurement](tests/measure_pocket_import.py) times argument parsing,
JSON reading and scene construction after module loading. Peak RSS includes
Blender startup. Increase is the change in Linux process high-water RSS
during import. It can understate allocations that reuse memory. Neither
measurement covers viewport drawing, saving or rendering. Each column
reports its own median of three runs on an Intel Core i5-8400.

| Input and mode | Groups | Probes | Faces | Seconds | Peak MiB | Increase MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Lattice points | 3 | 331,776 | 0 | 0.908 | 364.5 | 16.6 |
| Lattice surface 4 | 3 | 331,776 | 183,546 | 1.329 | 397.1 | 49.1 |
| Lattice surface 8 | 3 | 331,776 | 747,954 | 3.400 | 511.3 | 163.3 |
| PIB points | 1,277 | 99,664 | 0 | 0.411 | 355.4 | 7.4 |
| PIB filtered surface 4 | 54 | 1,152 | 154,704 | 0.493 | 365.9 | 18.0 |

Blender 5.3.1 results are in `build/work/bl12/run.Qow6Zb/` and
`check.Rxvwih/summary`. Excluded the first series in `run.N2E8kX/`
because a separate render ran concurrently. The example produced three
meshes and 6,358 faces. Frames 1 and 31 passed the [render checks](#bl11-pocket-colors-and-filters)
with `--surface --placement unwrap --color-by id` in `render.NdEDaR/`.

The local PIB export used the [PIB radii](examples/PIB.radii) with SHA-256
`a17ce586022659d1ce12900dfa34f478a77cb65c467c98b4e4ab2af42f620953`.
The legacy cell estimate converged after 580,000 draws. Pocket resolution
remained unverified. Random sampling changes the input between exports.
Reuse the saved JSON for direct comparisons. The filtered mesh row covers
only part of this frame. An independent unfiltered surface check at
resolution 4 stopped as expected before baking group 0 (96,095 probes,
94,818,816 estimated voxels against the 16,000,000 default). It has no
timing in the table. Filtering still scans every probe in the input.

## BL11 pocket colors and filters

Run the [BL10 checks](#bl10-periodic-pocket-placement) and

```bash
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 -P tests/check_pocket_style.py
```

Blender 5.3.1 passed the style, placement, mesh and point tests. Check
inclusive bounds, repeated IDs, an excluded group over budget, an empty
selection, palette reuse and source sampling across two mesh resolutions.
With the R09 periodic fixture and `--color-by id`, verify all three colors
in Solid for meshes and Material Preview for points. See
`build/work/bl11/display.Y0BJpr/check/` and `build/work/bl11/final.JOP0Qf/`.
Early checks caught an empty mesh material slot and gray Solid point
markers. Initial failures remain under `build/work/bl11/`.

The style check also tracks a distant probe through a 16-frame orbit
in both modes and verifies the two sun lights. The first test compared
unscaled coordinates with scaled geometry. The passing run uses scale 1.
Repeat `bash tests/blender.sh` for chains. For the R09 periodic JSON
set `input` to its path and use a fresh directory for `out`.

```bash
for mode in points surface; do
    options=()
    if [ "$mode" = surface ]; then options=(--surface); fi
    blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 \
      -P blender/freevolume.py \
      --python-expr 'import bpy; s=bpy.context.scene; s.cycles.samples=8; s.render.resolution_percentage=50' \
      -o "$out/$mode-####" -f 1,31 -P tests/check_blender_render.py \
      -- -f "$input" --color-by id "${options[@]}"
done
```

Both views passed transparency, framing and rotation checks in Blender
5.3.1. The camera, pivot and lights add four objects to BL07–BL10 counts.

Repeat the render loop with `--color-by volume --white 0.883573` in
place of `--color-by id`. Both representations showed group 1 in blue,
group 2 in white and group 0 in red. The style test compares these palette
anchors with chain materials, checks uniform counts and fractional volume
midpoints, and rejects invalid white values. It also verifies one-sided
volume bounds, equal endpoints, a fixed count range wider than the data,
independent filters and an empty selection outside the source range.
Repeat the volume render with `--min-volume 0.5 --max-volume 2.2` to
exercise both endpoints through the CLI.

## BL13 Blender 5 cleanup

Run `python3 -B tests/check_blender_version.py` outside Blender. It
simulates 2.79 and 4.5 to check that both launchers reject them before
loading scene code. Run the [chain suite](#bl06-blender-workflow) and
the [pocket suite](#bl11-pocket-colors-and-filters), including the linked
placement, mesh and point tests. Check both launchers with `-- --help`.
For the rendered comparisons use `magick compare -metric AE` on each
corresponding PNG pair with `null:` as the output.

Blender 5.3.1 passed both CLI help checks and all four pocket regressions
in `build/work/bl13/test.Em3CBR/`. Both halves of the shared Moreland
palette exactly matched the original at 1, 2, 3, 4, 8, 17, 33 and 100
samples each (see `baseline.ja7iF6/colors.py`). Both real chain and
structure pairs passed in `build/work/bl06/run.ZTned0/` and `run.Jj5pEy/`
with 199 and 178 meshes and 12,192 atoms each.

The twelve comparisons in `test.Em3CBR/pixel-check.log` found zero
changed pixels at frames 1 and 31 for synthetic chains, both real inputs,
volume-colored points and meshes, and unwrapped ID-colored meshes
(`extra.giHAeu/`). The last case used a local copy of the periodic
example from `0176d04`. Earlier Blender 5 releases were not tested.

## BL10 periodic pocket placement

Generate the [R09 fixtures](#r09-periodic-placement) and use the same
output directory for the Blender checks. From the repository root run

```bash
mkdir -p build/work/bl10
out=$(mktemp -d build/work/bl10/replay.XXXXXX)
c++ -O3 -march=native -flto=auto -Isrc -DTHB_REPLAY_FREEVOLUME \
  -DTHB_PROFILE_FREEVOLUME tests/freevolume_replay.cpp src/freeVolume.cpp \
  src/Point.cpp -o "$out/replay"
python3 -B tests/check_freevolume_replay.py "$out/replay" "$out/grid"
python3 -B tests/check_volume_bounds.py "$out/replay" "$out/bounds"
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 \
  -P tests/check_pocket_placement.py -- "$out"
```

Repeat the [BL09 checks](#bl09-freevolume-pocket-meshes) for the default
mode. Periodic placement uses double precision in the source units before
scaling to Blender coordinates. On each axis, keep an already compact span
or cut at the first widest internal gap of at least one diameter. If neither
is possible, add the images reaching in from the opposite faces and clip
the mesh to one period. This follows GroupAxis in src/freeVolume.cpp.
A full projected span alone does not establish topological winding.
The grid estimate now uses the placed centers immediately before each bake.

Under `build/work/bl10/`, `replay.t42SIP/` passed the replay and bounds
suites. All three Blender 5.3.1 checks passed in `run.jmsOG9/`.
The branch, tangent seam, winding ring and both corner orientations
produced closed meshes with manifold edges in both modes. Each volume
was within 3.5% of the analytic union and the two placements differed
by less than 1% of that reference. The FV02 group 267 fixture and its
translated copy gave 4.12869 and 4.12834 Å³ after unwrapping, compared
with 4.18412 Å³ analytically. Keep the JSON volume as the analysis result.
Tests also cover mixed finite and periodic axes, three-axis images and
budget failures. Both CLI modes imported frame 6 of the BL06 trajectory
fixture in `run.evucJX/` with 13 groups and 15 source probes. The cell
view added two images.

## BL09 FreeVolume pocket meshes

Run both modes in Blender 5.3.1 from the repository root.

```bash
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 -P tests/check_pocket_mesh.py
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 -P tests/check_freevolume_preview.py
```

Check a sphere and overlapping pair at scale 2 against their union volumes
within 3% at eight voxels per radius. Check manifold edges, smooth faces,
positions, sparse IDs, metadata, empty inputs and coarser resolution.
Force a grid rejection before conversion and a face limit on the second
mesh. Verify the active scene and data-block counts survive both failures.

For a resolution of r voxels per radius the preflight uses a padded probe
width of 2(r + 3) + 2 voxels for a three-voxel band and rounding. Take the
smaller of the padded group box and the sum of padded probe boxes. This
estimates grid size independently of the total output face limit. Each
conversion uses a temporary scene with one mesh of centers. The importer
deletes that object and its geometry before processing the next group.
The coordinate file closes on exit. Metadata and baked meshes accumulate
with group count. The limits cannot guarantee a specific peak RSS.

Results under `build/work/bl09/`

- Both regressions passed in `run.HxGtoG/`. The per-frame periodic fixture
  imported six probes into three meshes in `run.6gAJT4/`. Inspect
  `run.D2Vfb5/Pockets.blend` for source frame 6 of BL06 CI's
  `volume-json/pockets-4/frames.json`. All 13 meshes and 15 source probes
  were accounted for after reopening in Xvfb. The collapsed Outliner
  screenshots matched byte for byte.
- `large.RxVANV/large.json` repeats the BL08 lattice three times with
  x offsets 30 Å apart (331,776 probes). At default settings with
  `--surface`, `run.D2Vfb5/large.log` recorded 3.62 s and 249,318 faces
  per mesh. Blender's Linux high-water RSS rose from 349,776 to 529,360 KiB.
  This single background run excludes viewport drawing. The first run
  in `run.qVq82Y/` completed conversion but its separate measurement
  expression lacked a resource import, so it has no peak result.

## BL08 pocket surface comparison

Run from the repository root on Linux with Blender 5.3.1. Use the
directory printed by the first command in the second.

```bash
bash tests/pocket_surfaces.sh
python3 -B tests/summarize_pocket_surfaces.py build/work/bl08/run.XXXXXX/results.jsonl
```

Each conversion starts a fresh four-thread Blender process with factory
settings. Both graphs use Mesh to Points on identical coordinates and
unit probe radii. Adaptivity is zero. The density graph uses Points to
Volume at density 1 and Volume to Mesh at threshold 0.5 (`density`) or
Blender's 0.1 (`default`). The sparse signed-distance graph (`sdf`) uses
Points to SDF Grid and Grid to Mesh at zero. Both use explicit voxel
sizes of 0.25 and 0.125. No periodic copies or smoothing are applied.

Time covers modifier attachment, graph evaluation and copying the mesh.
Peak resident memory is the Linux process high-water mark through that
copy, including Blender startup and input geometry. Logs also record the
pre-conversion high-water mark. Geometry checks run after measurement.
Each result must have faces, positive signed volume and two faces per edge.

The single sphere has volume 4π/3. Two overlapping spheres one radius
apart have union volume 9π/4. The large connected group has 48³ centers
spaced half a radius apart on a cubic lattice. For each mesh vertex and
triangle centroid, round to the nearest lattice center within the input
bounds and take the absolute difference between distance and radius.
Report the root mean square and maximum of these residuals as percentages
of radius. These measures sample the implicit surface in one direction.
They can miss absent regions and are not a Hausdorff distance. Volume
error is signed relative to the analytic union where available.

All 54 conversions passed. Values are medians of three runs with no
exclusions. Under `build/work/bl08/`, `run.LEq4ZC/` alternated density
0.5 and SDF. The additional `run.vj0XAI/` measured density 0.1 separately
after the 0.5 threshold showed substantial shrinkage. Pass both
`results.jsonl` paths to the summary script for this comparison.
The combined runner rotates all three variants on subsequent runs.

Case | Voxels/radius | Method | ms | Peak MiB | RMS % | Max % | Volume error %
--- | ---: | --- | ---: | ---: | ---: | ---: | ---:
single | 4 | density | 7.2 | 358.7 | 14.75 | 16.19 | -38.51
single | 4 | default | 7.2 | 358.6 | 1.46 | 2.85 | +0.29
single | 4 | sdf | 2.5 | 357.0 | 2.38 | 3.48 | -7.30
single | 8 | density | 8.1 | 358.4 | 6.75 | 7.31 | -19.03
single | 8 | default | 7.9 | 358.7 | 0.72 | 2.38 | +0.58
single | 8 | sdf | 2.4 | 357.0 | 0.57 | 0.86 | -1.80
pair | 4 | density | 7.4 | 358.6 | 14.61 | 16.19 | -34.67
pair | 4 | default | 8.3 | 358.6 | 1.58 | 4.96 | +0.73
pair | 4 | sdf | 2.4 | 357.0 | 2.34 | 3.48 | -6.14
pair | 8 | density | 8.3 | 359.8 | 6.72 | 7.31 | -17.00
pair | 8 | default | 8.3 | 359.7 | 0.78 | 2.43 | +0.72
pair | 8 | sdf | 3.3 | 358.5 | 0.58 | 1.54 | -1.52
large | 4 | density | 180.4 | 382.0 | 13.05 | 16.19 | —
large | 4 | default | 176.0 | 377.9 | 1.66 | 3.32 | —
large | 4 | sdf | 164.1 | 372.4 | 1.76 | 3.48 | —
large | 8 | density | 913.6 | 474.1 | 6.16 | 7.31 | —
large | 8 | default | 904.8 | 466.1 | 1.16 | 3.20 | —
large | 8 | sdf | 859.8 | 496.6 | 0.59 | 1.31 | —

For BL09, prefer the zero level of the sparse SDF at eight voxels per
radius when memory permits. It gave the smallest sampled RMS and maximum
errors on all three fixtures at this resolution. Density 0.1 gave closer
analytic volumes and lower RMS error at four voxels per radius. Preserve
FreeVolume's own group volume for analysis.

On the large group, doubling SDF resolution cost about five times the
conversion time. Peak RSS at the finer setting ranged from 446 to 497 MiB
for SDF and 454 to 470 MiB for density 0.1. The ranges overlap. These
figures cannot bound memory for irregular, widely spread or repeated
groups. Process groups individually and check memory before increasing
resolution. The benchmark uses synthetic inputs and excludes file I/O,
viewport drawing and periodic placement.

## BL07 FreeVolume preview

Run the optional checks from the repository root with Blender 5.3.1.

```bash
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 -P tests/check_freevolume_preview.py
```

Check source IDs out of order, sparse group IDs, coordinate and radius
scaling, empty groups and frames, repeated imports and 100,000 locations
across multiple read buffers. Duplicate IDs, missing selections, malformed
locations, count mismatches and cell-only JSON must fail before scene creation.

Under `build/work/bl07/test.7JUw9u/`, `log` records the passing suite.
The [CLI](README.md#freevolume-point-preview) loaded the BL06 CI periodic
file (six probes in three groups) and source frame 6 from
`volume-json/pockets-4/frames.json` (15 probes in 13 groups). In Xvfb
at scale 1, the entire cell was visible and the collapsed Outliner
screenshots matched byte for byte before and after reopening `Preview.blend`.
Earlier attempts exposed a class-level API check error in `cli.hcjlpu/`
and cropped views in `gui.fxs9UO/` and `test.F5jIFE/`.

For a separate headless smoke test, `stress.8uY24c/million.json` contains
one group on a 100 × 100 × 100 integer grid with radius 0.5. The importer
took 2.49 s and created two objects including the cell. Linux
`resource.getrusage(0).ru_maxrss` rose from 349,360 to 385,008 KiB
around the script (see `test.7JUw9u/stress`). This single measurement
excludes viewport drawing and surface generation. The reader scans
the whole file for duplicate IDs. Coordinate and ID buffers grow with
the selected frame for writer-ordered JSON. Group and frame ID sets
also require space proportional to their respective counts.

## BL06 Blender workflow

Run from the repository root with Blender 5.3.1 on PATH. The first
command needs only the repository. The second adds a local reference
pair. Substitute files from the [export example](README.md#blender)
to test a new build. Omit the structure argument for chains alone.

```bash
bash tests/blender.sh
bash tests/blender.sh build/release/t2/HBonds1.json build/release/t2/HBonds-Structure1.json
```

The suite runs the BL05 geometry and optional structure checks below.
For the [fixture](tests/blender_chains.json) and any supplied chain file
it renders the chains and cell without the overlay at orbit frames 1
and 31. Use a populated dataset that fills a visible part of the view.
The PNG checks require 512 × 512 pixels, transparent borders, over 1%
foreground coverage and a changed silhouette. The fixture also checks
for red and blue tubes. Inspect both views beside the
[original](images/HydrogenBondStringsB.png) for shape, lighting and palette.

Results under `build/work/bl06/` with Blender 5.3.1 and eight samples per pixel

- `run.riHfZN/` passed the standalone test. A combined run stopped with
  status 143 during rendering in `run.sohKz3/`. The full retry in
  `run.bvJ10Q/` passed for 197 chains and two loops. Both views show
  rounded ends, blue short chains and warmer long chains like the original.
  Framing leaves more transparent margin and the path positions differ.
- A fresh Release build and Linux CI passed in `build.U8ormN/`.
  The README command on D4out-NPT331-singleframe produced the pair in
  `export.xMxv1e/`. The suite passed in `run.k7eA1y/` for 175 chains and
  three loops. Both real pairs passed periodic alignment against 12,192 atoms.

Use commit `5872073` for the historical BL05 instructions below.

## BL05 chemical overlay

Run the synthetic checks from the repository root with Blender 5.3.1.

```bash
mkdir -p build/work/bl05
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 -P tests/check_blender.py
```

Append `-- build/release/t2/HBonds1.json build/release/t2/HBonds-Structure1.json`
for the local pair. The suite checks shuffled length buckets under both
parents, sparse atom IDs including zero, cross-molecule references,
shared meshes, single through triple bonds, periodic halves and invalid
inputs before scene creation. The reference check matches atoms by
molecule and name and compares each coordinate modulo the cell within
0.001 Å. Use a fixture with unique molecule/name pairs for that check.

Under `build/work/bl05/`, `test.FcaNL6/log` records the passing suite
with 199 meshes and 893 chain locations against 12,192 atoms.
`preview.EZjyTU/view1.png` shows the CLI overlay at 512 px. In Xvfb,
`gui.uzchoF/` records the sorted numeric lengths before and after
reopening the saved scene. The Outliner screenshots matched byte for
byte with all four top-level collections collapsed. Use `dbb407f` for
the previous suite below.

## BL04 Blender presentation

Run the Blender 5.3.1 checks from the repository root.

```bash
mkdir -p build/work/bl04
blender -b --factory-startup -t 4 -noaudio --python-exit-code 1 -P tests/check_blender.py
```

Append `-- build/release/t2/HBonds1.json` for the local 199-mesh check.
The suite passed in `build/work/bl04/test.vD04NH/`. It checks the noncubic
cell edges, blue/white/red ordering, shared materials, custom frame count,
camera aim and quarter turns including the wrap at frame 121.

For a visual check, open the [example](README.md#blender), render frames
1 and 31 and compare against `images/HydrogenBondStringsB.png`. Expect
a tilted black box, a transparent background and colored paths within
the image. The reference input and framing can differ. The initial
preview command failed due to shell quoting (`render.4YVsXl`). After
retrying and tightening the camera framing, both Cycles previews passed
visual inspection in `build/work/bl04/render.bH2W7P/` at 768 px, 16 samples.

In the graphical interface check that HBonds, PBC and Presentation start
collapsed, expand them to inspect their children, collapse again, save and
reopen with the saved UI. Background runs skip the Outliner. The Xvfb
import and reopen screenshots in `build/work/bl04/gui.dPI1Np/` matched
byte for byte with all three rows collapsed. Use `a7afdce` for BL03 below.

## BL03 chain and loop collections

Run from the repository root with Blender 5.3.1.

```bash
mkdir -p build/work/bl03
blender -b --factory-startup -t 2 -noaudio --python-exit-code 1 -P tests/check_blender.py
```

Append `-- build/release/t2/HBonds1.json` for the optional local reference.
The suite checks both branches and their length collections, unique object
membership, repeated imports, a nonplanar loop, conflicting endpoint IDs
and a path displaced by one cell. Expect a closed manifold with Euler
characteristic zero and only quads for loops, and two for capped chains.

The suite and CLI importer passed with 197 chains and two five-record
loops (paths 37 and 187). All 199 meshes passed geometry checks.
Logs are in `build/work/bl03/test.PYkpUI/`. Use `15f73eb` for BL02 below.

## BL02 capped tubes

Run the synthetic Blender 5 checks from the repository root.

```bash
mkdir -p build/work/bl02
blender -b --factory-startup -t 2 -noaudio --python-exit-code 1 -P tests/check_blender.py
```

Append `-- build/release/t2/HBonds1.json` for the optional local reference.
Blender 5.3.1 passed the import checks and verified 199 meshes in
`build/work/bl02/test.hqv92A/run.log`. The CLI import also passed in
`build/work/bl02/real.LU25II/run.log`. Both ran outside the audio-restricted
sandbox. Checks cover straight and bent paths, repeated points, ring centers,
radii, hemisphere positions, smooth faces, manifold edges and vertices,
consistent winding and positive signed volume. They do not detect geometric
self-intersections. Repeated endpoints still produce separate caps.

## BL01 Blender import

Use revision `0458e57` for the original curve checks. The current suite
above retains the scene isolation checks with mesh assertions.


Blender is optional. From the project root with Blender 5.3.1, run

```bash
mkdir -p build/work/bl01
blender -b --factory-startup -t 2 -noaudio --python-exit-code 1 -P tests/check_blender.py
```

Check scaled coordinates, radius, repeated imports, an existing HBonds
collection, preservation of the original cube and material, an empty
frame and rejection of invalid input before scene creation. For a local
reference run, replace `tests/check_blender.py` with
`blender/hbchain.py -- -f build/release/t2/HBonds1.json`. Expect 199 curves.

Both runs passed with exit 0 outside the sandbox after sandboxed runs
reported PulseAudio errors on shutdown. Logs are in
`build/work/bl01/verify.yUKazJ/`. The original importer failed on
`World.horizon_color`. Render comparisons start with BL04.

## Reference

From the repository root, confirm the tag resolves to 2fb1d1a and the diff
below is empty. If build inputs differ, use a detached reference worktree
as described in [maintenance](MAINTENANCE.md). Keep DATA pointed to the
original external inputs. Use an unused build directory.

```bash
git rev-parse --short pre-split-baseline
git diff pre-split-baseline -- CMakeLists.txt config src docs
ROOT="$PWD"
DATA="$ROOT/datafiles"
mkdir -p build
workbuild=$(mktemp -d "$ROOT/build/recheck.XXXXXX") || exit 1
(cd "$workbuild" && cmake -DCMAKE_BUILD_TYPE=Release ../.. && cmake --build . --parallel 4) || exit 1
EXE="$workbuild/src/TraceHBonds"
export SLURM_CPUS_PER_TASK=4
```

Stop on failure. Record compiler, CMake cache, effective compile and link
flags, compression support, input checksums, affinity and worker count.
Use the same host and configuration for candidate builds. The local datafiles
symlink is outside Git. If missing, record the gap and obtain equivalent
approved fixtures. Never write into input or historical result directories.

## Focused cases

Use Bash and GNU time where installed. M01 used the Python fallback below. Each invocation creates a unique working directory
and records logs, status and timing alongside the generated files.

```bash
run_trace_case() (
  work=$(mktemp -d "$ROOT/build/trace-case.XXXXXX") || exit 1
  echo "$work"
  cd "$work" || exit 1
  /usr/bin/time -f 'wall=%e user=%U system=%S maxrss_kib=%M' -o timing.txt \
    "$EXE" --verbose "$@" >stdout.log 2>stderr.log
  result=$?
  echo "$result" >exit.txt
  exit "$result"
)

pib="$DATA/PIB"
run_trace_case --freevolume -i "$pib/4000000-final.data" \
  -m "$pib/molecules.txt" -t "$pib/dump-000000-2timesteps.lammpstrj.gz"

arc="$DATA/KnownGoodResults/data/D4out-NPT331"
hb=(-p HBonds -s .dat -r 2.5 -a 90.0 -H h1o -A o2h -A o1=)
run_trace_case -i "${arc}-singleframe.arc.xz" "${hb[@]}" --lengths --angles --list
run_trace_case -i "${arc}-singleframe.arc.xz" "${hb[@]}" --sizehist --neighborhist

big="$DATA/BigTest"
run_trace_case -i "$big/S0002.data" -m "$big/Large-molecules.txt" \
  -t "$big/S0002-nve-fixed2.lammpstrj-2frames.xz" \
  -p HBonds -s .dat -r 2.5 -a 90 -H ho -A oh -A o --all
```

The PIB gzip file has two scaled-coordinate frames. The similarly named
PIB XZ dump uses an unsupported column layout. The BigTest
selection produced 4,539 bonds in the reference run.

## Broader checks and acceptance

- Run `run_trace_case -i "${arc}.arc.xz" "${hb[@]}" --all` for multi-frame
  lifetimes and histograms. Compare with the current baseline first. Treat
  historical KnownGoodResults as secondary evidence.
- Exercise individual modes, repeated acceptor types, size histograms with
  JSON, JSONALL and INCELL, and a separate POV-Ray case. Check help, missing
  arguments, no calculation, mixed flags and CAR/ARC with --freevolume.
  Record diagnostics and missing files even on a zero exit.
- For hydrogen bonds compare filenames and bytes first. Check frame counts,
  bins, chains, lifetime columns and structures. If frame completion order
  differs, pair list rows with corresponding lengths and angles before
  sorting by frame and atom identities. Preserve duplicates and investigate
  differences at printed precision. Keep raw outputs.
- For PIB expect fv-FreeVolume1.json and fv-FreeVolume2.json. Parse each,
  check cell dimensions and probe radius, count locations per group, check
  finite nonnegative volumes and a fraction in [0,1]. Compare per-frame
  fractions, summed volumes and group distributions across repeated trials.
  Both sampling stages use random_device. Establish variability with the
  reference before judging candidate differences.
- Manually inspect representative output and diagnostic logs. Record any
  hang, crash or invalid output as a finding. Bound expensive cases using
  the available machine budget. A timeout cannot count as a pass.

## Timing

For current FreeVolume benchmarks use the [PIB mapping](examples/PIB.radii)
explicitly. With the helper above and EXE set to the absolute FreeVolume path,
run the following from the repository root. Keep the original combined
reference and legacy commands unchanged. Record the mapping checksum, probe
and sample limit. Report capped estimates separately from converged ones.

```bash
pib="$DATA/PIB"
run_trace_case -i "$pib/4000000-final.data" -m "$pib/molecules.txt" \
  -t "$pib/dump-000000-2timesteps.lammpstrj.gz" --atom-radii "$ROOT/examples/PIB.radii" --analyze-pockets
```

Repeat PIB with FreeVolume and multi-frame ARC with TraceHBonds. Run both
with TraceHBondsLegacy and the original reference. Use
SLURM_CPUS_PER_TASK set to 1 and then 4 where resources permit. Verify the
reported count. Use one warm-up and at least five measured runs per case,
adding trials for stochastic variation. Alternate reference and candidate.
Report medians and spread of wall time, CPU time and peak RSS with sample
counts for free volume. Keep verbosity and output storage consistent.

## M01 results

The local Release build at `build/baseline/src/TraceHBonds` used the source
of `pre-split-baseline` (2fb1d1a) after the documentation commit ef10a34.
The build inputs matched the tag. The ten inputs and executable passed
SHA-256 verification. Run these checks from the repository root.

```bash
sha256sum -c build/baseline/inputs.sha256
(cd build/baseline && sha256sum -c binary.sha256)
```

The host was Linux x86-64, Core i5-8400, CPUs 0–5. CMake 4.3.6 and GCC
16.2.1 used the default C++ dialect, native optimization, O3, automatic
LTO, NDEBUG and pthreads. Boost 1.91.0, BZip2 1.0.8, LibLZMA 5.8.4
and zlib 1.4 were detected. Configure warned about CMP0167. Compilation
warned about the sizehistPrint guard, ignored remove_if results and a
possible string overread in LAMMPS processing.

### Local evidence

The ignored `build/baseline/` directory holds environment.txt, configure.log,
build.log, CMakeCache.txt, src/CMakeFiles/TraceHBonds.dir/{flags.make,link.txt},
checksums, series.log and arc-validation.log. Each run has its command,
stdout.log, stderr.log, metrics.json and outputs. Directory names combine
arc or pib, the requested worker count and the trial number. Trial 0 was
the warm-up. The ARC warm-ups overlapped the PIB warm-up. Measured trials
1–5 ran sequentially, alternating worker counts, with verbose logging.

GNU time was unavailable. The local measure.py used time.monotonic() around
process launch and os.wait4(), recording exit status, ru_utime, ru_stime and
ru_maxrss in KiB. The local series.py assumes unused run names. Do not rerun
it over the reference. To inspect saved files use
`python3 -B build/baseline/validate.py arc pib`. Read FAILED lines even if
the helper exits zero. It omits failed comparisons from its timing summary.
The table includes all five measured invocations per row, including arc4-4.

### Timings

Median and [minimum, maximum] for the full 1,000-frame ARC --all case
and two-frame gzip PIB case. CPU is user plus system time. No trial timed out.

| Case | Workers | Wall seconds | CPU seconds | Peak RSS MiB |
|---|---:|---:|---:|---:|
| ARC | 1 | 80.05 [79.57, 81.27] | 78.99 [78.74, 79.28] | 387.03 [386.82, 387.16] |
| ARC | 4 | 34.27 [33.62, 35.31] | 79.46 [78.17, 80.58] | 393.84 [392.02, 395.39] |
| PIB | 1 | 278.59 [266.23, 546.15] | 276.36 [264.01, 541.08] | 49.94 [37.70, 106.58] |
| PIB | 4 | 332.87 [106.32, 556.91] | 392.88 [110.29, 605.76] | 75.06 [30.77, 118.01] |

### Hydrogen-bond comparisons

All six one-worker runs matched across 1,007 files with 510,452 bonds.
For a fresh one-worker full ARC output directory, check the file manifest
using Bash and GNU sha256sum. The expected digest is
`089eea23036286a213fd55ee38095ba4af3ff3e63a9c75e95f7a2ac8a4c3f743`.

```bash
(export LC_ALL=C; sha256sum HBonds*.dat | sha256sum)
```

Five of six four-worker runs matched after regrouping paired list, length
and angle rows by frame and ignoring only the numeric Current Element index
in chain files. Trace merges chains in completion order. Historical lifetime
and neighbor tables matched the single-worker files byte for byte.

**Exception** — arc4-4 exited zero but recorded 558,919 candidates instead
of 558,920 and 510,451 final bonds. The sole missing row was frame 0,
Molecule2 O1347–H1852 to Molecule10 O186, length 1.814 and angle 115.016.
Neighbor tables and lifetimes changed too. The reader appends to coordinate
vectors while workers can read them. This is a possible cause only. Flag
any recurrence and retain the exact single-worker comparison.

Focused runs temp and retained exercised both storage paths. Individual
lengths, angles, list and histogram files matched their combined runs.
The single-frame lifetime file has only its header. Repeating -A o2h changed
496 bonds to 509. BigTest yielded 2,276 and 2,263 bonds. Both JSON structure
and chain files parsed, and the POV-Ray header was inspected. Help and missing
hydrogen arguments exited 1. No calculation, ARC --freevolume and ARC mixed
--all --freevolume exited zero without calculation files.

### Free-volume comparisons

Both frames in all 12 invocations passed checks for cell, probe, finite
in-cell coordinates, group counts, nonnegative finite volumes and agreement
between hit fractions and JSON. All runs ended with the misleading empty
hydrogen-bond message. The table lists measured sample counts in thousands,
in trial order, and observed ranges across those five trials.

| Workers | Frame | Samples × 1,000 | Sampled fraction (%) | Groups | Summed group volume (rounded) |
|---|---:|---|---|---|---|
| 1 | 1 | 810, 610, 460, 1500, 860 | 7.47506–7.52326 | 245–546 | 27,068–40,035 |
| 1 | 2 | 650, 370, 560, 150, 200 | 7.62892–7.73933 | 397–1343 | 14,444–31,468 |
| 4 | 1 | 500, 440, 1100, 1560, 20 | 7.36000–7.53627 | 213–1069 | 2,470–40,724 |
| 4 | 2 | 1260, 20, 280, 230, 740 | 7.39000–7.65698 | 270–1055 | 2,478–38,617 |

Two frames stopped at 20,000 samples with only eight sites in their largest
group. The largest group observed in a longer trial had 115,550 sites.
The program printed nine Maximum Possible warnings across seven runs.
The largest excess was about 2.14% for a five-site group in pib1-5.
Group volumes for three or more sites use a separate Monte Carlo estimate.
Compare sampled fractions separately from summed group volumes. Review sample
counts and distributions before interpreting timing or numerical changes.
These observed ranges are descriptive and do not establish pass thresholds.

## M02 checks

The separate Linux Release build in `build/m02` used the M01 commands and
verified input and baseline binary checksums. The generated configuration
header, flags.make, DependInfo.cmake and build.make matched after replacing
only the absolute build directory. The link.txt command matched exactly,
including 28 objects in order and all libraries. Disassembly matched.
The only binary differences were the ELF build ID and the help timestamp
from `__TIME__` in src/help.cpp. Existing compiler warnings persisted.

- All 17 focused cases matched baseline exit statuses, output file sets
  and data bytes, including BigTest and both ARC storage paths.
- The full ARC runs recorded 510,452 bonds each. All 1,007 one-worker
  files matched M01 arc1-0 byte for byte. The four-worker output matched
  that reference after ignoring the numeric Current Element indices in
  158 files. The M01 missing bond did not recur in this trial.
- One four-worker PIB run passed both JSON checks. Frame 1 sampled 7.5408%
  over 250,000 throws, slightly above the M01 observed maximum of 7.53627%.
  Frame 2 sampled 7.62952% over 210,000 throws. The log included one
  Maximum Possible warning and the known empty-bond message. Sampling
  varies independently and the executable instructions matched M01.
  This check does not establish statistical equivalence or a timing trend.

Run directories follow the M01 naming scheme. The copied validate.py
compares ARC files within its own build, so first compare the one-worker
output against the original. From the repository root, use these checks
with Bash. Inspect the validator output for FAILED lines.

```bash
diff -qr -x command -x metrics.json -x stdout.log -x stderr.log build/baseline/arc1-0 build/m02/arc1-0
python3 -B build/m02/validate.py arc pib
```

The full repeated timing matrix remains scheduled for M10.

## M03 checks

The Linux Release build in `build/m03` used verified M01 inputs and reference
binary. The configuration header and compile flags matched after accounting
for the build path. Only CommandLine.cpp.o was added to the link command.
The existing warnings persisted.

Run the [CLI regression](tests/compare_cli.py) from the repository root with
Python 3 and the single-frame ARC and MDF fixtures available. Each invocation
uses a fresh temporary directory under build and one worker. Both programs
receive the same program name so help wraps identically. Only the compilation
timestamp is normalized.

```bash
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds build/m03/src/TraceHBonds
```

- All 20 cases matched exit status, stdout, stderr, filenames and data.
  Cases include help, parser errors, validation order, repeated matches,
  verbosity order, mixed flags and long-form options.
- All 17 M01 focused cases matched exit status, output names and data bytes.
  The full ARC runs took 79.41 s with one worker and 34.33 s with four.
  Both recorded 510,452 bonds. All 1,007 single-worker files matched M01
  exactly. Only Current Element indices differed in 147 four-worker files.
- The four-worker PIB run took 481.81 s. Both JSON files passed the M01
  structural and hit-fraction checks. Frame 1 sampled 7.51281% over 1,390,000
  throws with 230 groups. Frame 2 sampled 7.66% over 30,000 throws with
  1,420 groups, above the measured M01 group range. Its largest group had
  17 sites. Five three-site groups exceeded the reported maximum volume
  by up to 3.27%. The known empty-bond message persisted. Both sampling
  stages use independent random seeds and adaptive stopping. This single
  trial cannot establish equivalence or a timing trend.

Use the M02 comparison commands with m03 in place of m02. The repeated
timing matrix remains scheduled for M10.

## M04 checks

The Linux Release builds used verified M01 inputs and executable. The M03
configuration, flags and link order were preserved. The runs in `build/m04`
used the initial build. Renaming a constructor parameter removed a shadowing
warning in `build/m04-final`. Disassembly matched and binary differences
were confined to the build ID and help timestamp. Existing warnings remain.
The final binary had one definition each of THB_VERBOSE, inQueue and outQueue.

The CLI comparison now includes four worker cases. At one and four workers
it checks the startup banner, timeout, exit, streams and files on both a
no-calculation return and a single ARC frame. All 24 cases passed on the
final build. The M04 measure.py also sampled /proc/PID/task half a second
after launch for the four full runs. Each threads.txt recorded the expected
two or five threads including main. All runs completed with the requested
worker counts.

```bash
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds build/m04-final/src/TraceHBonds
diff -qr -x command -x metrics.json -x stdout.log -x stderr.log -x threads.txt build/baseline/arc1-0 build/m04/arc1-0
python3 -B build/m04/validate.py arc pib
```

Check for FAILED lines as in M01. The 17 focused cases matched exit codes,
filenames and bytes after ignoring only numeric Current Element indices in
the two BigTest chain files. BigTest retained 4,539 bonds. Both full ARC
runs had 510,452 bonds. All 1,007 one-worker files matched exactly. Only
chain indices differed in 185 four-worker files. Wall times were 81.13 s
and 34.12 s respectively. The one-worker run overlapped the final rebuild.

Both PIB runs passed both frame checks. Neither logged volume warnings.
Both retained the empty-bond diagnostic.

| Workers | Wall seconds | Frame 1 samples | Fraction (%) | Frame 2 samples | Fraction (%) |
|---|---:|---:|---:|---:|---:|
| 1 | 625.85 | 780,000 | 7.49295 | 1,320,000 | 7.59197 |
| 4 | 436.31 | 30,000 | 7.44 | 1,300,000 | 7.61215 |

The single-worker run exceeded the M01 wall-time range with 2.10 million
samples versus at most 1.65 million in M01 at one worker. Its 298 seconds
per million samples fell within the measured 263–331 range. Its second
frame fraction was below the M01 one-worker range. The short four-worker
first frame produced 1,372 groups, above the M01 range, with only 14 sites
in the largest group. Sampling and group-volume estimation are stochastic.
Single trials do not establish a timing trend or statistical equivalence.

## M05 checks

The declaration block moved verbatim. Compare the [layout reports](tests/molecular_layout.cpp)
on the same toolchain from the repository root. Use a fresh directory.

```bash
(
  set -e
  work=$(mktemp -d build/layout.XXXXXX)
  git show b8f755f:src/ListOfHBonds.h > "$work/before.h"
  for header in before.h MolecularData.h; do
    c++ -I"$work" -Isrc -DPTHREADS -march=native -O3 -include "$header" \
      tests/molecular_layout.cpp -o "$work/$header.probe"
    "$work/$header.probe" > "$work/$header.layout"
  done
  diff -u "$work/before.h.layout" "$work/MolecularData.h.layout"
)
```

In build/m05 the saved before.h matched b8f755f. Sizes in bytes were PBC 56,
thbBond 32, thbMolecule 80 and thbAtom 328. All alignments were 8. All 27
member offsets and both explicit zero defaults matched. Compiling MolecularData.h,
ReadCarMdf.h, ReadLAMMPS.h and freeVolume.h individually with -DPTHREADS,
-fsyntax-only and -MMD showed no dependency on ListOfHBonds.h, WorkerThreads.h
or TraceHBonds.h. The freeVolume.cpp build dependencies also exclude chain
analysis and workers.

The Linux Release build matched M04-final flags, configuration, link order
and disassembly. Only the build ID and help timestamp differed. Existing
warnings persisted. All baseline hashes were verified. Repeat the M04
comparison commands with m05 replacing both m04-final and m04.

- All 24 CLI and worker checks passed. All 17 focused cases matched status,
  file sets and bytes. SaveMemory was 1 for temp and 0 for retained and big.
  Thread counts including main were 2 and 5 for both full workloads.
- ARC took 79.83 s and 35.35 s with one and four workers. Both found
  510,452 bonds. All 1,007 single-worker files matched M01 exactly. The
  four-worker differences were frame order in the paired list, lengths and
  angles and Current Element indices in 219 chain files. Normalized data matched.
- PIB passed all four frame checks without volume warnings. The empty-bond
  diagnostic persisted. One worker took 604.46 s with 1,000,000 and 950,000
  samples yielding 7.5436% and 7.67411%. The first fraction and second
  summed group volume (36,110) exceeded the respective M01 one-worker ranges.
  The larger total sample count gave about 310 s per million within the
  M01 range. Four workers took 150.06 s with 390,000 and 480,000 samples
  yielding 7.47103% and 7.64187%. These stochastic trials do not establish
  statistical equivalence or a performance trend.

## M06 checks

The separate Linux Release build in build/m06 matched M05 configuration,
compiler flags and link order. Existing warnings persisted. The M01 input
and binary checksums passed. Repeat the M04 commands with m06 replacing
both m04-final and m04. Inspect the validator output for FAILED lines.

- All 33 CLI comparisons passed. The nine additions compare each of the six
  individual modes on single-frame ARC, an empty bond result, a missing MDF
  and a missing LAMMPS molecule file. The last three cases preserve the
  current zero process exit, diagnostics and absence of output files.
- All 17 focused cases matched M01 status, filenames and data bytes.
  Temporary and retained ARC each found 496 bonds. The two-frame LAMMPS
  BigTest found 4,539. Both full workloads showed two and five OS threads
  including main for one and four workers respectively.
- Full ARC --all took 79.72 s and 34.43 s with one and four workers.
  Each found 510,452 bonds. The 1,007 single-worker files matched exactly.
  Four-worker differences were confined to Current Element indices in
  182 chain files. The M01 missing bond did not recur.
- Both PIB runs completed two frames with retained coordinates. All four
  JSON files passed structural and hit-fraction checks. No volume warnings
  appeared. Both runs still printed the empty-bond message.

| Workers | Wall seconds | Frame 1 samples | Fraction (%) | Frame 2 samples | Fraction (%) |
|---|---:|---:|---:|---:|---:|
| 1 | 292.24 | 480,000 | 7.51062 | 580,000 | 7.61086 |
| 4 | 392.87 | 270,000 | 7.46148 | 1,170,000 | 7.62803 |

The one-worker second-frame fraction was below the M01 one-worker minimum
of 7.62892%. Sampling varies across runs. The M04 one-worker second frame
also fell below that range. These single trials establish neither statistical
equivalence nor a performance trend. Repeated trials remain scheduled for M10.

## M07 checks

The separate Linux Release build in build/m07 used the verified M01 inputs
and reference executable. For a pthread build using CMake Unix Makefiles,
run the [archive check](tests/check_archive.py) with GNU ar and nm available.
The symbol checks require an unstripped binary and LTO-aware tools.

```bash
python3 -B tests/check_archive.py build/m07
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds build/m07/src/TraceHBonds
diff -qr -x command -x metrics.json -x stdout.log -x stderr.log -x threads.txt build/baseline/arc1-0 build/m07/arc1-0
python3 -B build/m07/validate.py arc pib
```

The archive check passed. Comparing ar output against M06 link.txt showed
all 28 non-main objects in their previous relative order. TraceHBonds linked
only main.cpp.o directly plus libTraceCore.a and external dependencies.
The archive had no main. The executable had one main. Each had one definition
of THB_VERBOSE, inQueue and outQueue. Both targets matched the M06 compile
flags and definitions after accounting for the build path. The generated
configuration matched. Existing warnings persisted. The ten ELF runtime
dependencies matched as a set. Boost.Random and Boost.Regex now precede
the compression libraries in the link command and dynamic dependency list.

- All 33 CLI comparisons and 17 focused cases passed. BigTest retained 4,539
  bonds. Only Current Element indices in its two chain files differed.
  Both full workloads showed two and five OS threads including main.
- ARC --all recorded 510,452 bonds at both worker counts. The 1,007
  one-worker files matched exactly. Only Current Element indices differed
  in 98 four-worker files. Wall times were 76.58 s and 33.72 s respectively.
- PIB passed all four JSON and hit-fraction checks. Neither run logged
  volume warnings. Both retained the empty-bond diagnostic.

| Workers | Wall seconds | Frame 1 samples | Fraction (%) | Frame 2 samples | Fraction (%) |
|---|---:|---:|---:|---:|---:|
| 1 | 326.92 | 1,000,000 | 7.52690 | 230,000 | 7.66043 |
| 4 | 353.94 | 940,000 | 7.50394 | 1,160,000 | 7.63759 |

The one-worker first-frame estimate slightly exceeded the M01 one-worker
maximum of 7.52326%. The four-worker second frame had 268 groups versus
the M01 measured minimum of 270. These stochastic observations do not
establish a timing trend or statistical equivalence. M10 covers repeated trials.

## M08 checks

The Linux pthread Release build in build/m08 used the verified baseline
binary and ten inputs. Use Unix Makefiles, GNU ar and LTO-aware nm.
For historical builds use the archive check from the corresponding revision.

```bash
python3 -B tests/check_archive.py build/m08
python3 -B tests/check_freevolume_cli.py build/m08/src/FreeVolume
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds build/m08/src/TraceHBonds
diff -qr -x command -x metrics.json -x stdout.log -x stderr.log -x threads.txt build/baseline/arc1-0 build/m08/arc1-0
python3 -B build/m08/validate.py arc pib
python3 -B build/m08-fv/validate.py pib
```

The last three commands use local run artifacts. Repeat the PIB command
above in separate directories with each binary and SLURM_CPUS_PER_TASK
set to 1 and 4. Keep --verbose for hit counts. For FreeVolume omit
--freevolume at one worker. At four workers use the long input options
and --brief --verbose --freevolume. Inspect the validator for FAILED lines.

- Each binary linked its own entry object and the same 28-member TraceCore
  archive. Symbol checks passed. Compile flags matched M07 after build path
  normalization. Existing build warnings persisted. Full runs used two and
  five OS threads including main.
- FreeVolume passed both help forms, eight input/error cases and 25 option
  conflicts. Like the combined program, it returns 1 for help.
  All 33 compatibility comparisons and 17 focused cases passed. Focused
  data files matched exactly, including the 4,539-bond BigTest case.
- ARC --all took 78.11 s and 34.52 s at one and four workers respectively.
  Both produced 510,452 bonds. All 1,007 one-worker files matched M01
  exactly. The four-worker run differed only in frame order across the
  three paired lists and Current Element indices in 184 chain files.
- All eight PIB files passed cell, probe, group, coordinate, finite volume
  and hit-fraction checks. All four runs printed the empty-bond diagnostic.

| CLI | Workers | Wall s | Samples (frames 1 / 2) | Fractions (%) | Groups | Summed volumes (rounded) |
|---|---:|---:|---|---|---|---|
| FreeVolume | 1 | 486.30 | 280,000 / 1,100,000 | 7.51036 / 7.61436 | 828 / 299 | 21,326 / 36,922 |
| TraceHBonds | 1 | 636.67 | 1,350,000 / 650,000 | 7.49304 / 7.67385 | 224 / 415 | 39,228 / 31,325 |
| FreeVolume | 4 | 202.88 | 40,000 / 730,000 | 7.54000 / 7.65918 | 1,596 / 346 | 4,813 / 32,722 |
| TraceHBonds | 4 | 250.56 | 910,000 / 490,000 | 7.55286 / 7.71918 | 282 / 499 | 34,832 / 26,971 |

The M01 measured trials pooled across worker counts gave 7.50936% and
7.63368% by total hits divided by total samples. M08 fractions differed
from those estimates by at most 0.086 percentage points. Some individual
values fell outside worker-specific M01 ranges. The short 40,000-sample
frame had 1,596 groups, the largest with only 23 sites. Its three Maximum
Possible warnings involved 3, 7 and 5 sites. The largest excess was 4.81%
(9.26037 versus 8.83573), above the M01 observation. The unchanged
groupBox estimator samples these volumes separately from hit counting.

The combined one-worker trial exceeded the M01 maximum of 546.15 s with
2,000,000 samples versus at most 1,650,000 in those measured trials.
The dedicated one-worker run overlapped brief CLI tests. These single
runs cannot establish performance or statistical equivalence. Retain the
warning and timing observations for M10 repeated trials.

## M09 checks

Verified the M01 executable and ten input checksums. Built all three
executables in build/m09 with CMake Unix Makefiles and the same Linux
Release flags as M08. Existing compiler warnings persisted.

```bash
python3 -B tests/check_archive.py build/m09
python3 -B tests/check_freevolume_cli.py build/m09/src/FreeVolume
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds build/m09/src/TraceHBondsLegacy build/m09/src/TraceHBonds
```

- All targets linked their own entry object and the same 28-member archive.
  Link commands matched after normalizing entry and target names. Each
  process had one main and one definition of each queue and THB_VERBOSE.
- All 33 legacy comparisons passed with identical argv[0] and normalized
  compile timestamps. Actual legacy help used the new program name.
  Both dedicated help forms, five rejection cases and 11 hydrogen-bond
  output comparisons passed, including all six modes, --all, JSON, POV-Ray,
  cell placement, bins and repeated acceptors. All 35 FreeVolume CLI cases passed.
- Both hydrogen-bond programs passed the 17 focused cases. Only the dedicated
  CLI rejected the no-mode and two ARC free-volume cases. BigTest retained
  4,539 bonds. Its two dedicated chain files differed only in Current Element
  indices. Other focused data files matched the baseline exactly.
- Full runs showed two and five OS threads including main. Each ARC --all
  run found 510,452 bonds. Both one-worker file sets matched all 1,007
  reference files byte for byte. At four workers TraceHBonds differed in
  frame order in three paired lists and Current Element indices in 179
  chain files. Legacy differed only in 174 chain files' indices.

| Program | ARC wall s (1 / 4 workers) | PIB wall s (1 / 4 workers) |
|---|---:|---:|
| TraceHBonds | 79.62 / 34.07 | — |
| TraceHBondsLegacy | 76.71 / 32.96 | 349.66 / 65.53 |
| FreeVolume | — | 206.29 / 204.19 |

All eight PIB files passed cell, probe, coordinate, group, finite volume and
hit-fraction checks. Each run printed the existing empty-bond diagnostic.

| Program | Workers | Samples (frames 1 / 2) | Fractions (%) | Groups | Summed volumes (rounded) |
|---|---:|---|---|---|---|
| TraceHBondsLegacy | 1 | 100,000 / 1,130,000 | 7.57000 / 7.65354 | 1,595 / 281 | 10,487 / 37,267 |
| TraceHBondsLegacy | 4 | 230,000 / 290,000 | 7.50087 / 7.61034 | 994 / 787 | 18,774 / 21,816 |
| FreeVolume | 1 | 240,000 / 620,000 | 7.60167 / 7.66581 | 943 / 406 | 19,486 / 31,134 |
| FreeVolume | 4 | 430,000 / 720,000 | 7.55209 / 7.64931 | 514 / 389 | 26,125 / 32,616 |

The largest deviation from pooled M01 hit fractions was 0.093 percentage
points. Both one-worker first frames stopped earlier than any measured
one-worker M01 trial and had more groups. Both legacy runs and one-worker
FreeVolume each logged one Maximum Possible warning, up to 0.71% excess.
Four-worker legacy and one-worker FreeVolume ran below M01 wall-time
ranges. Their sample counts of 520,000 and 860,000 were below the
corresponding M01 medians of 1,380,000 and 1,060,000.
Single runs with differing sample counts cannot determine a speed change.

To recheck the local run artifacts, inspect the validator output for FAILED
and compare each single-worker ARC directory to the baseline.

```bash
python3 -B build/m09/validate.py arc
python3 -B build/m09-legacy/validate.py arc pib
python3 -B build/m09-fv/validate.py pib
for dir in build/m09 build/m09-legacy; do
  diff -qr -x command -x metrics.json -x stdout.log -x stderr.log -x threads.txt build/baseline/arc1-0 "$dir/arc1-0"
done
```

## M10 final validation

The split was tested on 23 December 2026. The matrix is complete with
**three crashes and one numerical mismatch**. Keep these findings open.
A successful repeat does not invalidate a failed attempt.

### Setup and coverage

The fresh Linux Release build in build/m10 used source d19d8dc, GCC 16.2.1,
CMake 4.3.6, the i5-8400 and CPUs 0–5. The reference was the M01 binary
from 2fb1d1a. Its checksum and all ten input hashes passed. Compile flags,
link commands and generated configuration matched M09 after path normalization.
Existing header guard, ignored return and LAMMPS string warnings persisted.

```bash
python3 -B tests/check_archive.py build/m10
python3 -B tests/check_freevolume_cli.py build/m10/src/FreeVolume
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds build/m10/src/TraceHBondsLegacy build/m10/src/TraceHBonds
python3 -B tests/check_arc.py build/baseline/arc1-0 build/m10/legacy/arc4-0 build/m10/dedicated/arc4-5
```

All three targets passed archive and shared-state checks. The 33 legacy,
18 hydrogen-bond and 35 free-volume CLI cases passed. The 17 focused cases
each ran on reference, legacy and dedicated TraceHBonds. All 51 matched
expected statuses and data after accounting for chain indices. BigTest
retained 4,539 bonds. The ARC comparison script requires Python 3.10+
and the full 1,000-frame HBonds --all fixture. It pairs each identity row
with its length and angle, preserves multiplicity and ignores only numeric
Current Element indices in chain files. It accepted reordered legacy/arc4-0
and rejected legacy/arc4-1 as expected.

### Timings

Each configuration used one warm-up (0) and five scheduled measurements
(1–5). The order was ref, legacy, dedicated on even trials and reversed
on odd trials. All workloads ran sequentially at one then four workers
with --verbose. The observed OS thread counts were two and five including
main. Four supplemental runs (6) followed the original 72 attempts.
Tables include the five validated measurements per configuration, excluding
warm-ups and the four anomalies detailed below. This selection can bias
timings, especially for long PIB runs that crashed.

Ref is the original TraceHBonds, legacy is TraceHBondsLegacy and dedicated
is TraceHBonds for ARC or FreeVolume for PIB. Each timing or memory entry
is the median [minimum–maximum]. CPU is user plus system. Sample counts
are totals across both PIB frames per included trial in execution order.

| Case | CLI | Workers | Wall s | CPU s | Peak RSS MiB | Samples × 1,000 |
|---|---|---:|---|---|---|---|
| arc | ref | 1 | 75.01 [75.00–75.95] | 74.67 [74.62–75.60] | 386.96 [386.89–388.79] | — |
| arc | ref | 4 | 32.18 [32.11–32.34] | 75.46 [75.36–75.73] | 392.68 [392.06–395.60] | — |
| arc | legacy | 1 | 75.36 [74.56–75.56] | 75.02 [74.26–75.22] | 387.16 [387.09–387.76] | — |
| arc | legacy | 4 | 32.29 [32.27–32.43] | 75.70 [75.64–76.03] | 393.73 [392.25–394.25] | — |
| arc | dedicated | 1 | 75.42 [73.85–75.70] | 75.08 [73.51–75.34] | 387.19 [387.00–387.56] | — |
| arc | dedicated | 4 | 32.23 [32.18–32.30] | 75.79 [75.53–76.07] | 394.86 [392.17–395.46] | — |
| pib | ref | 1 | 618.14 [184.56–624.80] | 615.00 [183.51–621.65] | 80.33 [45.48–110.39] | 2140, 2230, 1660, 2150, 810 |
| pib | ref | 4 | 258.91 [66.19–382.05] | 504.52 [69.57–554.28] | 101.65 [25.83–111.84] | 1990, 1980, 330, 2040, 1240 |
| pib | legacy | 1 | 451.38 [280.49–882.65] | 443.84 [278.99–874.51] | 81.79 [68.53–107.51] | 2760, 1550, 1510, 1090, 2640 |
| pib | legacy | 4 | 277.34 [63.15–358.46] | 363.74 [66.50–607.58] | 71.16 [24.80–123.81] | 310, 1400, 2230, 1400, 2040 |
| pib | dedicated | 1 | 620.47 [207.64–711.23] | 617.19 [204.83–707.50] | 79.15 [39.67–96.20] | 2010, 730, 1970, 2550, 2210 |
| pib | dedicated | 4 | 370.95 [262.36–396.28] | 531.27 [319.50–783.90] | 97.34 [67.88–151.98] | 1860, 2410, 1490, 1250, 2570 |

Dedicated ARC median wall times were within 0.6% of reference at both
worker counts. For four-worker PIB, dedicated trials sampled a median
1.86 million points versus 1.98 million for reference, but sample counts
alone do not account for group sizes, per-frame load imbalance or the
second Monte Carlo stage. The observed wall-time difference warrants
profiling with identical inputs and sample points before drawing conclusions.

### Numerical comparisons and investigation

All 18 one-worker ARC runs matched all 1,007 M01 data files byte for byte.
Of 19 four-worker runs, 18 matched after allowing frame completion order
and chain indices. Each matching run had 558,920 candidates and 510,452
bonds across 1,000 frames. The exception, legacy/arc4-1, exited zero in
32.22 s with one fewer candidate and final bond. The only missing row
was frame 0, O444–H949 to Molecule3 O2073, length 1.85724 and angle
109.818. Lifetime and neighbor tables changed. M01 lost a different bond
in the same frame. This discrepancy precedes duplicate removal.

Manual review found that PositionsCAR queues frames during reading.
ReadCar appends to retained atom vectors while HBs can read earlier entries.
Reallocation is a plausible hazard. No race was proven. Preserve overlapped
reading and processing, including on NFS. The benchmark did not measure
the fraction processed before reader completion.

TrajectoryIndexIterator maps contiguous frame groups by TrajIdx. Chronological
indices matter for correlations even when worker completion order varies.
Lifetime sizes the table to the maximum bond count (534), but LifetimeThread
indexes that many bonds starting at frame zero (normally 496). The extra
38 entries can come from the following stored group. Matching results
against the reference cannot verify the scientific correctness of that rule.

For PIB, all 36 completed runs passed both JSON checks, including cell,
probe, coordinates, group counts, finite nonnegative volumes and hit fractions.
All printed the empty-bond message. Twelve Maximum Possible warnings across
nine runs reached 2.50% excess. The fractional result uses accepted sites
divided by throws. Group volumes use a separate integration for groups of
three or more sites. Both stages use independent random seeds and stop on
relative changes between cumulative estimates in 10,000-throw batches.
Pooled percentages below use total hits divided by total throws for each
frame. Other entries are medians [minimum–maximum] across five measurements.

| CLI | Workers | Frame | Fraction % | Pooled % | Groups | Summed volume |
|---|---:|---:|---|---:|---|---|
| ref | 1 | 1 | 7.52 [7.49–7.53] | 7.51463 | 248.00 [238.00–1741.00] | 36694.10 [7796.98–40816.39] |
| ref | 1 | 2 | 7.64 [7.62–7.68] | 7.63998 | 367.00 [270.00–459.00] | 32717.09 [30236.76–39885.67] |
| ref | 4 | 1 | 7.50 [7.45–7.56] | 7.50750 | 345.00 [292.00–1094.00] | 33237.75 [2504.71–35691.20] |
| ref | 4 | 2 | 7.63 [7.60–7.65] | 7.63198 | 289.00 [252.00–743.00] | 35918.97 [22245.69–39497.28] |
| legacy | 1 | 1 | 7.52 [7.48–7.54] | 7.50487 | 264.00 [243.00–752.00] | 37372.67 [22045.92–38891.88] |
| legacy | 1 | 2 | 7.64 [7.52–7.67] | 7.63631 | 256.00 [253.00–1359.00] | 38271.10 [3686.71–40594.38] |
| legacy | 4 | 1 | 7.50 [7.45–7.55] | 7.51906 | 370.00 [300.00–1062.00] | 32813.85 [2491.53–35864.54] |
| legacy | 4 | 2 | 7.64 [7.60–7.65] | 7.62959 | 306.00 [260.00–817.00] | 36418.10 [21786.02–39388.19] |
| dedicated | 1 | 1 | 7.55 [7.54–7.65] | 7.55313 | 317.00 [254.00–1448.00] | 34183.32 [12983.14–39101.60] |
| dedicated | 1 | 2 | 7.61 [7.59–7.67] | 7.62178 | 268.00 [248.00–446.00] | 38156.09 [30066.97–40131.50] |
| dedicated | 4 | 1 | 7.52 [7.49–7.52] | 7.51448 | 258.00 [234.00–283.00] | 37652.17 [36437.45–39101.27] |
| dedicated | 4 | 2 | 7.65 [7.60–7.68] | 7.65713 | 404.00 [245.00–1023.00] | 31400.50 [19046.74–38757.78] |

Three of 39 PIB attempts terminated with SIGSEGV. Each left only frame 1
JSON and empty stdout and stderr logs. Core dumps were disabled.

| Trial | Wall s | CPU s | Peak RSS KiB |
|---|---:|---:|---:|
| ref/pib1-5 | 1276.72 | 1264.66 | 246452 |
| legacy/pib1-1 | 869.94 | 865.67 | 153288 |
| dedicated/pib4-2 | 553.87 | 837.85 | 179724 |

The failure also occurred in the original binary. All three use the same
recursive groupRecursion traversal in src/freeVolume.cpp. Large connected
groups could exhaust the worker stack. The shell stack limit was 8 MiB
and Thread uses default pthread attributes. No backtrace establishes the
fault location. Capture a failing stack and group depth before choosing
a fix. The one-worker failures also warrant investigation independently
of concurrent frame access.

Raw runs and local-only helpers are under build/m10. Inspect series.log,
finish.log, environment.txt and each run's command, metrics.json, threads.txt
and output logs. From that directory, `python3 -B report.py` recomputes
the tables and prints FAILED and MISMATCH findings. Inspect those lines
even on a zero exit. Earlier M02–M08 build artifacts were removed after
M09. Their reports remain historical. The M01 and M09 directories remain.

## R01 grouping stack overflow

The original grouping traversal used one C++ call per active DFS site.
The new `collectGroup` keeps the site and next neighbor index for each
active call in a local vector. This preserves the order used by `groupBox`
without requiring a larger worker stack. Neighbor construction, random
sampling, integration and thread settings are unchanged. FreeVolume and
TraceHBondsLegacy both use this routine in TraceCore.

### Reproduction

The Linux diagnostic build used `post-split-baseline` (d3253a6), Release
flags plus `-g` and GDB. Source line numbers refer to the tagged version.
Logs and replay helpers are local under `build/r01/`.

- A 4,096-site chain passed with the default stack. At 128 KiB the
  original failed in `groupRecursion` with the stack pointer at the lower
  stack boundary and a fault address eight bytes below it (`chain.log`).
- The original one-worker FreeVolume on the two-frame PIB gzip input
  with a 512 KiB stack failed with 5,164 nested calls. GDB showed
  `MyThread::run` calling `freeVolume`, then `groupFreeVolume` and
  `groupRecursion` (lines 256 and 264, `pib-debug/trace.log`).
- Replaying all 115,964 rounded frame-one locations from M10 ref/pib1-1
  succeeded on an 8 MiB worker stack. For a denser stress case, concatenate
  that frame and dedicated/pib1-4 frame one in JSON group order, shuffle
  with Python `random.Random(1)` and take the first 165,000 sites. Use a
  cubic cell of side 54.94909159268694 and radius 0.75. The same stack
  overflowed at 87,331 nested calls (`dense/trace.log`).

These reproduce stack exhaustion. The three M10 crashes lack backtraces
and the original random samples, so their exact causes remain unverified.

### Regression checks

For a fresh Linux Release build, set `build` to its directory and run
from the repository root. Apply the reduced stack only in a subshell.

```bash
c++ -O3 -march=native -flto=auto -Isrc tests/freevolume_groups.cpp \
  "$build/src/libTraceCore.a" -pthread -lboost_iostreams -lbz2 -llzma -lz \
  -o "$build/check-groups"
"$build/check-groups"
(ulimit -c 0 && ulimit -s 128 && "$build/check-groups")
```

Both stack sizes passed on the patched Release build, including empty
input, periodic neighbors, a cycle, an exact cutoff, an isolated site
and the deep chain. The archive check and all 86 CLI cases passed.

For the dense replay, the original with a 32 MiB stack and the patched
build with the normal 8 MiB stack each produced 201 groups. Serializing
group sizes and every ordered coordinate in hexadecimal floating point
gave byte-identical files (`cmp` on `dense/debug.txt` and
`dense/release.txt`). This checks grouping on the same input independently
of random sampling. The increased stack was only for the reference.

The two patched FreeVolume runs on the M10 PIB gzip fixture ran concurrently
for correctness only. Both exited zero with empty stderr. The M10 JSON
validator checked both frames, including cell, radius, coordinates, group
counts, finite nonnegative volumes and fractions against logged hits.
The existing empty-bond diagnostic remained. No Maximum Possible warnings
appeared. Logs and JSON are in `build/r01/pib1` and `build/r01/pib4`.

| Workers | Frame | Hits / throws | Groups | Largest | Fraction |
|---|---|---|---|---|---|
| 1 | 1 | 119528 / 1590000 | 225 | 117784 | 0.0751748 |
| 1 | 2 | 41274 / 540000 | 495 | 37931 | 0.0764333 |
| 4 | 1 | 115237 / 1530000 | 220 | 113600 | 0.0753183 |
| 4 | 2 | 53158 / 700000 | 382 | 49756 | 0.0759400 |

These are independent random draws. One run per worker count cannot
establish statistical equivalence or rule out unrelated crashes.

## R02 ARC frame snapshots

### Diagnosis

Using the first four frames of the M10 ARC and its matching MDF, the
four-worker legacy CLI at 0e55a95 produced 12 ThreadSanitizer reports.
ReadCar (ReadCarMdf.cpp:522) appended to retained vectors and freed old
storage while HBs (HydrogenBonds.cpp:193,204,218) read hydrogen, acceptor
and donor coordinates. The patched run had zero reports and 1,989 bonds.
Both used Release with CMAKE_CXX_FLAGS_RELEASE set to
`-O1 -g -DNDEBUG -fno-lto -fsanitize=thread -fno-omit-frame-pointer`.
The first attempt lacked a plain MDF beside the plain ARC and exited
zero without processing data. After expanding the MDF, the usable runs
were build/r02/race-before2 and race-after.

In isolated diagnostic copies, pause the frame-zero worker between
obtaining the O2073 reference and copying its value for H949. Let the
reader load the next frame before resuming. The old reference changed
from (43.6041, 30.5087, 6.58821) to (48.7853, 24.2789, 3.32946).
Only O444–H949 to Molecule3 O2073 vanished, length 1.85724 and angle
109.818. Candidate and final totals fell from 2,184 and 1,989 to 2,183
and 1,988. With snapshots the reference stayed stable and both sets
matched the one-worker control. This reproduces the M10 discrepancy.
The precise scheduling of the original failure was not recorded.

### Regression

The test queues two frames and changes only retained history before
workers start. It checks frame identity, geometry and both storage modes.
It failed on 0e55a95 and passed on the fix at one and four workers.
From the root with a fresh Linux pthread Release build in `$build`:

```bash
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$build" tests/arc_snapshot.cpp   "$build/src/libTraceCore.a" -pthread -lboost_iostreams -lbz2 -llzma -lz -o "$build/check-arc-snapshot"
for n in 1 4; do
  SLURM_CPUS_PER_TASK=$n timeout 15 "$build/check-arc-snapshot" tests/arc_snapshot.arc || exit 1
done
```

At R02 the donor-acceptor distance was 2 for coordinates 1 and 4.
R05 corrected the formula and changed the fixture to require 3.
The hydrogen-acceptor cutoff uses the squared displacement directly.

### Full validation

Local artifacts are under build/r02. Diagnostic copies logged frame,
donor, hydrogen, acceptor, length, angle and donor-acceptor distance
immediately before and after RemoveDuplicates. Sorting complete rows
including hexadecimal floating-point values preserved multiplicity.
The original one-worker full-ref and patched four-worker full-after
matched exactly for 558,920 candidates and 510,452 final bonds.
The same comparison passed for sample-ref and sample-after under the
controlled pause. The instrumentation is absent from production builds.

The fresh Release build passed archive and 86 CLI checks. With the M10
ARC arguments, tests/check_arc.py matched both diagnostic runs and three
uninstrumented runs (dedicated1, dedicated4, legacy4) against
build/baseline/arc1-0 across all 1,007 tables per run. Frame completion
order and chain indices were allowed to vary. No timing claim is made.

PositionsCAR queues each frame immediately. A snapshot costs one Point
per atom per outstanding job in retained modes until collectFrames frees
it. A single worker can queue the entire trajectory before processing.
Peak memory was not measured. LAMMPS temporary jobs now pass their
existing SaveMemory setting explicitly. Retained LAMMPS paths were not
changed or checked for races here.

## R05 minimum-image distance

From the repository root with `build` set to a fresh Release build directory,
run the geometry check and repeat the R02 snapshot check above.

```bash
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$build" \
  tests/minimum_image_distance.cpp "$build/src/libTraceCore.a" \
  -pthread -lboost_iostreams -lbz2 -llzma -lz -o "$build/check-distance"
"$build/check-distance"
```

All ten cases failed against R02 and passed with R05, including noncubic
cells, reversed arguments, translations and the D4out-NPT331 frame-zero
O444–O2073 pair (74.3698 before, 2.79365 after). Point::minimumImage
already returns a displacement. Measuring its magnitude fixes the stored
distance. ListOfHBonds::donorAcceptorDistances has no CLI caller.
FreeVolume uses minimumImage directly. No PIB trajectory was rerun.

The Release build in build/r05/release passed the archive, 86 CLI and
one- and four-worker snapshot checks. With M10 ARC arguments, dedicated1
and legacy4 each reported 558,920 candidates and 510,452 final bonds.
Both passed tests/check_arc.py against build/baseline/arc1-0. All 1,007
dedicated1 data files also matched build/r02/dedicated1 byte for byte.

### Separate angle finding

Both searches in src/HydrogenBonds.cpp wrap H–A for the distance cutoff
but call Point::angle with raw coordinates. A manual frame-zero check used
build/r02/sample.arc and sample.mdf, identifying atoms by residue and name
because names repeat. For each h1o hydrogen, exclude its MDF donor and
retain o2h or o1= acceptors with minimum-image H–A distance below 2.5.
Of 718 pairs, 541 passed the raw angle threshold (>90 degrees). Sorted
donor, hydrogen and acceptor names with multiplicities matched the R02
full-ref/candidates diagnostic, with angles within 3e-13 degrees.

Wrapping both vectors from H independently in the 48.53050 cell admitted
717 pairs, adding 176 and losing none. Among the original 541, 60 angles
changed by more than 1e-6 degrees, including O444–H949–O2073 (109.82 to
160.10 degrees). This estimate covers one frame before duplicate removal.
R05 leaves angles unchanged. [R07](#r07-periodic-angles) follows the
effect through duplicate removal and lifetime analysis.

## R03 lifetime indexing

Use a fresh Release build and the full M10 ARC arguments. From the repository
root, set `build` to the build directory. The full comparison below uses
local R03 run directories. Substitute fresh run paths for later checks.

```bash
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$build" \
  tests/lifetime.cpp "$build/src/libTraceCore.a" -pthread -lboost_iostreams \
  -lbz2 -llzma -lz -o "$build/check-lifetime"
for n in 1 4; do
  SLURM_CPUS_PER_TASK=$n timeout 15 "$build/check-lifetime" || exit 1
done
python3 -B tests/check_lifetimes.py build/r03/dedicated1 build/r03/legacy4
python3 -B tests/check_arc.py build/r03/dedicated1 build/r03/legacy4
```

### Automated results

The six-frame test produced two rows instead of one on R05 (build/r03/before.log).
R03 passed with one and four workers. The test supplies frame groups in
chronological order and with frame zero last, then checks an empty first
frame. For histories 110110 and 011100 only the first pair qualifies.
Its continuous values are 1, 0.5, 0 and intermittent values are 1, 0.5, 0.5.
A separate four-worker CLI check on a modified local copy of the R02 ARC
sample moved frame-zero hydrogens away from all acceptors. It wrote the
1,493 later bonds and no lifetime file (build/r03/empty-first).

The Release build passed the archive and 86 CLI checks. Both full runs
matched across 1,007 tables with the usual ordering allowances. The Python
check independently constructs bit histories from the molecule and atom
names in the D4out bond list and compares both columns at printed precision.
All 500 lags matched for both runs. Of 1,007 one-worker tables, 1,006 were
byte-identical to R05. Only HBonds-lifetimes.dat changed, at all 499
nonzero lags. Lag one changed from 0.938192 to 0.93718 in both columns.

### Review and limits

Lifetime previously allocated 534 rows for 496 frame-zero pairs. The
extra indices could refer to the next stored group or run past the vector
if frame zero was stored last. The regression reproduced the extra rows
without deliberately dereferencing past the vector. R03 preserves the
frame-zero pair definition, moving window, worker jobs and normalization.
It does not add pairs first seen later. Full trajectory checks covered ARC,
not LAMMPS or free volume. Keep pre-R03 lifetime results as historical data.

## R04 LAMMPS frame snapshots

### Reproduction and ownership

In a Release build of 6975281, override CMAKE_CXX_FLAGS_RELEASE with
`-O1 -g -DNDEBUG -fno-lto -fsanitize=thread -fno-omit-frame-pointer`.
Run the BigTest and PIB commands above with four workers and
`TSAN_OPTIONS=halt_on_error=1:exitcode=66`. Use separate directories.
Both original runs exited 66. See build/r04/race-hb and race-fv.
ReadLAMMPSFrameCoordinates appended to thbAtom::p (ReadLAMMPS.cpp:489).
BigTest caught reallocation freeing storage read by HBs (HydrogenBonds.cpp:205).
PIB caught freeVolume reading vector size during reallocation (freeVolume.cpp:415).
Both have the same cause as R02. Reserving capacity alone leaves the size
race. These reports do not establish the cause of individual M10 crashes.

The queue mutex publishes each completed snapshot and cell dimensions.
It cannot protect reads of later changes to the original vectors.
ReadLAMMPSPositions now copies retained positions in topology order
after resolving dump IDs. HBs uses snapshotIndex for all three atoms.
FreeVolume scans positions alongside the same ordered topology. Its jobs
no longer allocate an unused bond vector. The reader releases unqueued
snapshots. collectFrames deletes queued snapshots after worker completion.
Topology and retained history outlive reader and frame jobs. Histogram and
chain analysis access retained history only after both completion barriers.

Each outstanding retained frame costs one extra Point per atom. A single
worker may queue the whole trajectory before processing it. Peak memory
was not measured. Temporary LAMMPS ID indexing is unchanged and remains
a separate issue.

### Regression procedure

Set `build` to a fresh Release build directory. The test queues two frames
with sparse IDs, shuffled rows, shifted bounds and scaled coordinates.
It swaps the retained acceptor positions before inspecting queued free-volume
inputs and running the hydrogen-bond workers. Only frame zero should bond.

```bash
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$build" \
  tests/lammps_snapshot.cpp "$build/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lbz2 -llzma -lz -o "$build/check-lammps"
for n in 1 4; do
  SLURM_CPUS_PER_TASK=$n timeout 15 "$build/check-lammps" tests/lammps_snapshot.dump || exit 1
done
```

Repeat the R02 snapshot check and the M10 CLI and archive checks. For the
full ARC comparison use the R03 lifetime reference. For BigTest compare
all nine files against a one-worker reference, using the paired bond rows
and chain index handling from tests/check_arc.py. Its 1,007-file check is
specific to ARC. Check both PIB JSON frames as described above.

### R04 evidence

Local artifacts are under build/r04. Release passed the two snapshot tests
at one and four workers, archive checks and 86 CLI cases. A four-worker
temporary LAMMPS smoke test (temp-test) with zero-based, ordered dump IDs
matched R03 list, angle and length files byte for byte. This does not
validate arbitrary IDs in temporary mode.

BigTest Release runs big1 and big4 matched the R03 one-worker ref across
4,539 bonds and nine tables. Both four-worker ThreadSanitizer runs
(tsan-big and tsan-big-resume) matched with empty stderr. The resumed
run exited zero. The full four-worker arc4-resume matched R03 across
510,452 bonds and 1,007 tables, including all 500 independently calculated
lifetime rows. The interrupted arc4 directory was retained without results.

For a bounded PIB check, isolated copies of freeVolume.cpp in replay
used mt19937 seeded with 12345 plus the zero-based frame index, sampled
1,000 points per frame and wrote accepted coordinates in hexadecimal
before grouping. Each linked with its corresponding instrumented archive.
The one-worker original (replay-ref) and four-worker fix (replay-new)
exited zero without sanitizer reports. Both files compared byte for byte
with 65 and 89 accepted points. An earlier diagnostic edit under probe
also modified the integration loop and failed to compile. The replay
restricted the edit to freeVolume. Production seeding, convergence and
grouping are unchanged. Full PIB runs use Release without instrumentation.

The original one-worker PIB process survived the interrupted shell.
The resumed run wrote to a different directory. All six JSON files
passed the M10 validator with empty stderr. The resumed run exited zero.
Exit codes for the original pib1 and pib4 runs were unavailable after
the interruption. These runs overlapped other tests. No timing comparison
or claim of statistical equivalence is made.

| Run | Frame | Hits / throws | Groups | Largest | Fraction |
|---|---|---|---|---|---|
| pib1 | 1 | 99257 / 1320000 | 247 | 97512 | 0.0751947 |
| pib1 | 2 | 77109 / 1010000 | 314 | 74911 | 0.0763455 |
| pib4 | 1 | 33086 / 440000 | 525 | 25411 | 0.0751955 |
| pib4 | 2 | 43657 / 570000 | 435 | 39465 | 0.0765912 |
| pib1-resume | 1 | 90231 / 1200000 | 266 | 88322 | 0.0751925 |
| pib1-resume | 2 | 129107 / 1690000 | 227 | 126897 | 0.0763947 |

## FV01 probe radius

Build all three Release targets. Run the [M10 archive and CLI checks](#m10-final-validation)
against this build and the [LAMMPS snapshot check](#r04-lammps-frame-snapshots).
The latter now checks the radius on both queued frames. Use a fresh output
directory for each replay.

```bash
python3 -B tests/check_probe_radius.py build/fv01/release build/fv01/replay3
```

The [test](tests/check_probe_radius.py) uses Linux and libstdc++.
It compiles a small shared object and sets LD_PRELOAD only for test
children to return seed 2 from random_device. Production engines,
distributions, convergence tests and threading remain unchanged.
Different standard library implementations can produce different points.

A single type 1 atom sits at the origin. For each radius R, the two cubic
cell sides are (1.02975 + R) divided by 0.844 and 0.835 respectively.
With these points each batch of 10,000 yields one and two hits respectively.
Two batches suffice. The test checks minimum-image exclusion, fractions,
probe metadata, isolated sites, the two-sphere formula and bounds on
four-site integration. Compare JSON bytes only under identical sampling.

### Results

The fresh GCC 16 Release build passed the archive and existing CLI checks,
14 invalid or missing radius cases, both other parsers' rejection and help
checks, and both LAMMPS snapshot checks. The replay in build/fv01/replay2
passed at one and four workers with omitted radius, explicit 0.75, legacy
--freevolume, 0.001, 0.5 and 1.123456789 Å. All 24 outputs matched across
worker counts in pairwise comparisons. Default JSON also matched explicit
0.75, legacy and the R04 FreeVolume binary byte for byte. Full PIB sampling
and timings were outside this focused test.

The initial replay remains in build/fv01/replay. Its 0.001 Å assertion
failed because OFmt leaves fixed four-place formatting active after the
first group's coordinates. Subsequent singleton volumes round to zero.
The revised check accounts for output precision and verifies both totals
against the sphere formula using the single-worker log. Concurrent console
lines can interleave. Separately, inspection found that zero hits leave
the sampler dividing by zero on the next relative-change check. No
zero-hit run was attempted. Both limitations remain open.

## FreeVolume sampling limits

Use `--analyze-pockets` for pocket and per-frame JSON checks.
See [FV17](#fv17-trajectory-json) for combined JSON. The probe replay also checks stdout, warnings and absence of JSON
in the default cell-only mode with one and four workers.

Use the [FV01 replay procedure](#fv01-probe-radius) with a fresh directory.
Include the [archive and CLI checks](#m10-final-validation), [snapshot check](#r04-lammps-frame-snapshots)
and [group checks](#r01-grouping-stack-overflow).

```bash
python3 -B tests/check_probe_radius.py build/limits/release build/limits/replay-new
```

The dedicated executable has a finite default above the recorded R04 PIB
frame counts. It keeps the 10,000-draw checkpoints. See [R10](#r10-integration-stopping)
for the group criterion. A partial final batch contributes to the estimate
without a new convergence check. In the frame search, after a zero fraction
the next batch establishes a new comparison value. Frame and group counters are independent.
The upper CLI bound follows the signed site indices used for grouping.
The cap does not guarantee a given precision or a wall-clock limit.

### Results

The fresh GCC 16 Release build in build/limits passed archive and CLI tests,
including 11 missing or invalid caps and both other parsers' rejection.
LAMMPS snapshots passed with one and four workers. Grouping passed with
normal and 128 KiB stacks. The fixed-seed replay produced 48 checked files
at one and four workers. The 12 omitted, explicit-default and legacy JSON
files matched build/fv01/premerge byte for byte. All tiny singleton volumes
matched the sphere formula. The radius boundaries produced no warning,
while 0.001 and 3.1 Å did.

Fully blocked cells stopped with zero hits and empty groups at caps of
1, 10,000, 20,001 and the default 10,000,000. The sparse run stopped at
10,001 with nonzero hits. With 20,000 draws the frame converged at the
limit while the four-site integration was marked unconverged.

A separate four-worker PIB run in build/limits/pib used production randomness
and --max-samples 10001. Both frames exited together with status zero.
Frame 1 had 736 hits in 627 groups, frame 2 had 739 in 635. Both frames
and 18 and 16 groups respectively reported the limit. JSON fractions,
location counts and finite nonnegative volumes passed. These deliberately
short estimates are for control-flow validation only. No full PIB convergence
or performance comparison was attempted.

## FV01b atom radii

Use a fresh Release build with all three targets. Run the [archive and CLI checks](#m10-final-validation),
[LAMMPS snapshot check](#r04-lammps-frame-snapshots), [group checks](#r01-grouping-stack-overflow)
and [sampling replay](#freevolume-sampling-limits). The replay now supplies
the PIB example only to FreeVolume. Use fresh output paths for both tests.

```bash
build=build/fv01b-final/release
python3 -B tests/check_atom_radii.py "$build/src/FreeVolume" build/fv01b-final/maps-new
python3 -B tests/check_probe_radius.py "$build" build/fv01b-final/replay-new
```

For a bounded overlap comparison, use the replay's seed.so with LD_PRELOAD
only for each test process and add --max-samples 10001 to the PIB command.
Run the pre-FV01b FreeVolume without --atom-radii at one worker, then the
candidate with the example at one and four. Compare both JSON files with
cmp for each pair. Keep the seed override out of production and timing runs.

### Results

The first build in build/fv01b failed the mixed legacy ARC CLI comparison.
The combined flags had triggered LAMMPS radius validation for ARC.
Requiring a trajectory path before that check restored the original output.
The first sparse fixture title contained the word “atoms”, which the
existing reader interpreted as a count. Only the fixture title changed.
The failed logs remain in build/fv01b-final/maps.

The final Release build in build/fv01b-final passed archive and CLI checks,
both snapshot worker counts, both grouping stack sizes and 48 sampling outputs.
The mapping test in maps2 rejected 18 invalid files, reported missing types
1 and 17 once each before trajectory input, and exercised types 1, 7 and 17
with one and four workers. Changing only type 17 changed occupancy. The
unused type 99 did not affect the largest cutoff. Legacy used no file.
For unsupported legacy LAMMPS types the shared check now diagnoses missing
radii before dispatch. The legacy exit convention is unchanged.

The two real PIB frames in reference, mapped1 and mapped4 matched byte for
byte with 736 and 763 hits from 10,001 points each. Both used the original
0.75 Å probe. The maximum cutoff was 2.2408 Å. These deliberate caps test
overlap decisions only. All three runs reported the same above-bound estimate
for frame 2 group 124 (5.49053 versus 5.30144). No convergence or timing
claim is made. Periodic grid construction belongs to FV04.

## FV02 FreeVolume profiling

From the repository root use a fresh Linux build directory with the two-frame
PIB gzip fixture and Python 3.10+. Keep the machine idle while timing.

```bash
base=$(mktemp -d build/fv02.XXXXXX) || exit 1
cmake -S . -B "$base/release" -DCMAKE_BUILD_TYPE=Release
cmake -S . -B "$base/profile" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS=-DTHB_PROFILE_FREEVOLUME
cmake --build "$base/release" -j4
cmake --build "$base/profile" -j4
sha256sum examples/PIB.radii
python3 -B tests/profile_freevolume.py "$base/release" "$base/profile" \
  "$base/runs" > "$base/results.jsonl"
```

The [benchmark](tests/profile_freevolume.py) alternates ordinary and
instrumented FreeVolume at one and four workers. Both use production
randomness, the default 0.75 Å probe, the explicit PIB mapping and a
20,000-draw limit per estimate. Exclude trial zero for each case. Keep
the five measured trials, including capped groups. Check the per-run
stdout, stderr and JSON alongside the summary. Compare seeded results
separately with [the sampling replay](#freevolume-sampling-limits).

Each instrumented frame emits one FV_PROFILE line on stderr. Frame-local
steady-clock intervals originally covered occupancy (including RNG setup), neighbor
construction and DFS, then all group volumes (including analytic cases).
See [FV10](#fv10-whole-cell-profiling) for updated timing boundaries.
They exclude file output and frame loading. The benchmark sums both
frames' durations, which overlap with multiple workers. Use process
wall time for elapsed time, wait4 user plus system time for CPU and
ru_maxrss for peak resident memory in KiB.

Atom and integration site counts include the successful check before
each early exit. Integration draws and checks cover Monte Carlo groups
only. Through FV04, pair checks equaled N × (N − 1) for N free sites
per frame. [FV05](#fv05-site-grid) counts candidate pairs directly.
Largest group is the maximum across both frames.
Ordinary builds omit this instrumentation. The profiling build emits
no profile records for legacy runs.

### FV02 measurements

GCC 16.2.1, i5-8400, Linux, build/fv02/results.jsonl. Mapping SHA-256
`a17ce586022659d1ce12900dfa34f478a77cb65c467c98b4e4ab2af42f620953`.
Each entry gives the median (minimum–maximum) per two-frame run.
Only the four warm-ups were excluded.

| Build | Workers | Wall s | CPU s | Peak KiB |
|---|---:|---:|---:|---:|
| ordinary | 1 | 6.183 (6.083–6.233) | 6.127 (6.035–6.145) | 21,824 (21,672–22,084) |
| profile | 1 | 6.012 (5.995–6.048) | 5.942 (5.931–5.960) | 21,752 (21,632–22,048) |
| ordinary | 4 | 3.967 (3.811–4.003) | 6.161 (6.006–6.198) | 22,008 (21,892–22,296) |
| profile | 4 | 3.817 (3.801–3.904) | 5.990 (5.985–6.039) | 22,080 (21,968–22,184) |

| Instrumented totals | One worker | Four workers |
|---|---:|---:|
| Sampling s | 4.240 (4.225–4.278) | 4.276 (4.250–4.312) |
| Grouping s | 0.073 (0.071–0.087) | 0.074 (0.072–0.075) |
| Integration s | 0.165 (0.151–0.169) | 0.151 (0.147–0.163) |
| Sampling draws | 40,000 (40,000–40,000) | 40,000 (40,000–40,000) |
| Atom checks | 376,974,404 (376,278,540–377,549,265) | 377,859,808 (377,164,068–380,047,648) |
| Free sites | 3,000 (2,987–3,085) | 3,019 (3,000–3,055) |
| Ordered pair checks | 4,499,450 (4,458,782–4,756,540) | 4,554,342 (4,500,042–4,664,142) |
| Largest group | 9 (8–12) | 12 (8–15) |
| Integration draws | 3,920,000 (3,560,000–4,060,000) | 3,580,000 (3,480,000–3,880,000) |
| Site checks | 12,911,624 (11,588,442–13,087,909) | 12,217,668 (11,477,131–12,974,170) |

Sampling took a median 94.7% and 95.0% of summed stage time at one and
four workers respectively. Optimize atom overlap first after FV03 replay.
The profile and ordinary binaries draw different points and have different
generated code. Their time difference does not establish a speedup.
Only two frames can overlap. Larger free-site populations can change the
ranking because the current pair search grows quadratically.

Measured ordinary runs capped 20/20 frames and 1,833/1,843 integrated
groups. Profile runs capped 19/20 frames and 1,867/1,878 integrated groups.
The other estimates met the existing convergence criterion. These timings
describe fixed-budget runs, not time to convergence.

Manual inspection found 42 above-bound group warnings in ordinary runs
and 51 in profile runs. All but one occurred in capped groups. In
build/fv02/runs/4-5-profile frame 2, group 267 passed the convergence
check but reported 6.3262 Å³ against a 5.30144 Å³ upper bound. Its x
coordinates are 0.1721, 54.5265 and 54.2527 Å in a 54.9491 Å cell.
Using each original predecessor in groupBox places the second point
near −0.423 Å and the third near 54.253 Å. Investigate periodic placement
and convergence separately. No geometry or convergence rule changed here.

Archive, dedicated CLI, mapping, sampling, LAMMPS snapshot and both stack
checks passed on both builds. The ordinary build passed the baseline
CLI comparisons. A separate counter check initially failed when combined
stdout and stderr split a profile row in replay-profile/partial-4/log.
Capture the streams separately as the benchmark does. A replay with
separate streams in build/fv02/split passed the one-atom counter and
empty-frame checks. All 48 seeded JSON files matched both original FV02
replays and FV01b byte for byte. The failed check remains in checks.log.

## FV03 deterministic FreeVolume replay

Run from the repository root with Python 3.10+ and the Release compiler.
Keep the replay macro confined to this standalone test. The driver uses
the production sampling loops, grouping, volume calculation and JSON writer.
It supplies points directly at both draw sites, independently of RNG seeds.

```bash
out=$(mktemp -d build/replay.XXXXXX) || exit 1
c++ -O3 -march=native -flto=auto -Isrc -DTHB_REPLAY_FREEVOLUME \
  tests/freevolume_replay.cpp src/freeVolume.cpp src/Point.cpp -o "$out/replay"
python3 -B tests/check_freevolume_replay.py "$out/replay" "$out/first"
python3 -B tests/check_freevolume_replay.py "$out/replay" "$out/second"
diff -r "$out/first" "$out/second"
```

The [Python checks](tests/check_freevolume_replay.py) write one input per
case for the [driver](tests/freevolume_replay.cpp). A and I mark atom
and integration draws. Each trace lists the occupied flags, then group
IDs, volumes, counts and coordinates in visitation order. Keep fixtures
fixed when comparing implementations. For a reference and candidate run
the checks separately, then compare corresponding trace and JSON files.
Logs can contain unrelated diagnostics.

The reference checks atom distances against 27 periodic images. Integration
uses ordinary distances in a known 3 × 1 × 1 box. Atom and integration
tangencies are misses. Free sites exactly two probe radii apart connect.
Expected site indices specify group membership and DFS order. Coordinates
must match exactly before formatting. The independent analytic volumes
allow 2 × 10⁻¹⁵ relative error for floating-point evaluation order. Printed
volumes must match at six significant digits.

Seven fixtures cover periodic faces, edges and corners, a shuffled chain,
an empty free-site list, exact cutoffs and their adjacent doubles, and
identical draws at different probe sizes. The cells exercise dimensions
that will yield one or two bins under the planned FV04 cutoff rule.
Repeat after adding the grid to exercise actual wrapping and deduplication.

### FV03 results

All seven cases produced identical repeat traces and JSON in build/fv03.
A negative control in a disposable source copy changed atom overlap from
strict to inclusive. It left integration draws unused. After improving
the failure message, the check identified the first changed decision
(periodic, zero-based draw 3). See negative.log and negative2.log.

The ordinary Release archive, CLI comparisons, mapping, snapshot,
grouping (normal and 128 KiB stacks) and sampling checks passed. All 48
seeded JSON files matched FV02. The FreeVolume executable differed only
in its build ID and compile time. Its .text section matched byte for byte.

## FV04 periodic atom grid

For current builds use the [R09 replay procedure](#r09-periodic-placement).
Historical drivers require the replay expectations from their revision.

Use the FV03 ordinary Release and standalone replay binaries as the
exhaustive reference. Keep the FV03 point fixtures unchanged. Run the
expanded suite with both drivers from the repository root. Set reference
to the FV03 build directory containing replay and release.

```bash
reference=build/fv03
out=$(mktemp -d build/grid.XXXXXX) || exit 1
c++ -O3 -march=native -flto=auto -Isrc -DTHB_REPLAY_FREEVOLUME \
  -DTHB_PROFILE_FREEVOLUME tests/freevolume_replay.cpp src/freeVolume.cpp \
  src/Point.cpp -o "$out/replay"
python3 -B tests/check_freevolume_replay.py "$reference/replay" "$out/ref"
python3 -B tests/check_freevolume_replay.py "$out/replay" "$out/grid"
diff -r --exclude=log "$out/ref" "$out/grid"
```

Only the grid driver in this comparison prints timing rows, so compare
all inputs, full-precision traces and JSON while excluding log files.
The added fixtures cover a 64-atom lattice, coordinates outside the cell,
a very sparse box and a multi-image fallback. Profile counters check for
duplicate visits in tiny grids and reduced work on the lattice.

Build ordinary and profiling binaries in a fresh base directory as in
[FV02](#fv02-freevolume-profiling). Replace the FV02 benchmark command with the following.
Supply the FV03 Release directory as the optional fourth argument to
include an ordinary reference in each benchmark round.

```bash
python3 -B tests/profile_freevolume.py "$base/release" "$base/profile" \
  "$base/runs" "$reference/release" > "$base/results.jsonl"
```

Keep seed overrides outside timing runs. For numerical comparison use
the [test seed shim](#fv01-probe-radius) on the two-frame PIB command
with the example mapping and --max-samples 20000. Compare both output
files with cmp against FV03 at one worker, running the grid with one and
four workers. Repeat the [sampling regression](#freevolume-sampling-limits).

### FV04 measurements

Linux, i5-8400, GCC 16.2.1, Release. Same PIB mapping checksum and
0.75 Å probe as FV02. Each round ran FV03, grid and profiled grid in
sequence. Exclude only the six warm-ups. Medians (minimum–maximum)
cover five trials per case in build/fv04/results.jsonl.

| Build | Workers | Wall s | CPU s | Peak KiB |
|---|---:|---:|---:|---:|
| FV03 | 1 | 6.236 (6.065–6.288) | 6.197 (5.998–6.218) | 22,036 (22,008–22,128) |
| Grid | 1 | 1.831 (1.762–1.893) | 1.810 (1.746–1.871) | 22,412 (22,384–22,484) |
| Profiled grid | 1 | 1.895 (1.785–1.964) | 1.884 (1.757–1.948) | 22,612 (22,424–22,652) |
| FV03 | 4 | 3.793 (3.706–3.960) | 5.985 (5.888–6.144) | 22,136 (22,020–22,232) |
| Grid | 4 | 1.701 (1.670–1.841) | 1.798 (1.756–1.960) | 22,584 (22,388–22,660) |
| Profiled grid | 4 | 1.714 (1.682–1.869) | 1.802 (1.759–1.969) | 22,524 (22,408–22,600) |

Ordinary median wall time improved by 3.41× at one worker and 2.23×
at four. The median peak RSS increase was 376 and 448 KiB respectively.
Only two frames can overlap. Profiled grid sampling, including construction,
took 0.0100 and 0.0105 summed seconds per 40,000 draws. Median atom checks
fell from about 377 million in FV02 to 222,006 and 221,630. Independent
timing runs use different random draws. Grouping took 0.0706 and 0.0693 s,
integration 0.1566 and 0.1556 s. These three stages exclude reading,
topology setup and output.

All 60 measured frames reached the 20,000-draw cap. Integrated groups
hit the cap in 1,781/1,790 reference, 1,824/1,839 grid and 1,766/1,780
profiled estimates. The existing above-bound warning appeared 40, 65
and 56 times respectively, including four groups across all builds that
met the convergence criterion. Keep this investigation separate. These
results measure a fixed budget and do not establish time to convergence.

### FV04 validation

All 11 exhaustive and grid traces and JSON outputs matched byte for byte.
The mixed and two-bin cases used one atom check per draw. An additional
local stress run (build/fv04/stress.py, seed 444) matched 1,024 individual
decisions and JSON outputs across 128 boxes with varied scales and radii.
Both Release builds passed the archive, CLI, mapping, LAMMPS snapshot,
grouping and sampling checks. The ordinary build also passed baseline
CLI comparisons. See build/fv04/checks.log.

All 48 seeded outputs per build matched FV03. With the test shim, both
real PIB frames also matched FV03 byte for byte at one and four workers
(1,489 and 1,553 hits). All three seeded runs reported the same three
above-bound warnings. No unrestricted convergence trial was run.

## FV05 site grid

Repeat the [FV04 procedure](#fv04-periodic-atom-grid) with the FV04
replay driver and ordinary Release build as references. For both new
builds, run the [grouping checks](#r01-grouping-stack-overflow) with
normal and 128 KiB stacks. Compare all groups and their site order with
the exhaustive search in the same binary. The 96 deterministic boxes
vary aspect ratio and probe radius. Each must skip at least one pair.
Tiny grids must check exactly N × (N − 1) / 2 pairs, even with coincident
points. Extreme squared cutoffs must preserve the exhaustive comparison.

All grouping cases passed, including the 4,096-site chain. All 11 replay
inputs, full-precision traces and JSON files matched FV04 byte for byte.
The 64-site lattice required five distance tests, down from 4,032.
Both builds passed archive, CLI, mapping, sampling and LAMMPS snapshot
checks. The ordinary build also passed the baseline CLI comparisons.
All 48 seeded JSON files per build matched FV04. Both seeded PIB frames
matched the one-worker FV04 run at one and four workers. See
build/fv05/checks.log and build/fv05/fixed.log.

### FV05 measurements

Same machine, Release settings, mapping, two PIB frames, 0.75 Å probe
and 20,000-draw budget as FV04. Each round ran FV04, FV05 and profiled
FV05 with independent draws. Medians (minimum–maximum) cover five
trials per case from build/fv05/results.jsonl. Only the six warm-ups
were excluded.

| Build | Workers | Wall s | CPU s | Peak KiB |
|---|---:|---:|---:|---:|
| FV04 | 1 | 1.905 (1.764–2.070) | 1.886 (1.747–2.052) | 22,468 (22,360–22,536) |
| FV05 | 1 | 1.843 (1.651–2.005) | 1.824 (1.648–1.986) | 22,528 (22,360–22,552) |
| Profiled FV05 | 1 | 1.882 (1.709–2.011) | 1.868 (1.690–1.992) | 22,600 (22,400–22,680) |
| FV04 | 4 | 1.751 (1.713–1.828) | 1.838 (1.824–1.921) | 22,376 (22,332–22,596) |
| FV05 | 4 | 1.759 (1.607–1.799) | 1.849 (1.668–1.863) | 22,484 (22,312–22,492) |
| Profiled FV05 | 4 | 1.808 (1.770–1.816) | 1.866 (1.838–1.880) | 22,428 (22,288–22,688) |

The ordinary median fell 3.3% with one worker and rose 0.4% with four.
Both ranges overlap. Only two frames can overlap and the full run includes
input and setup. Compared with the previous FV04 profiles, summed grouping
time fell from 70.6 to 1.28 ms and from 69.3 to 1.30 ms. Median candidate
counts were 16,660 and 16,479 across both frames. Integration took 164
and 159 ms, the largest of the three measured calculation stages.

Of 60 measured frames, 59 reported the cap. One FV04 frame converged
at 20,000 draws. Integrated groups reported the cap in 1,796/1,810 FV04,
1,817/1,834 FV05 and 1,828/1,838 profiled estimates. The existing
above-bound warning appeared 39, 48 and 46 times respectively, including
one converged group. These fixed budgets do not measure time to convergence.

### Smaller probe

To stress grouping, repeat the same benchmark in a fresh directory
with --probe-radius 0.25. In a copy of tests/profile_freevolume.py,
set root to the repository root, add that option to the FreeVolume
arguments and change the expected probe size to 0.25. Both seeded PIB
frames again matched FV04 at one and four workers. The following
medians and ranges use build/fv05/small.jsonl with the same five
measured runs per case and six warm-ups excluded.

| Build | Workers | Wall s | CPU s | Peak KiB |
|---|---:|---:|---:|---:|
| FV04 | 1 | 2.897 (2.804–3.073) | 2.853 (2.784–3.053) | 23,064 (22,932–23,188) |
| FV05 | 1 | 1.759 (1.560–1.827) | 1.723 (1.542–1.801) | 23,080 (22,980–23,160) |
| Profiled FV05 | 1 | 1.712 (1.546–1.874) | 1.682 (1.508–1.853) | 23,240 (23,096–23,324) |
| FV04 | 4 | 2.344 (2.245–2.442) | 2.941 (2.834–3.061) | 23,876 (23,780–24,040) |
| FV05 | 4 | 1.706 (1.589–1.837) | 1.712 (1.591–1.853) | 23,288 (23,184–23,372) |
| Profiled FV05 | 4 | 1.632 (1.538–1.770) | 1.628 (1.550–1.780) | 23,360 (23,352–23,588) |

Median wall time fell 39.3% at one worker and 27.2% at four. Profiled
runs had about 12,800 free sites across two frames and spent about
5.1 ms grouping. Of 60 measured frames, 59 reported the cap. Integrated
groups reached the cap in 113/114 FV04, 105/106 FV05 and 101/101 profiled
estimates. Above-bound warnings numbered 3, 4 and 6 respectively.

## FV06 integration grid

Use the [FV04 replay procedure](#fv04-periodic-atom-grid) with the FV05
driver as reference. The diagonal chain exercises the strict sphere
boundary, empty bins and changes on all three axes. The seam case
uses the images produced by groupBox. Its second site moves from
x = 0 to x = 20. Subsequent sites stay in the original cell.
A draw at x = 0 must miss and a draw at x = 20 must hit.

Use two fresh Release builds as in [FV02](#fv02-freevolume-profiling)
and set reference to the FV05 build directory. Run from the project root.

```bash
for limit in 80000 20000; do
  python3 -B tests/profile_freevolume.py "$base/release" "$base/profile" \
    "$base/runs-$limit" "$reference/release" --samples "$limit" \
    > "$base/$limit.jsonl" || exit 1
done
```

The 20,000-draw run checks overhead for small groups. At 80,000 draws
many more groups qualify for the index. Occupancy may converge at an
earlier 10,000-draw checkpoint. Preserve those runs. Empty bins require
no site checks. Repeat the seeded PIB comparison from FV04 against
FV05 with both budgets. Keep the seed shim out of timing runs.

All 13 replays matched FV05 byte for byte, including the full-precision
traces. The diagonal chain used 65 site checks instead of 706 and the
seam case used 32 instead of 173. All 48 seeded files per build and
both seeded PIB frames at one and four workers matched at the tested
budgets. Archive, CLI, mapping, sampling, grouping, reduced stack and
LAMMPS snapshot checks passed in both builds. The ordinary build passed
baseline CLI comparisons. See build/fv06/checks.log, fixed.log and large.log.

### FV06 measurements

Linux, GCC 16.2.1, i5-8400. Same PIB input, mapping and 0.75 Å probe
as FV05. Each table shows medians (minimum–maximum) over five trials
per case. Each round used FV05, FV06 and profiled FV06 in sequence with
independent draws. Exclude only six warm-ups per budget. See
build/fv06/80000.jsonl and build/fv06/20000.jsonl.

#### 80,000 draws

| Build | Workers | Wall s | CPU s | Peak KiB |
|---|---:|---:|---:|---:|
| FV05 | 1 | 5.706 (5.594–5.876) | 5.639 (5.514–5.823) | 22,900 (22,648–23,024) |
| FV06 | 1 | 5.479 (5.445–5.517) | 5.429 (5.396–5.451) | 22,848 (22,812–22,992) |
| Profiled FV06 | 1 | 5.512 (5.390–5.598) | 5.474 (5.333–5.546) | 22,992 (22,780–23,012) |
| FV05 | 4 | 3.545 (3.489–3.797) | 5.559 (4.129–5.796) | 23,796 (23,372–24,008) |
| FV06 | 4 | 3.614 (3.455–3.696) | 5.452 (5.356–5.547) | 23,872 (23,812–23,944) |
| Profiled FV06 | 4 | 3.473 (3.427–3.633) | 5.330 (5.274–5.477) | 23,872 (23,648–24,040) |

Median wall time fell 4.0% at one worker and rose 1.9% at four, where
the ranges overlap. Median CPU time fell at both worker counts. Only
two frames can overlap. The ordinary FV06 runs indexed 1,268 of 11,108
integrated groups. Frame caps occurred in 59 of 60 frames. One FV05
frame converged early. Group caps occurred in 9,139/10,664 FV05,
9,505/11,108 FV06 and 9,507/11,132 profiled estimates. Above-bound
warnings numbered 74, 63 and 60 respectively.

#### 20,000 draws

| Build | Workers | Wall s | CPU s | Peak KiB |
|---|---:|---:|---:|---:|
| FV05 | 1 | 1.734 (1.715–1.892) | 1.708 (1.694–1.847) | 22,304 (22,272–22,452) |
| FV06 | 1 | 1.750 (1.653–1.841) | 1.701 (1.638–1.821) | 22,424 (22,312–22,580) |
| Profiled FV06 | 1 | 1.740 (1.714–1.912) | 1.719 (1.676–1.874) | 22,536 (22,352–22,584) |
| FV05 | 4 | 1.596 (1.590–1.620) | 1.658 (1.645–1.685) | 22,476 (22,280–22,572) |
| FV06 | 4 | 1.716 (1.587–1.776) | 1.766 (1.637–1.817) | 22,376 (22,208–22,488) |
| Profiled FV06 | 4 | 1.620 (1.582–1.694) | 1.690 (1.651–1.756) | 22,540 (22,264–22,580) |

Median wall time rose 0.9% at one worker and 7.5% at four. Both
ranges overlap. No ordinary run had a group of 16 sites. One profiled
group qualified. At this budget there is no evidence of a speedup.
59 of 60 frames reported the cap. Group caps occurred in 1,800/1,814
FV05, 1,771/1,778 FV06 and 1,918/1,929 profiled estimates. Above-bound
warnings numbered 55, 54 and 69. The existing warnings remain unresolved.
Neither budget establishes time to convergence.

### FV06 controlled comparisons

With the test seed and one worker at 80,000 draws, both profiled builds
used 84,360,000 integration draws across two PIB frames. Site checks fell
from 649,424,406 to 403,687,910 (37.8%). Both JSON files matched.
This comparison is excluded from the independent timing trials.
Renaming a shadowing constructor parameter left both timed executable
checksums unchanged. See build/fv06/final.log.

For a separate stress test, use atom.data and mol from the sampling
regression and the example PIB mapping. Generate two frames with the
frame helper in tests/check_probe_radius.py, using side 32 for both.
Use the ordinary FreeVolume builds with --verbose, --max-samples 20000,
the default probe and one or four workers. The largest group in each
measured frame contained at least 19,974 sites. This synthetic box
exercises large connected groups and does not represent the PIB workload.

Both seeded outputs matched FV05 with both worker counts. Exclude
the four seeded checks and four warm-ups. Five independent trials per
case, alternating FV05 and FV06, gave the following wall times including
Python subprocess timeout polling overhead (build/fv06/dense.log).

| Workers | FV05 median s (range) | FV06 median s (range) |
|---|---:|---:|
| 1 | 0.965 (0.915–0.967) | 0.164 (0.164–0.164) |
| 4 | 0.465 (0.464–0.520) | 0.114 (0.114–0.115) |

16 of 20 FV05 frames and 18 of 20 FV06 frames reported the cap.
All 21 integrated groups per build reported the cap. No above-bound
warnings occurred.

## R06 FreeVolume volume bounds

Build the standalone [replay driver](#fv04-periodic-atom-grid) and run
from the repository root. The optional last argument adds a survey of the
original FV02 measured runs. Omit it for a self-contained test.

```bash
python3 -B tests/check_volume_bounds.py "$out/replay" "$out/bounds" \
  --pre-r09 --fv02-runs build/fv02/runs
```

This characterizes the pre-R09 driver. A future geometry or stopping-rule
fix should revisit the expected results. No production code changed.

### Geometry of frame 2, group 267

The [FV02 record](#fv02-measurements) has three 0.75 Å spheres. Their
union cannot exceed the sum of the sphere volumes, 5.301438 Å³. The
first and last centers are 1.817 Å apart under minimum image, so no
triple intersection is possible. Subtracting the two equal spherical caps
for each intersecting pair gives an independent union volume.

In src/freeVolume.cpp, groupBox chooses each image relative to the
previous original site. The second center moves to x = −0.4226 Å while
the third remains at 54.2527 Å. Their periodic separation is 0.37646 Å.
MonteCarloIntegration uses ordinary distances in that box and misses
their overlap. Translating all sites by 5 Å along x and wrapping into
the cell preserves periodic distances and restores the overlap.

| Placement from rounded JSON | Box Å³ | Exact union Å³ | Standard deviation at 20,000 draws Å³ |
|---|---:|---:|---:|
| Original, split | 304.12907 | 5.29998 | 0.28141 |
| Translated, compact | 12.82289 | 4.18412 | 0.04251 |

The split placement changes the target by about 1.116 Å³. More samples
cannot repair that bias. For independent uniform draws in a box of volume
B and union U, the hit probability is U/B and the standard deviation of
the volume estimate at fixed N is sqrt(U(B − U)/N). In the split box,
the binomial probability of exceeding the bound after 20,000 draws is
49.73%. Reaching at least 416 hits is much rarer (0.0215%). These are
fixed-budget probabilities before applying the stopping rule.

### Stopping and replay

MonteCarloIntegration initializes the previous fraction to 0.01.
Sampling::finished checks relative change below 0.0001 every 10,000
draws. This tests agreement between estimates and supplies no error
bound. With a 20,000 limit, the following controlled hit counts reproduce
the decisions. Synthetic draws test the logic independently of the
probability calculation.

| Placement | Hits per batch | Volume Å³ | Group status |
|---|---|---:|---|
| Split | 208, 208 | 6.32588 | Converged |
| Split | 207, 209 | 6.32588 | Capped |
| Split | 100 | 3.04129 | Converged against initial value |
| Compact | 3,263, 3,263 | 4.18411 | Converged |

The probability of exactly 208 hits twice under the split model is about
1.49 per million independent batch pairs. Moving the first and last y
coordinates by +0.000044 and −0.000044 Å preserves the printed coordinates
and reproduces the reported 6.3262 Å³ with 208 hits twice. This example
demonstrates feasibility. The original full-precision coordinates, draws
and converged hit counts were unavailable.

### Scope and follow-up

Across 40 measured FV02 frames (trial zero excluded), 93 of 3,721
integrated estimates exceeded the bound, 92 capped and one converged.
Using rounded coordinates, 36 of 169 groups with at least one missing
periodic overlap exceeded the bound, versus 57 of 3,552 without that
indicator. The indicator cannot explain every warning. It is sensitive
to rounding near tangency. A cap alone does not establish an error.

The 13 existing replays matched FV06. All five new cases matched the FV05
driver byte for byte outside logs. See build/r06/regression, final and
reference. The first probability calculation overflowed converting a
binomial coefficient to a float. Computing probabilities in log space
resolved it. The partial cases and retry directories were retained.
No new unrestricted run or performance benchmark was needed.

Separately test consistent image placement along actual overlap edges,
including branched and cell-spanning groups, before changing groupBox.
Evaluate the initial comparison and uncertainty-based stopping separately.
Clamping estimates would hide the placement error.

## R09 periodic placement

From the repository root with build/ present, run

```sh
out=$(mktemp -d build/placement.XXXXXX) || exit 1
c++ -O3 -march=native -flto=auto -Isrc -DTHB_REPLAY_FREEVOLUME \
  -DTHB_PROFILE_FREEVOLUME tests/freevolume_replay.cpp src/freeVolume.cpp \
  src/Point.cpp -o "$out/replay"
python3 -B tests/check_freevolume_replay.py "$out/replay" "$out/grid"
python3 -B tests/check_volume_bounds.py "$out/replay" "$out/bounds"
```

For a historical R09 driver add `--r09` to the bounds command. Current
drivers use the [R10 expectations](#r10-integration-stopping) by default.

The 17 replays check individual integration decisions against a direct
27-image search. Cases include a branch across two faces, a winding ring
and corner crossings. Twelve existing cases matched the previous traces
and JSON byte for byte. The seam case now uses a compact 16 Å³ box.
Four cases are new.

The eight bounds checks use FV02 frame 2 group 267 and a copy shifted
5 Å along x. Both boxes measure 12.82289036 Å³. The old split box measured
304.12907452 Å³. The analytic periodic union is 4.18412130 Å³. With the
same 20,000 uniform draws (seed 909), both placements gave identical hit
decisions, 6,510 hits and 4.17385 Å³ at the cap. Prescribed batches of
3,263 + 3,263 and 3,262 + 3,264 hits both gave 4.18411 Å³, converged and
capped respectively. A first batch with 100 hits still stops early.
R10 covers that stopping rule.

Repeat the FV04 seeded two-frame PIB comparison with one and four
workers at both budgets. Against FV06, check frame fields, occupancy,
site coordinates and group membership separately from volume estimates.
Within R09, worker counts produced byte-identical output at each budget.

| Budget | Integrated groups | Changed records | Capped before → after | Above bound before → after |
| --- | ---: | ---: | ---: | ---: |
| 20,000 | 178 | 8 | 177 → 177 | 3 → 0 |
| 80,000 | 1,102 | 108 | 920 → 918 | 5 → 1 |

All changed records spanned over half a side on at least one axis.
At 80,000 draws, 20 convergence statuses changed. The remaining warning
was unchanged in interior frame 2 group 775, capped at 19,887 hits with
5.33425 Å³ against 5.30144 Å³. No estimates were clamped.

See build/r09/final-grid, uniform, final-historical, final-checks.log,
final-seed.log, final-large.log and compare.py. All five historical cases
passed on the R06 driver. The corrected driver failed the old split-box
expectation as intended (old.log). The first gap selection chose a tangent
gap and failed seam draw 10 (after). Choosing the widest gap passed the
retry (after2). Release and profiling builds each matched all 48 seeded
FV06 JSON outputs. Archive, CLI, radii, probe, sampling, LAMMPS snapshot
and small-stack checks passed. No unrestricted timing run was performed.

## R12 sampling density and connectivity

**Recommendation.** Keep the whole-cell stopping rule unchanged. Evaluate FFV
precision and connectivity separately. If grouping matters, specify a
physical feature size and check a density series for the material and probe.
Do not treat the FFV stop or a universal draw count as evidence that
pockets have been resolved. Any future whole-cell replacement must retain
a command-line choice for the legacy rule and its independent sample cap.

### What changed as sampling increased

Two PIB frames and seeds 2, 11 and 29 give six comparisons per radius.
From 3.2 to 6.4 million draws the largest absolute FFV change was under
0.019 percentage points across all 18 comparisons. Every comparison
showed both newly discovered groups and mergers. Values below are ranges.
Density is the retained site count per Å³ at 6.4 million draws. Group
decrease and newly connected pairs are measured over the doubling.

| Probe radius (Å) | Density | Groups at 6.4M | Group decrease | Old pairs newly connected | Largest group share at 6.4M |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0.60 | 4.87–4.91 | 101–116 | 22.1–35.4% | 0.11–0.22% | 99.92–99.95% |
| 0.75 | 2.89–2.95 | 113–137 | 16.5–32.3% | 0.32–1.58% | 99.67–99.79% |
| 0.90 | 1.60–1.65 | 155–200 | 8.9–22.9% | 4.14–7.56% | 96.94–97.59% |

Even with nearly every site in one group, many small groups were
unresolved. At 0.75 Å, seed 2, frame 1 the counts went from 145 to 113
as mergers removed 52 groups and 20 new groups appeared. Extending the
same stream to the default 10 million draw cap removed another 29 and
added 15, leaving 99. Across both seed 2 frames the extension from 6.4M
to 10M connected 0.080–0.127% of old pairs at 0.75 Å and 2.20–2.45% at
0.90 Å. These are fixed-budget observations, independent of the production
stopping decision. No integration timings or group volumes were measured.

### How to interpret the measurements

The graph connects sampled accessible centers at periodic distances up
to and including twice the probe radius. Connectivity here means membership
in this graph. It does not establish a physically traversable path or a
channel winding around the periodic cell.

Each checkpoint includes every earlier site. Old components can merge,
never split. Let G be the previous group count and S the number of current
groups containing at least one old site. The reported merge count is G − S,
the number of groups lost through mergers. A new group contains no old
sites. The first row counts all groups as new.

To isolate connectivity changes from new sampling, consider only pairs of
old sites. Sum m(m−1)/2 over groups, where m counts old sites in a group.
Subtract the previous sum and divide by the number of all old pairs.
This gives the fraction of old pairs newly connected. Large groups dominate
this measure, so also examine mergers, new groups and singleton counts.
A synthetic control joins two pairs with a tangent bridge and adds an
island. Group count stays at two while four of six old pairs become
connected. One pair crosses a periodic face.

### Choosing a density for further validation

For independent uniform draws, a specific accessible region of volume v
in a cell of volume V is missed with probability (1 − v/V)^N. Thus a
starting budget for 95% probability of one or more hits in this one
region is ceil(log(0.05)/log(1 − v/V)). A spherical region of radius
0.2 Å requires 89,396 draws in a 10 Å cube and 715,177 in a 20 Å cube,
about 89.4 draws per Å³ in either case. This example concerns attempted
draws. Retained site density is smaller by the observed FFV factor.

A single hit cannot guarantee recovery of a bridge or of every pocket.
Compare successive doublings across seeds using preselected tolerances for
the observables of interest. For bulk connectivity track old pairs and
largest-group share. For small pockets track new groups and mergers as
well. Check further doublings before accepting any apparent plateau.
The two PIB frames do not support a general threshold across materials,
cell sizes or probe radii. The sphere example is an analytic illustration.

### Reproduction

Use the GCC/libstdc++ Release archive from the R10 build, unchanged in
75224a4, and the external PIB fixture. Run from the repository root.

```bash
set -e
b=build/r10-doc/release
out=$(mktemp -d build/connectivity.XXXXXX)
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$b" \
  tests/cell_connectivity.cpp "$b/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lboost_random -lboost_regex -lbz2 -llzma -lz -o "$out/observe"
for r in 0.6 0.75 0.9; do
  for seed in 2 11 29; do
    python3 -B tests/check_connectivity.py "$out/observe" "$out/$r-$seed-1" "$r" "$seed" 1
  done
  limit=10000000
  if [ "$r" = 0.6 ]; then limit=6400000; fi
  python3 -B tests/check_connectivity.py "$out/observe" "$out/$r-2-4" "$r" 2 4 "$limit"
  for i in 1 2; do
    head -8 "$out/$r-2-4/frame-$i" | cmp - "$out/$r-2-1/frame-$i"
  done
done
```

The test executable reuses the frame reader and spatial index. It
replaces the frame calculation only in the test translation unit,
using fixed seeds and recording groups before volume integration. It
stores connected components with union by size to avoid storing every
edge at high density. The index for the full sample limits each query to
earlier sites. Each frame uses the same seed for paired comparisons.
Repeated prefixes and frames within a seed are correlated.

All 18 series passed the 80k production DFS membership check. Seed 2
four-worker repeats additionally checked membership at 800k for each
radius and reproduced every one-worker row through 6.4M byte for byte.
The 0.75 Å seed 2 frame 1 site counts, largest groups and group counts
also matched R11 at 800k and 1.6M. See build/r12 for per-frame tables,
low.log, mid.log, high.log, cap-0.75 and cap-0.9. The first driver used
a power-of-two test for the doubling schedule. The final driver advances
the next checkpoint by doubling it and adds the 800k membership check.

## R10 integration stopping

For a fixed group and integration box of volume B, a uniform point hits
the union with probability p = V/B. With independent draws the hit count
is binomial. The estimate is B times the cumulative hit fraction q.
We chose a 2% relative target as a practical precision goal for group
volumes. For the R06 example this allows about 0.084 Å³ and usually
takes nine batches. A tighter target increases the draw cost.

The fixed-sample binomial Chernoff bound follows from W. Hoeffding,
[Probability Inequalities for Sums of Bounded Random Variables](https://doi.org/10.1080/01621459.1963.10500830)
(1963), Theorem 1, equation (2.1). Apply the same bound to misses for
the lower tail. FreeVolume allocates the risk across checks as follows.

In `src/IntegrationStopping.h`, `confidencePercent` sets the per-group
risk alpha = (100 − confidencePercent)/100. At complete batch k
(n = 10,000k), assign each tail probability alpha/(2k(k+1)).
At 95% confidence this gives 1/(40k(k+1)). The two tails sum over
all k to 0.05 by telescoping.
For a fixed candidate probability p, applying Markov's inequality to
exp(t hits) gives the tail bound (1-p+p exp(t))^n exp(-tnq), with t
positive for the upper tail and negative for the lower. Minimizing at
exp(t) = q(1-p)/(p(1-q)) gives exp(-nD), where

    D = q log(q/p) + (1-q) log((1-q)/(1-p)).

Exclude p when nD reaches log(40k(k+1)). D increases away from q on
either side. Testing q/1.02 and q/0.98 therefore excludes all probabilities
for which the relative error exceeds 2%. Skip the upper endpoint when
it reaches one. For all hits the second log term contributes zero.
Zero hits cannot certify relative precision. A union bound covers every
look without assuming independent checkpoints. The 5% bound concerns
the chance of ever declaring an inaccurate estimate converged for one
fixed group. It gives no conditional guarantee among runs that converge,
nor a simultaneous guarantee for all groups. It excludes geometry errors,
output rounding, capped results and uncertainty in the free-site search.

Run the [R09 commands](#r09-periodic-placement) with current sources, then

```sh
c++ -O3 -march=native -flto=auto -Isrc tests/integration_stopping.cpp -o "$out/trials"
"$out/trials"
```

All 17 geometry cases and 16 bounds cases passed. The initial 100 hits
and two equal 3,263-hit batches no longer trigger early convergence.
Nine such equal batches pass. Tests include zero and rare hits, partial
caps, all hits and convergence exactly at the cap. The historical R06
and R09 drivers passed with --pre-r09 and --r09 respectively.

The standalone test samples independent binomial batch counts directly
using seed 910. Each row uses 10,000 trials. Errors exceed 2% of the true
volume. The sphere has unit radius. Mean draws have a 5% regression tolerance.

| Geometry | Cap | Mean draws | Capped | Errors among converged | Errors among capped |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sphere in box of volume 8 | 1,000,000 | 30,126 | 0 | 3 | 0 |
| R06 compact union | 1,000,000 | 90,000 | 0 | 0 | 0 |
| Sphere in box of volume 64 | 2,000,000 | 942,784 | 0 | 0 | 0 |
| Sphere in box of volume 4096 | 80,000 | 80,000 | 10,000 | 0 | 8,661 |

Repeat the seeded two-frame PIB procedure from R09 at one and four workers.
JSON matched byte for byte across worker counts. Frame fields, locations,
group order and analytic volumes matched R09. At 20,000 draws capped groups
rose from 177 to 178 of 178. At 80,000 they fell from 918 to 776 of 1,102.
Frame 2 group 775 still exceeded the bound at the cap. Profiled integration
draws fell from 84.56 to 82.96 million. One single-worker run per version
gave summed integration times of 3.79 and 3.88 seconds respectively.
These are spot checks only. No unrestricted benchmark was run.

Release and profiling builds passed archive, CLI, mapping, probe, sampling,
snapshot and stack checks. The initial probe comparison expected identical
legacy and dedicated four-site volumes. With seed 2, legacy still used
70,000 draws (2.00443 Å³), while FreeVolume used 40,000 (1.99914 Å³).
The regression checks both values and equality of all other fields.
The first local PIB comparison script used an incorrect reference path.
See build/r10/compare2.py for the retry, checks.log and final-checks.log
for regression attempts, final-bounds, final-trials.log and prof-* for results.

After naming the parameters, the 40,000-trial summary, 48 sampling JSON
files and all 33 replay traces and JSON files matched 4574920 byte for
byte. Seven hit counts at every supported full checkpoint gave 1,503,236
matching decisions. See build/r10-doc for the comparison and Doxygen output.

## R11 whole-cell FFV stopping

**Decision.** Keep the current whole-cell default for now. The R10
uncertainty test is a promising option for FFV alone. Grouping needs a
separate minimum sampling density or a validated stability test. Two
PIB frames cannot establish a transferable minimum. Before changing the
default, test progressively denser samples across cell sizes, probe radii
and materials, recording connectivity and the share of sites in the
largest group. An FFV precision target alone cannot certify those results.

Any future replacement must let FreeVolume users explicitly select the
original whole-cell rule on the command line. A proposed spelling is
`--cell-stopping legacy`. This is not an available flag yet. Preserve
the 10,000-draw checks, initial 2.0, positive previous estimate, strict
relative change below 0.00001 and independent --max-samples safeguard.
Verify identical seeded frame draws, sites and groups against R10 with
one and four workers. Keep R10 group integration and TraceHBondsLegacy
unchanged.

### Reproduction

Use a fresh directory under build/ and a normal CMake Release build of
75224a4. The recorded run reused build/r10-doc/release from ee41dcf,
which has identical production sources. Run from the repository root.

```sh
out=$(mktemp -d build/cell.XXXXXX) || exit 1
c++ -O3 -march=native -flto=auto -Isrc tests/cell_stopping.cpp src/Point.cpp -o "$out/trials"
"$out/trials"
python3 -B tests/check_cell_density.py build/r10-doc/release "$out/pib"
```

Pass the path to your Release build as the first Python argument.
The C++ test includes freeVolume.cpp to call both private sampling
methods directly. The Python test compiles a temporary instrumented
copy against TraceCore. It seeds the cell generator, records both stop
times and calls the production grouping function on common prefixes.
It stops before volume integration, which cannot affect grouping. No
production source or executable is modified. Use the Linux GCC/libstdc++
environment and the external two-frame PIB fixture from R09.

### Accuracy and cost

For a fixed frame with independent uniform points, the accessible count
is binomial. Apply the [R10 bound](#r10-integration-stopping) to this count,
using the same 2% relative target and 5% maximum per-frame risk across
all checks. At 7.5% FFV this permits 0.15 percentage points of error,
a useful comparison at roughly the current mean draw cost on this case.
This is an exploratory precision target. The scientific tolerance for
other materials remains open. The risk applies to false declarations
per frame, without a simultaneous guarantee across a trajectory.

For each known FFV, 10,000 paired runs share independent binomial batches
until one rule stops. The other continues on the same stream (seed 911).
The limit is ten million draws. Each pair of entries below gives current
then candidate. A false stop means declaring convergence more than 2%
from truth under this evaluation target. Capped estimates are separate.
MAE is mean absolute error including caps, in fractional units.

| True FFV | Mean draws | MAE | False stops | Caps | Caps outside target |
| --- | ---: | ---: | ---: | ---: | ---: |
| 0% | 10M / 10M | 0 / 0 | 0 / 0 | 10000 / 10000 | 0 / 0 |
| 0.01% | 1.435M / 10M | 6.96e-6 / 2.49e-6 | 606 / 0 | 631 / 10000 | 570 / 5078 |
| 0.1% | 2.646M / 10M | 4.16e-5 / 8.16e-6 | 2341 / 0 | 699 / 10000 | 199 / 528 |
| 1% | 1.411M / 8.768M | 1.03e-4 / 2.69e-5 | 1017 / 0 | 0 / 0 | 0 / 0 |
| 7.5% | 819111 / 793050 | 2.88e-4 / 2.38e-4 | 87 / 0 | 0 / 0 | 0 / 0 |
| 50% | 442875 / 40000 | 6.80e-4 / 2.01e-3 | 0 / 0 | 0 / 0 | 0 / 0 |
| 100% | 20000 / 10000 | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |

The candidate converged in 40,000 runs. All 30,000 runs at the three
lowest fractions reached the cap. Zero hits cannot demonstrate relative
precision or prove a blocked cell. Keep cap warnings and partial-batch
accounting. For rare access, evaluate an absolute precision target only
after establishing a scientifically meaningful threshold. At 50% the
candidate saved draws but increased mean error within the target.

### Grouping sensitivity

PIB probe radius 0.75 Å, seeds 2, 11 and 29, two frames per seed.
Density is retained sites per Å³ of cell volume. Columns show ranges
over six frame and seed combinations. Prefixes within each run share
draws. The same seed is reused across frames.

| Prefix | Draws | Density | Groups | Singletons | Largest group in sites |
| --- | ---: | ---: | ---: | ---: | ---: |
| Current rule | 230k–870k | 0.105–0.394 | 305–964 | 125–369 | 1031–62905 |
| Candidate | 770k–800k | 0.355–0.361 | 317–351 | 127–142 | 55656–57673 |
| Twice candidate | 1.54M–1.60M | 0.712–0.725 | 202–240 | 60–88 | 115252–118321 |

Doubling candidate draws changed FFV by at most 0.044 percentage points
but reduced group counts by 30.6–42.5%. Largest-group share rose from
93.0–96.4% to 97.6–98.8%. At seed 11 frame 2 the current rule stopped at
230k with 7.580% FFV and 964 groups. At 780k the candidate gave 7.586%
and 350 groups. Neither sample establishes the true group count.

Seed 2 matched the R10 80k prefix counts and produced byte-identical
metrics with one and four workers. See build/r11/final-pib and
final-trials.log. The first simulation report (trials.log) used floating
point comparisons that misclassified some exact 2% ties. The final report
compares integer hit errors exactly for these probabilities. The separate
20,001-draw regression covers a partial cap after two equal sparse batches.

## FV07 cell sampling

Run the [sampling regression](#freevolume-sampling-limits) and
[mapping checks](#fv01b-atom-radii) on a fresh Release build. Repeat
[R11](#r11-whole-cell-ffv-stopping) with that build's directory in place
of build/r10-doc/release. The candidate now uses the same confidence
check as production. Compare the seeded density rows with the frame
summaries from FreeVolume using the same PIB inputs, seed 2 shim and
`--cell-stopping confidence` without pocket analysis.

Results in build/fv07.jViWut at one and four workers:

- The pre-FV07 build at 985bb78 and the updated replay produced 48
  byte-identical JSON files across dedicated and legacy runs. Default
  cell-only runs reported the expected hits, draws, FFV and cap warnings
  without writing JSON. Explicit legacy matched the default stopping rule.
- Confidence stopped after one full batch for the open control. Equal
  sparse batches continued through a 20,001-draw partial cap. Zero hits
  also reached the cap. All 70,000 paired trials matched the R11 log
  (trials.log). All eight density tables matched R11 (density/).
- With the two-frame PIB fixture and seed 2, cell confidence stopped at
  59,816/800,000 and 59,466/780,000 hits/draws (pib-full-*). At a 20,000
  cap both rules matched the reference pocket JSON and cell counts
  (pib-ref-*, pib-legacy-*, pib-confidence-*, pib-cell-*). These capped
  runs check compatibility only. Pocket resolution remains open for FV08.
- Archive, CLI, mapping, LAMMPS snapshots, both grouping stack sizes,
  R09 grid and bounds replays and R10 integration trials passed.

## FV08 pocket sampling

**Finding.** Only the 0.60 Å probe met both bulk tolerances across the
final two doublings. For that probe the sampled graph's bulk metrics
were stable over the tested range starting at 9.64 attempted draws/Å³.
Every doubling in that range still added and merged pockets for every
probe. Do not use this density as a general pocket stopping threshold.
In FV09 report pocket resolution as unverified for these cases, even
after FFV convergence.

Each row covers 24 transitions (two doublings, two volumes, three seeds
and two frames). The first two metrics are maxima. The last two are
ranges relative to the previous group count.

| Probe (Å) | Old pairs newly connected | Largest share change (percentage points) | Groups lost to mergers | New groups |
| --- | ---: | ---: | ---: | ---: |
| 0.60 | 0.48% | 0.24 | 39.4–55.9% | 13.6–30.4% |
| 0.75 | 2.32% | 1.17 | 32.9–45.9% | 7.9–19.7% |
| 0.90 | 20.41% | 11.86 | 25.2–39.0% | 8.9–19.3% |

### Detection and connectivity

Use a sphere of radius 0.60 Å in accessible **probe-center space** as a
specific detection target, independent of the probe radius. This is a
study choice, not a measured minimum pore size. For one such sphere the
[R12 miss formula](#r12-sampling-density-and-connectivity) gives 95% or
greater detection at 549,340 draws in the 165,913 Å³ PIB cell and 1,098,681
in the doubled cell. Both require about 3.31 attempted draws/Å³. That
calculation assumes the whole sphere is accessible. It cannot guarantee
a hit in every pocket or a bridge between pockets.

Use two PIB frames, seeds 47, 73 and 101 and the same radii as R12.
Double the periodic cell along x without stretching the material. Draw
independently across the enlarged box and fold only atom queries back
into the original. Group in the enlarged box. Match attempted draws per
Å³ by doubling the budget as well, up to 6.4M and 12.8M respectively.
The latter exceeds the default cap for this experiment. Retained sites
per Å³ depend on FFV. Frames, cell sizes and prefixes sharing a seed are
paired observations, not independent trials.

Screen the final two doublings (9.64 → 19.29 → 38.57 attempted draws/Å³)
against the following exploratory tolerances chosen before analysis.
Require every seed and frame at both volumes to pass both steps.

- **Bulk connectivity**. At most 1% of previously sampled pairs become
  connected and the largest component's share of sites changes by at most
  0.5 percentage points in either direction.
- **Pocket turnover**. Groups lost to mergers and newly discovered groups
  each number at most 5% of the previous group count. Track them separately
  since they can cancel in the net change.

These are sensitivity checks on the sampled graph. They do not measure
physical transport, bound volume errors or supply a statistical stopping
rule. Only PIB has a supplied radius map. Replication controls volume at
fixed microstructure and cannot establish transfer to a different material.

### Reproduce the PIB comparison

Use a Release archive built from FV07 or FV08 and Python 3.10+ without
assertion suppression. Run from the project root with the PIB fixture.

```bash
set -e
b=build/fv07.jViWut/release
out=$(mktemp -d build/fv08.XXXXXX)
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$b" \
  tests/cell_connectivity.cpp "$b/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lboost_random -lboost_regex -lbz2 -llzma -lz -o "$out/observe"
python3 -B tests/check_pocket_density.py "$out/observe" "$out/runs"
python3 -B tests/check_pocket_density.py --report "$out/runs"
```

The driver runs up to three processes concurrently. Each four-worker
process handles two frames. The observer compares the complete partition
against production DFS at 80k and 800k draws. As in R12, it skips volume
integration. Use the report command to recheck saved tables without
repeating the sampling runs.

The recorded run in build/fv08.RLL0AC passed all 36 frame series and
the synthetic bridge control. One-worker repeats at 0.75 Å and seed 47
matched the four-worker tables byte for byte in both cells. A separate
80k control (control/) matched a folded cell against two explicit atom
copies, retaining 77,685 sites each. The original 0.75 Å seed 2 run
(reference/) matched both archived R12 tables. See final-report.log for
the aggregate checks. No production code or sample limits changed.

## FV09 sampling status

Keep the FV07 defaults. [FV08](#fv08-pocket-sampling) found no validated
minimum for individual pockets. Neither a hit in one feature nor stable
bulk connectivity establishes a resolved pocket distribution. Applying a
fixed minimum could change which groups are found without providing that
assurance. Pocket runs therefore use sites from the selected cell rule and
report resolution as unverified. Keep `--cell-stopping legacy` available
for reproducibility. Choose `confidence` explicitly when a relative FFV
error target is needed. No rule certifies an estimate that stopped early
because it exhausted its sample budget.

Run the [sampling checks](#freevolume-sampling-limits) with a fresh Release
build. In the sparse 20,000-draw test the cell converges exactly at the
limit but a group is capped. Verify the separate warnings and status fields.
The partial-batch test checks exhaustion, and cell-only runs must omit both
the pocket message and JSON. For a Linux comparison with the two-frame PIB
fixture, use the FV07 binary and the seed shim from the probe checks.

```bash
ref=build/fv07.jViWut/release/src/FreeVolume
b=build/fv09.Ns5XNh
python3 -B tests/compare_sampling.py "$ref" "$b/release/src/FreeVolume" \
  "$b/final/seed.so" "$b/pib-repeat" > "$b/pib-repeat.log"
```

For each case trial zero uses seed 2 to compare exact hit and draw counts
and all previous JSON data, including member coordinates and volumes.
Exclude those seeded runs from performance measurements. Alternate build
order for three further unseeded pairs. Measure end-to-end elapsed seconds
and Linux peak resident KiB via wait4. Cell-only runs use the default cap.
Pocket runs use 20,000 draws per frame and per integrated group to bound
cost. Compare builds within each row only. Draw counts can vary across
runs, especially for legacy cell stopping.

Medians from build/fv09.Ns5XNh/pib.log, with all 48 unseeded runs included.

| Workers | Rule | Analysis | FV07 s | FV09 s | FV07 KiB | FV09 KiB |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 1 | legacy | cell | 2.032 | 1.905 | 22292 | 22256 |
| 1 | legacy | pockets | 1.869 | 1.702 | 22444 | 22544 |
| 1 | confidence | cell | 2.033 | 2.002 | 22244 | 22284 |
| 1 | confidence | pockets | 1.725 | 1.778 | 22468 | 22460 |
| 4 | legacy | cell | 1.796 | 1.717 | 22008 | 22232 |
| 4 | legacy | pockets | 1.634 | 1.649 | 22404 | 22392 |
| 4 | confidence | cell | 1.712 | 1.795 | 22088 | 22180 |
| 4 | confidence | pockets | 1.722 | 1.736 | 22404 | 22412 |

The small timing sample shows no consistent speed change. Peak RSS
medians differed by at most 224 KiB. All eight seeded pairs matched,
including complete pocket membership at the bounded budget. Both worker
counts reproduced the FV07 confidence results of 59,816/800,000 and
59,466/780,000 hits/draws. The 70,000 R11 paired trials reproduced the
reference log. No new density criterion was tested or inferred.

The probe replay matched all 60 FV07 payloads after excluding the three
new frame fields. Legacy JSON matched byte for byte. Archive, CLI, mapping,
LAMMPS snapshots, normal and reduced stack grouping, grid replay and volume
bounds checks passed. Existing compiler warnings remain in build.log.

## FV10 whole-cell profiling

Use the [FV02 build commands](#fv02-freevolume-profiling) for ordinary
and instrumented Release builds. Set `ref` to a Release build directory
from FV09 (a15e7d5). The roadmap commit c0920f7 has identical source.
Run on an otherwise idle Linux host with Python 3.10+ and libstdc++.

```bash
python3 -B tests/check_probe_radius.py "$base/release" "$base/probes"
python3 -B tests/profile_cell.py "$ref" "$base/release" "$base/profile" \
  "$base/probes/seed.so" "$base/cell" > "$base/cell.log"
```

The [driver](tests/profile_cell.py) takes the first eight frames of
datafiles/PIB/dump-000000.lammpstrj.xz and writes plain and gzip copies
under the fresh output directory. The plain prefix has SHA-256
`c0a772deff7a1bf46e76fd139fb1990f678015fcc00a16adc9e708a4a5b777ff`.
Use the default probe, examples/PIB.radii and each stopping rule. Compare
seed 2 hits, draws, printed FFV and status by frame against a single-worker
reference. Require no pocket files. Exclude all seeded and profiling
runs from timing. Each ordinary trial uses production randomness and
includes startup and shutdown. Keep raw draws alongside throughput.

With `THB_PROFILE_FREEVOLUME`, stderr contains the following records.

- FV_POOL measures topology and radii preparation, then the interval from
  reader dispatch through collection of all results.
- FV_JOB measures elapsed time inside each reader or frame job. Estimate
  idle worker-seconds as worker count times the dispatch interval minus
  summed job durations. This includes queue overhead and excludes startup.
  Time blocked on file input counts as busy for the reader.
- FV_READ separates ID searches, retained history appends and snapshot
  copying. Remaining frame input includes stream reads, decompression,
  parsing and coordinate conversion. Compare the same four-worker seeded
  run on plain and gzip input to estimate the net compression cost.
  Buffering, cache state and per-atom timer overhead affect this estimate.
- FV_PROFILE reports grid construction and sampling separately. Sampling
  excludes RNG initialization from FV10 onward. For pocket runs the row
  also includes grouping and integration. Durations from different workers
  can overlap. Use ordinary process wall time for end-to-end comparisons.

### FV10 results

Linux i5-8400, GCC 16.2.1, build/fv10.ivHKeE/run.log. Medians include
all three unseeded ordinary runs per case. Twelve seeded runs (including
two references and two plain-input checks) are excluded. All comparisons
matched FV09 by frame, totaling 5,480,000 legacy and 6,290,000 confidence
draws per seeded run.

| Rule | Workers | Wall s | Frames/s | Peak KiB | Draws |
| --- | ---: | ---: | ---: | ---: | ---: |
| Legacy | 1 | 4.878 | 1.640 | 27708 | 6630000 |
| Legacy | 4 | 3.450 | 2.319 | 27500 | 6420000 |
| Confidence | 1 | 5.384 | 1.486 | 27712 | 6240000 |
| Confidence | 4 | 3.654 | 2.190 | 27500 | 6250000 |

Seeded four-worker gzip profiles in seconds, with sampling and grid
times summed across frames and idle capacity in worker-seconds.

| Rule | Setup | Reader | Input | Lookup | History | Snapshot | Grid | Sampling | Idle |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy | 0.813 | 2.664 | 0.181 | 2.459 | 0.020 | 0.0034 | 0.0019 | 1.300 | 7.321 |
| Confidence | 0.823 | 2.524 | 0.189 | 2.313 | 0.018 | 0.0034 | 0.0019 | 1.516 | 6.782 |

ID searches consumed about 92% of reader time in both profiles. Plain
input took 0.129 and 0.126 s in the input column. This short local test
supports prioritizing FV11. It does not predict NFS or full-trajectory
scaling. FV15 covers those comparisons.

## FV11 LAMMPS atom lookup

Build as in [FV10](#fv10-whole-cell-profiling) with FV10 (d347a5e)
as the reference. Repeat the [R04 snapshot checks](#r04-lammps-frame-snapshots)
and run the dedicated executables on the same shuffled, sparse fixture.

```bash
python3 -B tests/check_lammps_ids.py "$base/release" "$base/ids"
```

The topology owns a single hash table of borrowed atom pointers. Bond
endpoints, molecule ranges and retained trajectory rows use it. At FV11, temporary
coordinates still followed dump order. [R15](#r15-lammps-snapshot-indexing) corrected this. The test checks the
hydrogen-bond identities and both free-volume frame reports. In a second
dump an unknown ID in frame two must stop publication, drain frame one
and report the ID. FreeVolume propagates reader failure. TraceHBonds
suppresses incomplete tables but RunCommandLine still returns success.
The first test attempt in build/fv11.3fEFIC/ids expected both exit codes
to be 1. The corrected check in ids2 covers the existing CLI difference.

### FV11 results

Eight local PIB frames on the FV10 host, build/fv11.3fEFIC/run.log.
All 12 ordinary unseeded runs contributed to the medians. Exclude the
12 seeded checks as in FV10. Both rules matched FV10 by frame at one
and four workers, including hits, draws, printed FFV and stop status.

| Rule | Workers | FV10 s | FV11 s | FV11 frames/s | Peak KiB | Draws |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Legacy | 1 | 4.878 | 1.682 | 4.755 | 28516 | 6200000 |
| Legacy | 4 | 3.450 | 0.527 | 15.180 | 28972 | 6200000 |
| Confidence | 1 | 5.384 | 1.670 | 4.790 | 28608 | 6230000 |
| Confidence | 4 | 3.654 | 0.588 | 13.606 | 29292 | 6250000 |

Four-worker seeded gzip profiles show reader throughput rising from
3.00 to 44.12 frames/s for legacy and 3.17 to 44.08 for confidence.
Lookup time fell from 2.459 to 0.0074 s and 2.313 to 0.0078 s respectively,
including timer overhead. Topology setup fell from about 0.82 to 0.032 s.
Peak RSS medians rose by 808–1,792 KiB. Timings use separate FV10 and
FV11 runs with independent random draws. Repeat on longer trajectories
and NFS before generalizing the speedups.

## FV12 direct snapshots

Repeat the [FV11 checks](#fv11-lammps-atom-lookup) with FV11 (b444053)
as the reference and the [FV10 build procedure](#fv10-whole-cell-profiling).
Use the ordinary Release builds and seed shim for the long memory check.

```bash
python3 -B tests/check_snapshot_memory.py "$ref" "$base/release" \
  "$base/probes/seed.so" "$base/long" > "$base/long.log"
```

The [memory check](tests/check_snapshot_memory.py) compares all 501 frames
of datafiles/PIB/dump-000000.lammpstrj.xz at seed 2 with 10,000 draws per
frame. All frames reached the legacy rule's cap. Compare hits, printed FFV
and status by frame across builds and worker counts. These runs test
memory and reproducibility only. Use the short benchmark for timing.

| Workers | FV11 peak KiB | FV12 peak KiB | Reduction |
| ---: | ---: | ---: | ---: |
| 1 | 492092 | 249572 | 49.3% |
| 4 | 272964 | 31164 | 88.6% |

One measurement per case on Linux in build/fv12.sYwYpY/long.log. The
reader still occupies a worker. With one worker, all snapshots queue
before sampling starts. With more workers the queue can still grow if
sampling falls behind. Cell dimensions and angles remain in PBC.

The R04 fixture now checks empty atom histories for dedicated FreeVolume,
distinct cutoffs in topology order, and retained history for legacy and
hydrogen-bond snapshots. The ID test rejects duplicate, missing, unknown
and truncated coordinates before queuing a direct snapshot. All 60 seeded
probe JSON files matched FV11 byte for byte in each build configuration.
In direct mode FV_READ reports zero history time. Snapshot time includes
vector initialization and indexed writes.

The eight-frame runs in run.log matched FV11 under both seeded rules.
Ordinary medians include all three unseeded runs per case. Exclude all
12 seeded checks and the four long memory runs. With one and four workers
respectively, legacy took 1.703 and 0.552 s and confidence took 1.640 and
0.565 s. Independent sample counts vary. No consistent speedup was observed.

## FV13 packed atom grid

Repeat the [FV10 benchmark](#fv10-whole-cell-profiling) and the
[FV04 replay](#fv04-periodic-atom-grid). Build the replay with profiling
to check the number of distance tests. The packed case interleaves bins,
uses different radii within one bin and checks early exits, a periodic
hit and exact tangencies. Compare the trace and JSON with FV12 (92d42cd).

The exploratory runs used the eight-frame PIB gzip input, confidence
stopping, one worker and seed 2. Every variant matched the FV12 result
by frame with 6,290,000 draws and 34,848,816 atom checks. Times are
medians of three profiled runs in alternating order. Grid and sampling
times sum over frames. Wall time includes input and grid construction.

| Layout | Grid ms | Sampling s | Wall s | Peak KiB |
| --- | ---: | ---: | ---: | ---: |
| FV12 linked bins | 1.42 | 1.466 | 1.682 | 24492 |
| Packed positions and cutoffs | 3.68 | 1.195 | 1.402 | 25424 |
| Precomputed neighbor lists | 44.53 | 1.207 | 1.458 | 26664 |
| Packed with lists | 46.64 | 1.204 | 1.455 | 27368 |

Peak RSS comes from one separate run per layout using the existing
gzip file. Preparing the input in the timing driver raised its inherited
RSS floor to about 28 MiB. See build/fv13.4yZE7x/screen.log and rss.log.
The list prototypes stored up to 27 unsigned indices per atom in visit
order. Packing alone had the lowest median wall time and used less memory
than either list variant. It adds setup work that short runs may never
recover. Each active grid stores one position and squared cutoff per
atom and releases its temporary links before sampling. Site queries
retain linked bins. Legacy and far-unwrapped frames retain exhaustive scans.

For the final Release comparison, reuse the compressed prefix and the
run helper in tests/profile_cell.py. Alternate FV12 and FV13, reversing
order on trial two. Use the seed shim for both builds in all three pairs
per case. Compare hits, draws, printed FFV and status by frame. Median
wall time and median peak RSS from pair.log include all 24 runs.

| Rule | Workers | FV12 s | FV13 s | FV12 KiB | FV13 KiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| Legacy | 1 | 1.476 | 1.237 | 24312 | 25200 |
| Legacy | 4 | 0.617 | 0.541 | 24720 | 27024 |
| Confidence | 1 | 1.652 | 1.374 | 24440 | 25176 |
| Confidence | 4 | 0.591 | 0.499 | 25388 | 27796 |

All seeded results matched FV12 and the FV10 procedure matched FV09.
Profiled atom checks matched FV12 frame by frame under both rules.
Separately, ordinary unseeded medians in run.log were 1.318 and 0.451 s
for legacy and 1.369 and 0.501 s for confidence at one and four workers.
These include all three trials per case and exclude the 12 seeded checks.
Full trajectory scaling remains for FV15.

## FV14 coordinate generation

Run the [FV10 procedure](#fv10-whole-cell-profiling) first. Reuse its
profile build, seed shim, eight-frame prefix and one-worker profile logs.
Use the same compiler and Release optimization flags for the standalone
probe so that the constructor arguments have the same evaluation order.

```bash
c++ -Wall -Wextra -O3 -march=native -flto=auto -Isrc \
  tests/freevolume_coordinates.cpp src/Point.cpp -o "$base/coordinates"
python3 -B tests/profile_coordinates.py "$base/profile" "$base/coordinates" \
  "$base/probes/seed.so" "$base/cell" "$base/coordinates-run" > "$base/coordinates.log"
```

The probe repeats the freeVolume draw expression for each frame's box
and sample count. Each frame starts a fresh mt19937 with test seed 2.
Timers surround the entire draw loop, excluding seeding and setup.
Three sums keep the coordinates observable and must repeat across trials.
The driver checks frame IDs, samples, hits, caps and atom checks against
the baseline. It alternates the order of the probe and the profiled
FreeVolume process. Use one worker to avoid contention.

FV13 (65b58c9) on the PIB prefix gave the following medians over five
pairs per rule. Each ratio divides summed probe time by summed sampling
time for that pair. No trials were excluded. See build/fv14.mKaJkF/results.log
and results/ using build/fv13.4yZE7x/run as the baseline.

| Rule | Draws | Coordinate seconds | Sampling seconds | Median ratio | Range |
| --- | ---: | ---: | ---: | ---: | ---: |
| Legacy | 5,480,000 | 0.190 | 1.013 | 18.7% | 18.5–20.3% |
| Confidence | 6,290,000 | 0.217 | 1.153 | 18.8% | 18.6–18.9% |

This estimates the cost in isolation. The sums add work and the CPU may
overlap draws with atom checks in the real loop. The denominator excludes
input and grid setup. If costs were additive, halving coordinate time
would save roughly 9% of sampling time. Actual end-to-end savings need
measurement. Defer generator changes given the limited potential gain and
the requirement to preserve the random sequence. Revisit only if full
trajectory measurements justify a sequence-preserving experiment.

## FV15 full trajectory

Use ordinary Release builds of FV09 (a15e7d5), FV10 (d347a5e) and the
candidate with the same compiler and flags. Obtain seed.so from the
[FV10 procedure](#fv10-whole-cell-profiling). Run on Linux with the
501-frame PIB input. For an NFS comparison, pass an identical trajectory
on the mount and use a separate output directory. Keep topology and
molecule files local. Leave the filesystem cache in place.

```bash
python3 -B tests/profile_trajectory.py "$fv09" "$fv10" "$current" \
  "$base/probes/seed.so" datafiles/PIB/dump-000000.lammpstrj.xz \
  "$base/local" > "$base/local.log" 2>&1
```

For each stopping rule, compare the seed-2 hits, sample count, printed
FFV and status by frame against FV09 with one worker. Check FV10 and
the candidate with one and four workers. Exclude those ten seeded runs
from timing. Run three ordinary trials per case sequentially, reversing
the case order on trial two. Time from process launch through exit.
Record throughput as 501 divided by elapsed seconds and peak resident
memory from wait4. Independent draws can change the work per run.

### FV15 results

Linux i5-8400, local NVMe, original XZ file, whole-cell mode with default
probe and sample limit. The FV13 binary (65b58c9) also represents FV14
because only tests and documentation changed. See build/fv15.h3ivMh/local.log
and local/ for the 34 runs. All passed with empty stderr. No NFS mount
was available. These timings include XZ decompression and do not predict
cold-cache, HDD or network performance.

All five seeded runs per rule agreed on every frame. Legacy reported
32,299,630 hits in 427,500,000 draws and confidence reported 29,746,396
in 394,000,000. All frames converged, including in the 24 unseeded trials.
All 24 are included below. Peak KiB is the median of three peak RSS
values. Throughput uses the median wall time.

| Rule | Workers | Build | Seconds by trial | Median s | Frames/s | Peak KiB | Median draws |
| --- | ---: | --- | --- | ---: | ---: | ---: | ---: |
| Legacy | 1 | FV10 | 249.54, 257.65, 249.11 | 249.54 | 2.01 | 490912 | 400360000 |
| Legacy | 1 | FV14 | 87.83, 88.40, 91.29 | 88.40 | 5.67 | 249644 | 399730000 |
| Legacy | 4 | FV10 | 158.64, 163.01, 167.73 | 163.01 | 3.07 | 272584 | 402820000 |
| Legacy | 4 | FV14 | 21.86, 23.33, 22.54 | 22.54 | 22.23 | 140380 | 392240000 |
| Confidence | 1 | FV10 | 260.01, 260.94, 263.33 | 260.94 | 1.92 | 490844 | 391930000 |
| Confidence | 1 | FV14 | 89.74, 89.03, 86.65 | 89.03 | 5.63 | 249544 | 392000000 |
| Confidence | 4 | FV10 | 167.70, 168.33, 166.83 | 167.70 | 2.99 | 272084 | 391860000 |
| Confidence | 4 | FV14 | 22.89, 22.80, 22.42 | 22.80 | 21.97 | 138680 | 391990000 |

Relative to FV10, throughput increased 2.82× and 2.93× at one worker
and 7.23× and 7.36× at four for legacy and confidence respectively.
Going from one to four workers improved throughput about 3.9× for
both rules, up from about 1.5× on FV10. The reader shares the pool.
One worker queues every snapshot before sampling. Multiple workers
can process frames during reading, and the number waiting affects RSS.

## FV16 shared help

Use a fresh Release build and the original combined reference from
[M10](#m10-final-validation). Run from the repository root.

```bash
python3 -B tests/check_archive.py "$build"
python3 -B tests/check_freevolume_cli.py "$build/src/FreeVolume"
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds \
  "$build/src/TraceHBondsLegacy" "$build/src/TraceHBonds"
```

Check both help flags, no arguments, `--unknown` and `--input` without
a value for each executable. Give each before/after pair the same argv[0]
and an empty working directory. Compare status, stdout and stderr separately,
normalizing only the compile timestamp. The FV16 captures under
build/fv16.0hGF2c/{before,after} used the FV13 binaries as the reference
because production sources were unchanged through 4dfd9b0.

All 15 cases returned 1 without starting workers or creating files.
Only FreeVolume stdout changed. Its two help flags produce identical
stdout with empty stderr. Invalid invocations retain diagnostics on
stderr. The CLI check verifies 76-column wrapping, long and short option
labels at eight spaces and descriptions at sixteen including continuation
lines. It requires a separate entry for `--analyze-pockets`.

## R07 periodic angles

To reproduce the original experiment, use the tests and sources at
`d3459aa` (before R14). At 1d63cb8, HBs in src/HydrogenBonds.cpp screens H–A distance with
Point::minimumImage but calls H.angle(A,D) with raw coordinates.
Translating just one atom by a box length can reverse the angle test.
For the experiment, reuse the H→A minimum-image displacement and take
the H→D minimum image independently. Evaluate Point::angle at the origin
with these two vectors. Link this instrumented HBs ahead of TraceCore
only for the trial. Both trajectory readers use this search via MyThread::run.

Seven controls passed in retained and temporary modes for both formulas.
The interior angle stayed 135°. Wrapping A, D or both recovered 135°
angles rejected by the raw calculation. A z crossing reversed a raw
180° to 0°. Exactly 90° and exactly 2.5 Å remained excluded.

### D4out-NPT331 results

Counts refer to occurrences within frames. Added and lost compare the
periodic trial to the original, preserving multiplicity.

| Stage | Raw | Periodic | Added | Lost |
| --- | ---: | ---: | ---: | ---: |
| Frame 0 candidates | 541 | 717 | 176 | 0 |
| Frame 0 retained | 496 | 649 | 164 | 11 |
| All candidates | 558,920 | 737,447 | 178,843 | 316 |
| All retained | 510,452 | 665,235 | 162,639 | 7,856 |

Of 718 distance-qualified pairs in frame zero, 60 passed both angle
tests with a change above 1e-6 degrees, reproducing R05. Across 1,000
frames those counts were 739,504 and 60,089. RemoveDuplicatesThread
prioritizes shorter bonds under acceptor and then hydrogen capacity
limits. New candidates can therefore displace existing bonds. Final
membership changed in every frame. The maximum count rose from 534 to 689.

LifetimeThread tracks H–A pairs selected in frame zero. The population
itself changed, so these differences cannot be attributed solely to
survival. Both columns start at 1. All 499 subsequent rows changed.

| Lag (frames) | Continuous raw | Continuous periodic | Intermittent raw | Intermittent periodic |
| --- | ---: | ---: | ---: | ---: |
| 1 | 0.93718 | 0.947048 | 0.93718 | 0.947048 |
| 10 | 0.700696 | 0.713905 | 0.897395 | 0.904938 |
| 100 | 0.314437 | 0.285272 | 0.860568 | 0.863553 |
| 499 | 0.0957392 | 0.0712524 | 0.782834 | 0.780963 |

Both formulas matched across one and four workers on all 1,007 data
files under check_arc.py. Sorted candidate diagnostics matched exactly.
Independent bond histories reproduced both 500-row lifetime tables.
The trial also passed the R05 distance checks and R02 ARC snapshot checks
at one and four workers.
See build/r07.gYXGkv/{raw,periodic}{1,4} and controls.log.

Recommend a separate dedicated TraceHBonds correction with legacy
compatibility and reader-specific tests. Only orthorhombic controls and
one full ARC trajectory were studied. This does not validate triclinic
cells, half-box ties, degenerate vectors or real LAMMPS trajectories.

### Reproduction

Use Bash, Python 3.10+ and a Release build with pthreads and compression
as in build/fv16.0hGF2c/release. Run from the repository root.

```bash
set -e
B=$(realpath build/fv16.0hGF2c/release)
D=$(mktemp -d "$PWD/build/r07.XXXXXX")
arc=$(realpath datafiles/KnownGoodResults/data/D4out-NPT331.arc.xz)
python3 -B tests/periodic_angles.py >"$D/periodic.cpp"
compile_r07() {
  c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$B" "$@" \
    "$B/src/libTraceCore.a" -pthread -lboost_iostreams -lbz2 -llzma -lz
}
compile_r07 -o "$D/periodic" "$D/periodic.cpp" "$B/src/CMakeFiles/TraceHBonds.dir/main.cpp.o"
for mode in raw periodic; do
  bin=$B/src/TraceHBonds
  extra=()
  if [[ $mode == periodic ]]; then
    bin=$D/periodic
    extra=("$D/periodic.cpp")
  fi
  compile_r07 -o "$D/control-$mode" tests/angle_controls.cpp "${extra[@]}"
  "$D/control-$mode" "$mode"
  for n in 1 4; do
    mkdir "$D/$mode$n"
    (cd "$D/$mode$n"
     SLURM_CPUS_PER_TASK=$n "$bin" --verbose -i "$arc" -p HBonds -s .dat \
       -r 2.5 -a 90 -H h1o -A o2h -A o1= --all >stdout.log 2>stderr.log)
  done
  python3 -B tests/check_arc.py "$D/${mode}1" "$D/${mode}4"
done
for n in 1 4; do LC_ALL=C sort "$D/periodic$n/stderr.log" >"$D/ordered$n"; done
cmp "$D/ordered1" "$D/ordered4"
python3 -B tests/check_periodic_angles.py "$D/raw1" "$D/periodic1"
```

## R14 periodic hydrogen-bond angles

RunCommandLine sets Flags::PERIODIC_ANGLES only for TraceHBonds. Both
PositionsCAR and ReadLAMMPSPositions copy flags into each frame job.
MyThread::run passes the choice to HBs. The dedicated calculation uses
the same H→A minimum image as the distance cutoff and wraps H→D from
the same origin. The combined executable still calls H.angle(A,D).
Thresholds, Point arithmetic and worker scheduling are unchanged.
The [R07 limits](#r07-periodic-angles) on cell geometry still apply.

Use a fresh Release build and separate run directories. For the Linux
CLI comparison, use the original combined reference for legacy and an
uninstrumented R07 trial for dedicated output. The following Bash commands
use the retained pre-R14 build and the R07 source to build that trial.

```bash
set -e
B=$(realpath build/r14-work/release)
R=$(mktemp -d "$PWD/build/r14-check.XXXXXX")
old=build/fv16.0hGF2c/release
git show d3459aa:src/HydrogenBonds.cpp |
  sed 's/double angle = H.angle(A,D);/double angle = Point().angle(r, H.minimumImage(D, cell));/' >"$R/ref.cpp"
c++ -O3 -march=native -flto=auto -DPTHREADS -I"$old" -Isrc "$R/ref.cpp" \
  "$old/src/CMakeFiles/TraceHBonds.dir/main.cpp.o" "$old/src/libTraceCore.a" \
  -pthread -lboost_iostreams -lbz2 -llzma -lz -o "$R/reference"
python3 -B tests/compare_cli.py build/baseline/src/TraceHBonds \
  "$B/src/TraceHBondsLegacy" "$B/src/TraceHBonds" "$R/reference"
python3 -B tests/check_lammps_ids.py "$B" "$R/ids"
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$B" tests/angle_controls.cpp \
  "$B/src/libTraceCore.a" -pthread -lboost_iostreams -lbz2 -llzma -lz -o "$R/controls"
"$R/controls" raw
"$R/controls" periodic
```

For the complete D4out trajectory use the one-worker R07 references.
Run the following in the same shell.

```bash
D=$(realpath build/r07.gYXGkv)
arc=$(realpath datafiles/KnownGoodResults/data/D4out-NPT331.arc.xz)
for mode in periodic raw; do
  bin=TraceHBondsLegacy
  args=()
  if [[ $mode == periodic ]]; then bin=TraceHBonds; args=(--periodic); fi
  for n in 1 4; do
    out=$R/$mode$n
    mkdir "$out"
    (cd "$out"
     SLURM_CPUS_PER_TASK=$n "$B/src/$bin" --verbose -i "$arc" -p HBonds -s .dat \
       -r 2.5 -a 90 -H h1o -A o2h -A o1= --all >stdout.log 2>stderr.log)
    python3 -B tests/check_arc.py "$D/${mode}1" "$out"
    python3 -B tests/check_lifetimes.py "${args[@]}" "$out"
  done
done
```

Build and outputs are under build/r14-work. Existing compiler warnings
remain in build.log. The archive, CLI (including 11 dedicated output
comparisons), FreeVolume help and radii checks passed. All seven angle
controls passed with both policies and storage modes. Minimum-image
distances and the one/four-worker ARC and LAMMPS snapshot checks passed.
The retained LAMMPS CLI test uses an interior bond and a scaled-coordinate
boundary crossing. Only TraceHBonds reported the second bond at 180°.
Temporary LAMMPS indexing remains a separate R08 investigation.

Each of the four full ARC runs matched all 1,007 files under check_arc.py.
TraceHBonds matched 665,235 retained bonds and TraceHBondsLegacy matched
510,452. Independent histories reproduced all 500 lifetime rows in each run.

## R08 temporary LAMMPS indexing

At a0c17b7, doArcFile in src/TraceHBonds.cpp selects SaveMemory when
no size histogram, neighbor histogram or free volume is requested.
In src/ReadLAMMPS.cpp, ReadLAMMPSPositions then sets snapshotIndex to
the external atom ID. ReadLAMMPSFrameCoordinates appends rows in dump
order under FrameStorage::DumpOrder, bypassing LammpsAtomIndex.
HBs in src/HydrogenBonds.cpp uses vector::at(snapshotIndex) for H, A
and D. This only works when each accessed ID equals its zero-based row
position in every frame. Both hydrogen-bond executables are affected.

### Reproduce the audit

Run the [R04 snapshot procedure](#r04-lammps-frame-snapshots) to build
check-lammps with the extended tests/lammps_snapshot.cpp. For the retained
R14 Release build the following commands use a separate test directory.

```bash
B=build/r14-work/release
R=$(mktemp -d build/r08.XXXXXX)
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$B" \
  tests/lammps_snapshot.cpp "$B/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lbz2 -llzma -lz -o "$R/check-lammps"
for n in 1 4; do
  SLURM_CPUS_PER_TASK=$n timeout 15 "$R/check-lammps" tests/lammps_snapshot.dump || exit 1
done
(ulimit -c 0
 python3 -B tests/audit_lammps_indexing.py "$B" "$R/check-lammps" "$R/runs")
```

The audit expects correct assignments and exits 1 on the affected build.
For the original probe and audit use the tests at f0c387e.
The probe inspects two queued frames before starting workers, recording
frame, ID, slot and resolved x (or invalid). All y and z are zero.
Topology order is reversed. Each CLI runs separately with one and four
workers, comparing bond identities, lengths and angles for
`--list --lengths --angles` with and without `--sizehist`.
Only frame zero should have a bond, with length 2 and angle 180°.
Zero-based IDs are synthetic controls.

| Dump case | Temporary result in both tools at both worker counts |
| --- | --- |
| Zero-based, ordered | Correct |
| Zero-based, H and A rows exchanged | Missed the bond |
| IDs 1–4, ordered, unselected fourth atom | Reported length 1 in both frames |
| IDs 1–4, H and A rows exchanged | Missed the bond |
| IDs 1–3, ordered, acceptor last | Aborted accessing slot 3 of 3 |
| IDs 11, 29, 51, shuffled | Aborted accessing slot 29 of 3 |

All 24 retained runs were correct. Of 24 temporary runs, 12 silently
returned incorrect results and eight aborted with std::out_of_range
(SIGABRT). Five of six temporary coordinate maps failed. All retained
maps passed. The audit reported 25 failures across 36 comparisons.
See build/r08-audit/final.log and final/ for per-run evidence.

### Proposed correction

Reuse FrameStorage::TopologyOrder for temporary hydrogen-bond jobs.
Assign topology slots once, resize each private snapshot and resolve
each ID through the existing lookup. Preserve empty history and skip
donor–acceptor distance in temporary mode. Remove the unused dump-order
path after checking callers. Exercise unknown, duplicate and missing IDs,
truncation, and failure after a valid frame before adopting the change.
Keep CLI error status handling separate for R13.

A scratch copy of ReadLAMMPS.cpp linked ahead of the R14 archive used
direct snapshots for SaveMemory as well as dedicated FreeVolume. All 36
comparisons and both R04 worker counts passed. No production code changed.
See build/r08-audit/trial.cpp, retry.sh and trial-final.log. The initial
scratch compile used -Isrc and shadowed the system lzma.h. Switching to
-iquote src resolved it. Both trial.log and retry.log are retained.

## R15 LAMMPS snapshot indexing

ReadLAMMPSPositions assigns snapshotIndex in topology order before it
queues any work. Temporary hydrogen-bond jobs now use the same direct
snapshot allocation as dedicated FreeVolume. ReadLAMMPSFrameCoordinates
resolves every external ID through LammpsAtomIndex and fills each slot
once. Retained jobs still copy history. The dump-order path was removed.
This fixes both hydrogen-bond tools without changing their angle policies,
coordinate history requirements or frame scheduling.

Use a fresh Release build and a new output directory. Run from the root.

```bash
set -e
R=$(mktemp -d "$PWD/build/r15.XXXXXX")
B=$R/release
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" -j4
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$B" \
  tests/lammps_snapshot.cpp "$B/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lbz2 -llzma -lz -o "$R/lammps_snapshot"
for n in 1 4; do
  SLURM_CPUS_PER_TASK=$n timeout 15 "$R/lammps_snapshot" tests/lammps_snapshot.dump
done
(ulimit -c 0
 python3 -B tests/audit_lammps_indexing.py "$B" "$R/lammps_snapshot" "$R/audit")
python3 -B tests/check_lammps_ids.py "$B" "$R/ids"
```

All 36 [R08 comparisons](#r08-temporary-lammps-indexing) passed.
The snapshot test checks shifted and scaled coordinates, empty temporary
history and omission of the stored donor–acceptor distance. The audit also
rejects unknown IDs, duplicate IDs, a short declared count and a truncated
row in the first or second frame. A queue marker verifies that only complete
jobs precede it and the probe checks the cell metadata after rejection.
All 32 malformed CLI runs diagnosed the problem without writing partial
bond files. The audit allows exit 0 or 1 for these diagnostics pending R13.

For BigTest use the two-frame command above with each executable and one
and four workers. Compare retained `--all` and temporary
`--list --angles --lengths --lifetime` to that executable's one-worker
R14 retained reference. Compare bond IDs, lengths and angles as tuples
with multiplicity. Use tests/check_arc.py contents() for remaining files.
All nine retained and four temporary tables matched per run. TraceHBonds
found 4,793 bonds and TraceHBondsLegacy found 4,539.

Local evidence is under build/r15-work. See audit.log, big.log and
checks.log. Both snapshot tests, archive linkage, R14 CLI comparisons,
LAMMPS ID checks, FreeVolume CLI and radius mapping checks passed.
Existing compiler warnings remain in build.log.
The [long memory check](#fv12-direct-snapshots) against R14 matched
all 501 seeded PIB frames at one and four workers (pib.log). Every frame
hit the 10,000-sample cap. This checks reproducibility only.

## R13 reader status

This audit describes 0f3e7af. It does not change executable behavior.
Use a Linux Release build and run from the repository root. The audit
intentionally exercises crashes and stalls in isolated child processes.
Its own completion means the observations were recorded. Inspect the
exit column in results.tsv for each child.

```bash
B=build/r15-work/release
R=$(mktemp -d build/r13.XXXXXX)
python3 -B tests/check_lammps_ids.py "$B" "$R/ids"
(ulimit -c 0
 python3 -B tests/audit_reader_status.py "$B" "$R/ids" "$R/release")
```

The script uses the [FV11 unknown ID fixture](#fv11-lammps-atom-lookup)
and a decompressed copy of D4out-NPT331-singleframe. It runs both
hydrogen-bond tools with `--list` and dedicated FreeVolume with a 10,000
sample cap. It records list rows or FFV reports, diagnostics and status
at one and four workers. Each child has a three-second timeout. A dash
in the output column means no list was written. Full logs are beside the
outputs in separate directories. FreeVolume hit counts are stochastic.

### Observations

All 18 valid controls returned 0. Of 68 invalid runs, 44 returned 0,
eight returned 1, 12 timed out and four received SIGABRT. Results agreed
across worker counts. Both hydrogen-bond tools had the same exit behavior.
The table describes the observed CLI status and output.

| Input | Hydrogen-bond tools | FreeVolume |
| --- | --- | --- |
| Normal EOF | 0, one LAMMPS bond or 649 ARC bonds (496 legacy) | 0, two reports |
| Valid trajectory with distance cutoff 0 | 0, no list | Inapplicable |
| Missing topology or trajectory | 0, no list | 1 for either missing LAMMPS file |
| Unknown LAMMPS ID in first or second frame | 0, no list | 1, zero or one earlier report |
| Invalid LAMMPS timestep in first or second frame | 0, no list or first frame only | 0, zero or one earlier report |
| Invalid ARC box in first or second frame | 0, no list or first frame only | Inapplicable |
| Invalid ARC coordinate after box, first or second frame | Timeout, no list | Inapplicable |
| ARC EOF immediately after box | Timeout without a parse diagnostic | Inapplicable |
| ARC double end after one atom | SIGABRT from vector::at | Inapplicable |

Missing files produced an opening error on stdout. Unknown IDs, bad
timesteps, bad boxes and invalid coordinates produced stderr diagnostics.
The eight lists from later timestep or box failures were byte-identical
to their normal controls. The second valid LAMMPS frame has no bonds.
Eight additional runs using the .car extension for normal and later bad
box cases matched the corresponding ARC statuses, lists and stderr.

Local evidence is in build/r13-work. A scratch build used trace.py and
trace.sh to link diagnostic copies of src/TraceHBonds.cpp and
src/CommandLine.cpp before the R15 archive. The copies logged each
collectFrames pop (job type, frame index or reader count, readerOK),
the final processed and expected counts and the doArcFile return value.
compare.py checked release/results.tsv against traced/results.tsv.
All 86 statuses and output counts agreed, and matching lists were
byte-identical. The extra runs were excluded from the 86-case totals.

### Where errors are lost

- In src/CommandLine.cpp, RunCommandLine returns parse and validation
  failures directly. Commit 4b30542 introduced propagation of doArcFile
  status only for dedicated FreeVolume when requiring atom radii. Both
  other modes still return EXIT_SUCCESS after the call. The three main
  functions forward RunCommandLine unchanged.
- In src/TraceHBonds.cpp, prepareTopology failure returns 1 from
  doArcFile before dispatch. Otherwise collectFrames handles reader and
  frame completions in either order. It drains the reported job count
  and returns readerOK. A failed reader suppresses hydrogen-bond
  postprocessing. FreeVolume workers can already have printed earlier
  reports. doArcFile returns 1 for reader failure **and** for a valid
  empty hydrogen-bond result. Simply forwarding this status would break
  successful zero-bond analyses.
- In src/ReadLAMMPS.cpp, ReadLAMMPSFrame returns false for EOF and parse
  errors. ReadLAMMPSPositions recognizes errors after the box increments
  the count, rolls back cell metadata and returns false. MyThread::run
  in src/WorkerThreads.cpp forwards that status. For an unknown ID in
  frame two, one job drained and the coordinator returned 1. A bad
  timestep before the box leaves the count unchanged and is treated as
  EOF. The prior frame drains with readerOK true.
- In src/ReadCarMdf.cpp, PositionsCAR treats ReadCar failure as EOF.
  MyThread::run ignores even the file-open failure return, leaving
  readerOK true. ReadCar increments Cell->frames at the box header.
  A subsequent coordinate failure or premature EOF leaves one more
  reported frame than queued jobs. Traces showed zero of one or one of
  two completions before timeout. Two end markers can also publish a
  short snapshot without validating the atom count. HBs in
  src/HydrogenBonds.cpp then requested position 582 in a one-point vector.

### Proposed reader contract

1. Fix CAR/ARC publication first. Validate box and atom count before
   queuing, guard retained writes, and count only published jobs.
   Preserve asynchronous processing and drain every published frame on
   error. Require bounded completion and no partial bond tables.
2. Give both frame readers distinct complete-frame, clean-EOF and error
   results. Accept EOF only between complete frames. Treat missing inputs,
   empty trajectories and malformed or truncated frames as failures.
   Forward both reader statuses. Send file, frame and reason to stderr.
   Identify previously streamed FreeVolume results as partial on failure.
3. Return 0 for valid processing including zero bonds and 1 for input
   failure in dedicated tools. Keep the current no-list behavior for
   zero bonds. Reserve the no-bonds message for successful hydrogen-bond
   runs. Decide separately whether to change TraceHBondsLegacy exit codes.
   The shared queue and validation fixes should protect both tools.

For each step turn the relevant observations into assertions at one and
four workers. Check status, stream, exact published/completed frame IDs,
no timeout or signal, and absence of partial bond files. Compare successful
lists with the corresponding R14 angle policy. Extend coverage to retained
mode, malformed headers before and after a good frame, empty inputs,
excess coordinates and compressed truncation. Keep the R15 invalid-ID
and frame rollback tests. Update the old early-return expectations in
tests/compare_cli.py only for explicitly approved behavior changes.

## R16 CAR/ARC frame validation

ReadCar now parses a private snapshot. PositionsCAR appends cell metadata
and retained coordinates only after a complete frame. Require one box with
finite positive lengths and angles between 0 and 180 degrees (exclusive),
finite coordinates in MDF order, exactly the MDF atom count and two final
end markers. These checks do not add support for nonorthogonal geometry.
MyThread::run forwards reader failure to collectFrames, which drains the
published count. Both hydrogen-bond tools skip postprocessing on failure.
They can still return zero. Empty input and truncation before the first
box or in compressed data need separate coverage.

From the repository root with a fresh Release build in B and a new work
directory R, run the following checks.

```bash
(ulimit -c 0
 python3 -B tests/check_arc_frames.py "$B" "$R/invalid")
c++ -O3 -march=native -flto=auto -DPTHREADS -Isrc -I"$B" \
  tests/arc_snapshot.cpp "$B/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lbz2 -llzma -lz -o "$R/arc_snapshot"
for n in 1 4; do
  SLURM_CPUS_PER_TASK=$n timeout 15 "$R/arc_snapshot" \
    tests/arc_snapshot.arc "$R/invalid/third.arc" || exit 1
done
```

All 160 CLI checks passed. Ten malformed inputs were tested as the first
CAR frame and after a valid ARC frame, with both tools, memory modes and
worker counts. Each case required a diagnostic naming the file and frame,
completion within ten seconds, the existing exit status and no output
tables. The snapshot test also rejected a short third frame while retaining
the two valid cells, histories when requested, frame IDs and bond results.

The [R13 audit](#r13-reader-status) completed all 86 cases on Release and
diagnostic builds without a timeout or signal. The traces showed zero
completed jobs for first-frame failures and exactly frame zero for later
ARC failures. No malformed ARC run wrote a list. All 32 invalid ARC runs
still exited zero. LAMMPS statuses and output counts matched R13.

The 1,000-frame D4out --all comparisons at one and four workers matched
the R14 one-worker references (periodic1 and raw1) across all 1,007 files
per run using tests/check_arc.py. TraceHBonds matched 665,235 bonds and
TraceHBondsLegacy matched 510,452. Each passed all 500 independently
recomputed lifetime rows with tests/check_lifetimes.py (use --periodic
for TraceHBonds). Archive, CLI, LAMMPS snapshot, ID and radius checks
passed. See build/r16-work for audit/results.tsv, traced/results.tsv,
periodic.log, raw.log and checks.log. Existing build warnings remain.

## R17 reader errors

ReadLAMMPSFrame now distinguishes a complete frame, EOF between frames
and failure. ReadLAMMPSPositions appends history from the validated
topology-ordered snapshot when needed. Reject malformed or missing
headers, invalid bounds, count mismatches, unknown or repeated IDs and
incomplete coordinates before committing a frame. Keep extra atom columns
after the supported coordinate fields. The supported dump format requires
the four headers in order. Arbitrary extra header sections are not parsed.

Both readers reject empty trajectories. ReadCar also checks for an
unfinished frame header at EOF. completeInputStream checks stream
state and requires the XZ filter to reach LZMA_STREAM_END. An incomplete
compressed trailer can be detected after complete frames have run.
doArcFile warns about partial free-volume results after the queue drains.
The CLI dispatch policy is unchanged. The no-bonds message can still
be misleading.

The diagnostics follow-up counts one-based lines in decompressed input,
including comments and blank lines. Trajectory messages append the file
line after the original reason. EOF and decoder failures identify the next
line the reader tried to read. Open failures have no line. The LAMMPS
reader retains source rows during setup for deferred atom, mass and bond
reference errors. Invalid MDF rows now stop setup. These checks do not
validate every topology field or check every declared count.

Use a fresh Linux Release build in B, a new output directory R and the
[R15 procedure](#r15-lammps-snapshot-indexing) to build lammps_snapshot
and generate the ids fixture. Disable core dumps for malformed inputs.

```bash
ulimit -c 0
python3 -B tests/check_reader_errors.py "$B" "$R/ids" "$R/errors-all"
python3 -B tests/check_reader_locations.py "$B" "$R/ids" "$R/locations"
python3 -B tests/audit_reader_status.py "$B" "$R/ids" "$R/audit"
python3 -B tests/audit_lammps_indexing.py "$B" "$R/lammps_snapshot" "$R/index"
```

All 18 location checks passed on Release, including later frames, missing
rows, CRLF, a missing file, truncated XZ topology inputs, references checked
after parsing and a malformed radius mapping.

The 160 trajectory checks passed at one and four workers. They cover empty
inputs, malformed first and later headers, final rows without a newline,
valid and truncated gzip, bzip2 and XZ dumps, and an incomplete XZ ARC.
The indexing audit passed 36 valid comparisons, 16 queue probes and 64
malformed CLI checks across temporary and retained modes. The [R16
checks](#r16-cararc-frame-validation), both snapshot tests, archive, CLI,
ID, atom radius and probe sampling regressions passed.

All 86 R13 cases agreed on Release and diagnostic builds. All 18 controls
succeeded. All 68 invalid cases reached the coordinator as failures with
no partial bond lists, stalls or aborts. All 12 invalid FreeVolume runs
exited 1, including four bad timesteps previously treated as EOF. All 56
invalid hydrogen-bond runs still exited 0. The traces showed exactly one
job drained for a bad second frame and none for a bad first frame.

TraceHBonds matched the R14 one-worker D4out reference at one and four
workers across all 1,007 files (665,235 bonds). All 500 lifetime rows
also matched independent recomputation in each run. See periodic.log.
BigTest matched the R14 retained references at both worker counts and in
both memory modes (4,793 TraceHBonds and 4,539 legacy bonds). Seeded PIB
matched R15 for all 501 frames at both worker counts with a 10,000-sample
cap. These capped results check reproducibility only.

An initial XZ filter edit crashed twice on repeated reads after truncated
input. Resetting both output indices and stopping on decoder error fixed
the issue. All three controls and nine truncation retries passed. Local
evidence and earlier failures are under build/r17-work, including retry,
audit/results.tsv, traced/results.tsv, checks.log, big.log and pib1/pib4.
Existing compiler warnings remain.

## R18 reader exit status

RunCommandLine now forwards doArcFile status for both dedicated tools.
TraceHBondsLegacy still returns success after the coordinator call.
A successful hydrogen-bond calculation with no bonds prints the no-bonds
message once on stdout, writes no list and returns 0. A failed reader
suppresses postprocessing and the message. Only LAMMPS can dispatch
free-volume jobs, even when legacy CAR/ARC options include --freevolume.

Use the [R17 procedure](#r17-reader-errors) with fresh directories.
The reader audit now asserts the exit code, diagnostic stream, report
count and list behavior for each case. Repeat the [R16 checks](#r16-cararc-frame-validation)
and [CLI comparisons](#m10-final-validation). For a build instrumented as
in [R13](#r13-reader-status), append --trace to the audit command. This
checks the reader count, each completed frame ID independent of order,
the drain counters and coordinator result. Do not pass --trace to a
regular build.

All 86 cases passed on Release and diagnostic builds at one and four
workers. All 18 controls exited 0. The 28 invalid TraceHBonds and 12
invalid FreeVolume cases exited 1. The 28 invalid legacy cases retained
exit 0. Neither hydrogen-bond tool wrote partial lists. All eight normal
lists matched R17 after sorting rows with duplicates preserved. Both
builds agreed on statuses and counts. The 18 location tests, 160 R17
reader cases, 160 malformed CAR/ARC cases, indexing audit, snapshots,
archive and CLI checks passed.
BigTest and radius and sampling checks passed during development.

Local logs are in build/r18-work. An early location check preceded its
fixture and a relink interrupted the first ARC suite. The first CLI
comparison exposed a legacy mixed ARC message change. After correcting
dispatch detection, the CLI comparison and both mixed later-error checks
passed. See final for reruns, including audit and traced results.tsv.

## M11 final regression and checkpoint

### Candidate and scope

On 24 December 2026 the clean local master was
`6956135f502d2e8e1af63e7e281d64c54fabc032`. GitHub master was
`7362d68e4068972a9e10e4f300fd373b331750cf` by HTTPS ls-remote,
matching origin/master. The 83 unpublished commits changed 85 paths
(+11,066/−1,342). Review covered the history, path and size changes,
build definitions and selected dispatch, worker and calculation changes.
The first nine commits include the original CPU, compiler, FreeVolume
and Blender work through pre-split-baseline (2fb1d1a). No unexpected
artifacts surfaced. The cumulative whitespace check reports a tab at
src/freeVolume.cpp:899 from 9a7aedc. The check from 2fb1d1a passed.
Only the roadmap and handoff changed since R18 (7e6cd20).

The approved signed annotated local tag `post-roadmap-baseline` has
object ID `f111c4aa6c73ae0f3782402c55b3af9c18856481`.
`git verify-tag post-roadmap-baseline` returned 0 with a good signature
and a warning about unknown signer trust. The tag directly targets the
tested commit above. Check with `git rev-parse 'post-roadmap-baseline^{commit}'`.

Local evidence is under `build/m11-work`. See revisions, history, stat,
hashes.log, config.log and build.log. The M01 binary and all ten input
checksums passed. The Release build used GCC 16.2.1, the default dialect,
native optimization, O3, automatic LTO and pthreads. Existing CMake
policy, sizehistPrint guard and ignored remove_if warnings remain.

### Regression procedure and results

Use a new directory for each repeat. Follow [M10](#m10-final-validation)
with the [R14](#r14-periodic-hydrogen-bond-angles) fourth argument to
compare_cli.py and the [R18](#r18-reader-exit-status) exit expectations.
Set SLURM_CPUS_PER_TASK to 1 and 4 for trajectory runs.

```bash
ulimit -c 0
R=$(mktemp -d "$PWD/build/m11-repeat.XXXXXX")
B=$R/release
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" --parallel 4
python3 -B tests/check_archive.py "$B"
python3 -B tests/check_lammps_ids.py "$B" "$R/ids"
python3 -B tests/audit_reader_status.py "$B" "$R/ids" "$R/audit"
python3 -B tests/check_probe_radius.py "$B" "$R/probes"
```

- checks.log covers all 28 archive members, linkage and shared state
  for three binaries, 33 legacy cases, dedicated help, option rejection
  and 11 output comparisons, FreeVolume help, mapping and snapshot tests.
  The CLI references were M01 and the periodic trial built from d3459aa.
- audit/results.tsv matched the first six columns of the R18 Release
  matrix across 86 cases. All eight normal lists matched after sorting
  with duplicates preserved. All 18 controls succeeded. The 40 invalid
  dedicated cases exited 1 and the 28 invalid legacy cases exited 0.
  See readers.log and invalid.log for location checks, 160 reader cases,
  160 malformed CAR/ARC cases and the LAMMPS indexing audit. The bad
  third ARC frame reported file line 18 at both worker counts.
- Repeat the R14 D4out commands with --all. Both worker counts matched
  all 1,007 files against the one-worker R14 references (a0c17b7).
  The one-worker results also matched R07 directly. TraceHBonds had
  665,235 periodic bonds and TraceHBondsLegacy had 510,452 raw bonds.
  All 500 lifetime rows matched independent recomputation in every run.
  See periodic.log, raw.log, r07.log and unit.log for geometry, angle,
  lifetime and grouping checks, including the 128 KiB stack run.
- For [R15 BigTest](#r15-lammps-snapshot-indexing), compare --all and
  --list --lengths --angles --lifetime to each executable's retained
  R14 one-worker output. All nine retained and four temporary tables
  matched on the documented two-frame XZ fixture, including lifetimes.
  The joint identity, length and angle comparison preserved multiplicity
  (4,793 dedicated and 4,539 legacy). See big.py and big.log.
- The [FV03 replay](#fv03-deterministic-freevolume-replay) passed 18
  fixtures. Periodic volume bounds and cell and integration stopping
  tests passed (replay.log and stopping.log). The first probe invocation
  passed the executable where the script expects a build directory and
  failed before launching FreeVolume (probes.log). The corrected run
  passed at both worker counts, including radius limits, both rules,
  bounded sampling, cell-only output and opt-in pocket JSON
  (probes-retry.log and probes-retry/).
- For full PIB, use the [FV15](#fv15-full-trajectory) seed-2 shim from
  the probe test and the seeded run function in tests/profile_trajectory.py.
  Compare by frame ID to the saved one-worker FV09 (a15e7d5) outputs in
  build/fv15.h3ivMh/local. Every hit count, sample count, printed FFV
  and status matched for all 501 frames with both worker counts. Legacy
  had 32,299,630 hits in 427,500,000 draws and confidence had 29,746,396
  in 394,000,000. All converged with empty stderr and no pocket files.
  See pib.py, legacy.log and confidence.log.

### Timing and exclusions

Run ordinary Release processes sequentially without LD_PRELOAD. Use
the two-frame BigTest command above with TraceHBonds --all. For
FreeVolume use the FV15 arguments with dump-000000-2timesteps.lammpstrj.gz,
examples/PIB.radii, default probe and sample limit, and no pockets.
Time launch through exit with Python perf_counter, checking output
afterward. Run one warm-up per combination, then three measured rounds
in table order (one worker first), reversing the order in round two.

| Two-frame workload | 1 worker, median s (range) | 4 workers, median s (range) |
| --- | ---: | ---: |
| TraceHBonds | 1.4202 (1.3903–1.4295) | 0.8988 (0.8587–0.9065) |
| FreeVolume legacy | 0.4801 (0.4165–0.5040) | 0.2678 (0.1522–0.3406) |
| FreeVolume confidence | 0.3806 (0.3768–0.3808) | 0.2302 (0.2298–0.2466) |

All 18 measured runs passed (wall.py and wall.log). Hydrogen-bond
tables matched R14 and both PIB frames converged in every run. These
local checks include startup and I/O. Independent draws change the work.
No long-trajectory scaling, network storage or diagnostic build timings
were attempted. The R18 diagnostic matrix was not repeated.

Excluded all correctness runs, warm-ups and two preliminary series.
In timing.log the first PIB warm-up exited 1 on line 9 of
dump-2timesteps.lammpstrj.xz. Its id mass type columns lack the required
id mol prefix. The documented gzip fixture passed all runs in retry.log,
but the subprocess timeout introduced coarse polling intervals. The
final series used blocking waits. All attempts remain under build/m11-work.

## M12 API documentation

Use a fresh Linux build and Python 3.10 or newer. The optional CMake
target requires Doxygen. Install Graphviz for graphs and use matching
latex and dvips executables plus Ghostscript for formula images. Inspect
the log even when the target succeeds.

```bash
B=$(mktemp -d "$PWD/build/m12-repeat.XXXXXX")
doxygen --version
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" --target docs >"$B/docs.log" 2>&1
grep -E 'warning:|error:' "$B/docs.log" || true
python3 -B tests/check_docs.py "$B"
make -C "$B/docs/latex" LATEX_CMD="pdflatex -interaction=nonstopmode -halt-on-error"
```

Open docs/html/index.html and docs/latex/refman.pdf under B. Follow
the entry points to RunCommandLine, compare the argument and exit rules
with CommandLine.cpp and check AtomRadii and FreeVolumeOptions against
freeVolume.cpp. Check the snapshot handoff, degree units, both stopping
rules and the limits on pocket precision. The script checks local HTML
links, images, anchors, selected API pages and LaTeX label references.
External sites and visual layout require separate review.

### Results

Doxygen 1.16.1 on M11 (9de18ff) emitted 103 warnings, including 13
obsolete settings. The HTML-only main page embedded an old README with
a local stylesheet. CommandLine.h had no API page, Point::angle described
radians and the stopping helper was missing from the main overview.
The new check rejected this baseline. The original docs build also
reported a dvips error despite returning success. System dvips could
not find l3backend-dvips.pro from TeX Live 2026. Putting the directory
of the active latex executable first on PATH for generation restored
the formula images. No system configuration changed.

The final CMake docs build emitted zero Doxygen warnings or errors.
All 165 HTML pages passed the local checks, including graph links and
20 formula images. All 452 distinct LaTeX reference targets resolved.
The 253-page PDF built with no undefined references or overfull boxes.
TeX still reports underfull boxes and six repeated Doxygen section labels
(doc-constructors, doc-enum-members, doc-func-members, doc-typedef-members,
doc-var-members and doc-variable-members). Checked the rendered manual's
extracted text and generated API entries. Individual page layouts were
not reviewed throughout the PDF.

Local evidence is under build/m12-work. See base.log, base-check.log,
validated.log, validated-check.log, validated-pdf.log and
validated/docs/latex/refman.log. Intermediate review, check, try1 and
final builds retain the earlier comment, formula, missing link and
layout findings. The validated build is the last run.

Clang raw tokens excluding comments and whitespace matched M11 across
all 41 edited C++ files (validated-tokens.log). The first local comparison
script expected an older token dump format. After adjusting for the
installed Clang output, both the initial 39 files and final 41 matched.
The Release build, archive and shared-state tests, CLI comparisons,
one- and four-worker snapshots, ID, mapping, probe and sampling checks
passed (regression/build.log and regression/checks.log). Existing guard
and ignored return warnings remain. No full trajectory or timing reruns
were needed for these documentation changes.

### PeriodicGrid manual compatibility

Run the M12 commands in separate fresh build directories with Doxygen
1.9.8 (Ubuntu 24.04 CI) and 1.16.1. To select a local executable, add
`-DDOXYGEN_EXECUTABLE=/absolute/path/to/doxygen` when configuring CMake.
Confirm the chosen version in the log. Keep the local link checks enabled.

On `5fe0447`, Doxygen 1.9.8 generated a link to `#nested-classes` on
`classperiodic_1_1PeriodicGrid.html` without a corresponding section.
The private `Axis` definition alone triggered the link in a minimal
header test. Excluding the symbol by name still produced the link.
Wrapping just its definition in `@cond` and `@endcond` prevents the
dangling link. The checker requires both `visitBins` and `visitUntil`
in HTML and LaTeX so the workaround cannot silently hide the grid API.

The original page failed the updated checker. Removing one visitor
name per format in a disposable copy also failed as expected. The
corrected manuals passed with 217 HTML pages and 535 LaTeX targets
on 1.9.8 and 218 pages and 530 targets on 1.16.1. The preprocessed
header was byte-identical before and after the comment change.
The fresh Release build and `bash tests/ci.sh "$B"` passed.

A fresh Ubuntu 24.04 container with the workflow packages passed the
manual step using stock Doxygen 1.9.8 and TeX Live 2023, including the
275-page PDF. See `build/work/m28-doxygen/` for `ubuntu.log`, the original
failure in `before-check.log`, both local builds and the negative checks.

With TeX Live 2026, use Doxygen 1.16.1 (277-page PDF). Mixing Doxygen
1.9.8 with that TeX installation failed at the first parameter table.
The generated preamble requests the 2016 `array` package, while
`colortbl` 1.0l uses an unavailable `\insert@pcolumn`. Changing the
LaTeX release date or preloading the current `array` failed. Selecting
only Ubuntu's `colortbl` 1.0f via a temporary `TEXINPUTS` directory
produced a 275-page PDF without changing any installed packages.

## M13 version and release preparation

The tested candidate is `74ed28ba807115e1449aba7a4001a5debb7e3f0f`.
The approved local GPG-signed annotated tag `v3.0.0` has object ID
`74e9e06966c3b83cca59692685072c24d05dde77`. `git verify-tag v3.0.0`
returned 0 with a good signature and unknown signer trust.
`git rev-parse 'refs/tags/v3.0.0^{commit}'` matched the tested commit.

Use the [M11 procedure](#m11-final-regression-and-checkpoint) in a fresh
Release directory B, then follow [M12](#m12-api-documentation) for the
manuals. From the repository root, check the expected version explicitly.

```bash
python3 -B tests/check_version.py "$B" 3.0.0
python3 -B tests/check_freevolume_cli.py "$B/src/FreeVolume"
python3 -B tests/check_docs.py "$B"
```

All three executables returned 0 for standalone `--version`, printed the
correct name and 3.0.0 on stdout and produced no files or diagnostics.
Both help forms retained their streams and exit 1. The abbreviated `--v`
still matched `--verbose`. The version test rejected the M11 build and
the updated manual check rejected the unversioned M12 configuration.

### Release evidence

Logs are under `build/m13-work`. The Linux GCC 16.2.1 Release build passed.
After moving a header comment and signing the candidate, an incremental
rebuild reproduced all three tested executables byte for byte (tested.sha256
and match.log). Existing CMake policy, header guard and ignored return
warnings remain. Windows and serial builds were not tested.

- checks.log and final.log cover the M01 checksums, 28 archive members,
  shared state, legacy CLI comparisons, dedicated modes, radii and sparse
  IDs. compare_cli.py allows the version banner and one new help entry
  when comparing legacy help with 2.2.
- readers.log and audit/results.tsv matched R18 on all 86 cases and
  eight sorted normal lists. Reader errors and locations passed. See
  unit.log for the 160 malformed CAR/ARC cases, snapshot and lifetime
  tests, geometry, six indexing fixtures, small-stack grouping, 18 replay
  fixtures, periodic bounds and both stopping tests.
- periodic.log and raw.log matched all 1,007 D4out tables per run against
  R14 at one and four workers. The periodic and raw counts were 665,235
  and 510,452. All 500 lifetime rows matched independent recomputation.
  BigTest retained and temporary results matched R14 with 4,793 and
  4,539 bonds respectively (big.log).
- probes.log passed with one and four workers. Both worker counts matched
  FV09 by frame ID across all 501 seeded PIB frames for both cell rules.
  Legacy had 32,299,630 hits in 427,500,000 draws and confidence had
  29,746,396 in 394,000,000. No frames capped (legacy.log and confidence.log).
- Doxygen 1.16.1 emitted zero warnings or errors. All 165 HTML pages and
  452 LaTeX reference targets passed. Both formats and the extracted
  253-page PDF title report 3.0.0. As in M12, TeX reported underfull boxes
  and six repeated section labels, with no undefined references or overfull
  boxes. See docs.log, pdf.log and manual.txt. Page layout was not reviewed
  throughout.

### Two-frame timing

All 18 measured runs passed using the sequential M11 procedure (wall.log).
Excluded six warm-ups and all correctness runs. These local medians include
startup and I/O. Unseeded sampling changes the work between trials.

| Workload | 1 worker, median s (range) | 4 workers, median s (range) |
| --- | ---: | ---: |
| TraceHBonds | 1.4508 (1.4427–1.4513) | 0.8762 (0.8577–0.8938) |
| FreeVolume legacy | 0.3903 (0.2800–0.5642) | 0.3064 (0.2117–0.3736) |
| FreeVolume confidence | 0.3845 (0.3830–0.3873) | 0.2318 (0.2307–0.2461) |

## M14 publication audit

On 24 December 2026, the public HTTPS query returned GitHub `master`
at `7362d68e4068972a9e10e4f300fd373b331750cf`, matching `origin/master`.
It returned no `v3.0.0` tag. Remote master was an ancestor of local
`master` at `384b7e6c1381b2aa278b5db04570390a3ae62454`. The reviewed
scope ends there. Refresh it before publication, including this report.

**Access blocker** — The configured SSH remote rejected the read-only
query with `Permission denied (publickey)`. The session's SSH agent had
no identities loaded. Public reads do not establish write access.
Recheck authenticated access before publication. No push, dry run,
history rewrite or configuration change was made.

### History and signatures

- All 93 commits shared one author and committer identity. The contact
  address already appeared in the remote history. Git reported 78 good
  signatures with unknown signer trust and 15 unsigned commits from
  `2fb1d1a` through `1383d5f`, before the signing convention. No signature
  failed. Keep the original history and check branch requirements before M18.
- `git verify-tag v3.0.0` and `git verify-commit 74ed28b` succeeded with
  the same trust warning. Both the tag object and target matched the
  [M13 record](#m13-version-and-release-preparation). The tagged commit
  is an ancestor of local master. Only AGENTS.md, PROJECT_STATUS.md,
  TASKS.md and TESTING.md changed after it.

### Content review

Enumerated objects with `git rev-list --objects 384b7e6 refs/tags/v3.0.0 ^7362d68`
and inspected them with `git cat-file --batch`. Checked each commit's
tree for transient paths and modes. The local Python audit and summary
are in `build/m14-work/audit.py` and `final.log`. Gitleaks and TruffleHog
were unavailable. Pattern and entropy checks can miss unrecognized secrets.

- Reviewed 663 distinct blobs, commit and tag text, and 197 trees.
  The cumulative diff added 59 files and modified 44 (+12,033/−1,573).
  No outgoing file path disappeared before the final tree. The largest
  blob was TESTING.md at 178,563 bytes. The only new executable file was
  the Blender Python script. Two small synthetic trajectory fixtures and
  the PIB radii example are intentional. No build products or full datasets
  surfaced.
- Checked for private keys, token formats, credential assignments, private
  paths, network addresses and unusual strings. Reviewed matches included
  safety instructions, a Doxygen example, public URLs, relative fixture
  paths, identifiers, Git IDs and documented SHA-256 digests. No suspected
  credentials or personal filesystem paths surfaced.
- `git diff --check 7362d68 384b7e6` flagged one tab on an otherwise
  blank line at src/freeVolume.cpp:916 from `9a7aedc`. The check from
  `pre-split-baseline` passed. Left the tested source unchanged.

## M15 release notes

Checked the [draft](RELEASE_NOTES.md) against the signed `v3.0.0` tag
at `74ed28b`. The tag signature verified with unknown signer trust.
The M13 SHA-256 manifest matched all three Release binaries and
`python3 -B tests/check_version.py build/m13-work/release 3.0.0` passed.
The tagged source, examples and README match M14. Checked the three
GitHub link targets against local tag blobs and heading anchors. Public
URLs still need checking once the tag is published.

The local script and separate output directories are in `build/m15-work`.
With `SLURM_CPUS_PER_TASK=1`, both commands in the draft exited 0.

- Used the D4out-NPT331 single-frame ARC/MDF pair as `sample.arc.xz`
  and `sample.mdf.xz`. TraceHBonds and a repeat with TraceHBondsLegacy
  each produced a nonempty list under their respective angle policies.
- Used PIB 4000000-final.data, molecules.txt, dump-000000-2timesteps.lammpstrj.gz
  and examples/PIB.radii. Both frames converged with legacy cell stopping
  and no JSON. Adding `--analyze-pockets --max-samples 10000` produced two
  parseable JSON files with capped frames and unverified resolution.
  Frame 2 group 295 reported 5.3458 Å³ against a maximum of 5.30144 Å³.
  Its sampling warning confirms it reached the cap without convergence.
  This run checks output selection only. See [known limitations](README.md#known-limitations).

## M16 Linux CI

The [GitHub Actions workflow](.github/workflows/ci.yml) runs on pushes and
pull requests with read-only repository access. Use a fresh checkout on
Linux, Python 3.10+, GCC and the packages listed in the workflow. From the
repository root, run the following commands with Bash.

```bash
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
bash tests/ci.sh build
```

Run the workflow's manual step with matching latex and dvips on PATH.
On Ubuntu 24.04 install `texlive-plain-generic` explicitly when using
`--no-install-recommends`. The LaTeX package `stackengine` requires
`listofitems`. Run `kpsewhich listofitems.sty` to check that TeX can
locate it before building the PDF.
See [the documentation procedure](#m12-api-documentation). Validate YAML
and Actions syntax with `actionlint .github/workflows/ci.yml`.
The [regression script](tests/ci.sh) creates a fresh directory under the
build for each run. It runs the [CLI suite](#ux07-cross-executable-cli-regression-suite)
first and reuses the generated fixtures for later checks. Keep external ARC and PIB comparisons, historical CLI
baselines, memory checks and timings in the separate release procedure.

### Local results

Used a tracked-file export of `7304e10` plus tests/ci.sh in
`build/m16-work/source`, without datafiles, Git history or previous builds.
Actionlint 1.7.7, YAML trigger checks and Bash syntax checks passed.

- Release built on Gentoo with GCC 16.2.1 and CMake 4.3.6. Existing
  CMake policy, header guard and ignored return warnings remain.
  See configure.log, build.log and tests.log in `build/m16-work`.
- All three version and help checks passed. Verified 28 archive members,
  entry points and single definitions of shared queues and verbosity.
  Snapshot, lifetime and probe checks passed at one and four workers.
  All six indexing fixtures and malformed frame checks passed, along with
  radii, geometry, small-stack grouping, replay, bounds and stopping tests.
- Doxygen 1.16.1 reported no warnings or errors with TeX Live 2026 first
  on PATH. Checked 165 HTML pages and 452 LaTeX targets. The 253-page PDF
  retained the M13 repeated-label warnings without undefined references.
  See source/build/docs.log and source/build/pdf.log under the same directory.

The local run used installed dependencies. GitHub checkout, Ubuntu 24.04
package installation, hosted execution and the master badge require M18
verification after an authorized push.

## M17 clean tagged build

On 24 December 2026 a fresh local clone of signed tag `v3.0.0` (object
`74e9e06966c3b83cca59692685072c24d05dde77`) checked out detached HEAD
`74ed28ba807115e1449aba7a4001a5debb7e3f0f`. Git warned that the annotated
tag object was not a commit. Its peeled commit matched HEAD, both signatures
verified with unknown signer trust and `git fsck --no-dangling` passed.
The clone had no object alternates, prior build or external datasets.

From the repository root, use an unused directory R. The M16 script stays
outside the clone and runs only tests present in the tag.

```bash
R=$(mktemp -d "$PWD/build/m17-repeat.XXXXXX")
git clone --no-local --single-branch --branch v3.0.0 . "$R/source"
git show 17d96e8:tests/ci.sh > "$R/ci.sh"
cd "$R/source"
git verify-tag v3.0.0
git verify-commit HEAD
git rev-parse HEAD 'v3.0.0^{commit}'
mkdir build
cd build
cmake -DCMAKE_BUILD_TYPE=release ..
make
export PATH="$(dirname "$(command -v latex)"):$PATH"
make docs
python3 -B ../tests/check_docs.py .
make -C docs/latex LATEX_CMD="pdflatex -interaction=nonstopmode -halt-on-error"
cd ..
python3 -B tests/check_version.py build 3.0.0
bash ../ci.sh build
git status --short --branch
```

### Evidence and limitations

- Gentoo Linux x86-64, GCC 16.2.1, CMake 4.3.6, Boost 1.91.0,
  Python 3.14.10, pthreads and all three compression libraries.
  The existing CMake policy, header guard and ignored return warnings
  remained. See configure.log and build.log under `build/m17-work`.
- All three executables reported 3.0.0 and returned 1 for the README
  `--help` commands as expected. All [M16 regressions](#m16-linux-ci)
  passed, including the 28-member archive and shared-state checks.
  See the help captures, tests.log and tested.sha256. The checkout stayed
  clean. A separate byte comparison with M13 found only the compile time
  from src/help.cpp and the GNU build ID differed in each executable.
- Doxygen 1.16.1 with TeX Live 2026 emitted no Doxygen warnings or errors.
  Checked 165 HTML pages and 452 LaTeX targets. The 253-page PDF retained
  repeated-label warnings without undefined references. See docs.log,
  links.log and pdf.log. External trajectories, timings, other platforms
  and hosted CI were outside this clean build.
- Reviewed seven commits from the tag through `17d96e8`. Only Markdown,
  CI configuration and tests/ci.sh changed. The application, CMake inputs,
  API manual sources, examples and original tests match the tag.
  `git diff --check v3.0.0 master` passed. No candidate fix is needed.
- Public HTTPS still showed master at `7362d68`, an ancestor of local
  master, and no release tag. The SSH agent had no identities and
  `git ls-remote origin refs/heads/master` failed with public-key denial.
  On retry SSH offered a loaded ED25519 agent key and GitHub still
  rejected it. On the subsequent retry GitHub accepted the same key.
  `git ls-remote origin refs/heads/master 'refs/tags/v3.0.0*'` over SSH
  confirmed the same master and no release tag. This verifies authenticated
  read access. No dry run or push was attempted.

## M18 Ubuntu manual dependency

The [first hosted run](https://github.com/olsonbg/TraceHBonds/actions/runs/51659213524)
passed the build and regressions. PDF generation stopped because
`listofitems.sty` was missing. Ubuntu's [texlive-plain-generic file list](https://packages.ubuntu.com/noble/all/texlive-plain-generic/filelist)
includes both the style and its companion `listofitems.tex`.

Actionlint and Bash syntax checks passed. In a fresh Ubuntu 24.04
container, installed the revised workflow packages without recommendations,
ran the TeX lookup, configured Release and ran the workflow's manual step.
Doxygen 1.9.8 produced 164 HTML pages and 458 LaTeX targets that passed
checks. The PDF had 251 pages. The local Gentoo run also passed with
Doxygen 1.16.1 and a 253-page PDF. Logs are in `build/m18-manual`.
The container test covered documentation only. Confirm the full hosted
workflow before publishing the release.

## M18 release verification

The [hosted workflow](https://github.com/olsonbg/TraceHBonds/actions/runs/51661605910)
passed at `822b417`, including the PDF manual. The CI fix left the signed
tag object `74e9e06966c3b83cca59692685072c24d05dde77` unchanged.

[TraceHBonds 3.0.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.0.0)
was published on 24 December 2026 at 20:40:19 UTC. The public page returned
HTTP 200. The release body matched RELEASE_NOTES.md. GitHub confirmed a
published release with no prerelease flag or uploaded assets. Both the
[ZIP](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v3.0.0.zip)
and [tar.gz](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v3.0.0.tar.gz)
contained the same 134 files as the signed tag at `74ed28b`. Every file
matched its Git blob byte for byte.

## R19 LAMMPS molecule assignment

Run the following from the repository root with a fresh build directory.
The CI script creates the sparse inputs and seed shim, links
`tests/lammps_molecules.cpp` to TraceCore and runs
`tests/check_molecule_ids.py`. The driver reads only topology. It checks
numeric membership, molecule objects and first-endpoint bond ownership.

```bash
mkdir -p build/work/r19
D=$(mktemp -d build/work/r19/check.XXXXXX)
B="$D/release"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" --parallel 4
bash tests/ci.sh "$B"
```

The tests reverse atom and bond rows, join disjoint ranges, reserve
sparse positive IDs and assign independent zero-ID atoms by atom ID.
They exercise invalid IDs, source conflicts and incomplete coverage.
With one and four workers, compare both sources using a dump whose
`mol` values disagree. Require the expected molecule names in both
hydrogen-bond rows and identical seeded FFV counts and stopping status
by frame. The 10,000-draw cap is intentional.

Local evidence under `build/work/r19/` includes the pre-change
`reference/` executables from `c3f7fbe` and a fresh Release `candidate/`.
Linux CI passed. Both sources gave 9,920 and 9,916 hits in frames 1 and 2.
The CLI comparisons and R17 error and location tests passed
(`regression.log`). All 86 R18 cases passed
(`audit_reader_status/results.tsv`). With the original range files,
the two-frame PIB seeded FFV reports and BigTest list, angle and length
rows matched the reference at one and four workers (`external/`).
After adding missing API comments, Doxygen generated 169 HTML pages
and 460 LaTeX reference targets without warnings (`docs2.log`).

## R20 bond connectivity

Repeat the [R19 build and CI commands](#r19-lammps-molecule-assignment)
under `build/work/r20/`. The topology driver accepts
`lammps_molecules DATA --molecules-from-bonds`. Compare its `MAP` rows
with those from `lammps_molecules DATA RANGES` and `lammps_molecules DATA`
when the file and data IDs describe the same components.

The CI fixtures cover a branched ring, a crosslink to a separate chain,
interleaved IDs, isolated atoms and reversed atom and bond rows. A
bondless topology must warn in bond mode and produce one molecule per
atom. Both dedicated tools reject conflicting sources in either order.
The two-frame comparison deliberately gives bond mode conflicting data
and dump molecule IDs. Calculated hydrogen bonds must leave the acceptor
in a separate molecule.

Local Release CI passed (`build/work/r20/ci.log`). All three sources gave
identical hydrogen-bond outputs and seeded FFV counts at one and four
workers. CLI comparisons against R19, R17 reader checks and all 86 R18
cases passed (`regression.log` and `audit_reader_status/results.tsv`).
Doxygen checks passed for 169 HTML pages and 461 LaTeX reference targets
without warnings (`docs.log`).

Independent union-find checks agreed with every assignment from the
topology driver. BigTest S0002.data had 216 components of 213 atoms and
matched Large-molecules.txt exactly. PIB 4000000-final.data had 26
components of 722 atoms. Its molecules.txt assigns all 18,772 atoms to
one molecule. Retain the explicit file to reproduce that grouping.
The driver logs are under `build/work/r20/{BigTest,PIB}/{file,bonds}/`.

## MA01 MolAssign map export

Run the [Linux CI commands](#m16-linux-ci) with a fresh Release directory
under `build/work/ma01/`. After R19 and R20 generate topology fixtures,
`tests/check_molassign.py` runs the standalone executable without a
trajectory. Compare the entire map, including the header and numeric row
order, for all three sources and reversed atom and bond rows. Also check
zero IDs, sparse IDs, conflicting options, malformed topology, existing
files, a symlink to an input and a missing output directory.

Local Release CI passed (`build/work/ma01/ci.log`). All four executables
passed the help, version and archive linkage checks. Workflow YAML parsed
locally. Doxygen checks covered 170 HTML pages and 462 LaTeX reference
targets. The PDF manual built with 253 pages (`docs.log` and `pdf.log`).

For PIB and BigTest, export maps using both the existing ranges and
`--molecules-from-bonds`. After replacing the R20 driver's `MAP ` prefixes
with a single `# AtomID MoleculeID` header, each corresponding file matched
byte for byte (18,772 and 46,008 atoms respectively). Local results are in
`build/work/ma01/{PIB,BigTest}/{file,bonds}/atoms.map`.

## MA02 MolAssign data rewrite

Run [Linux CI](#m16-linux-ci) in a fresh Release directory. The MolAssign
test constructs expected bytes for all three sources, including shuffled
IDs, mixed line endings, tabs, comments, charges, image flags, velocities
and a missing final newline. It checks both output modes, input protection,
invalid paths and options, and map readback. To repeat the round trip
with a full-style data file in a fresh directory, run

```bash
MolAssign -i system.data --molecules-from-bonds --output-map before.map --output-data copy.data
MolAssign -i copy.data --use-molecule-ids --output-map after.map
cmp before.map after.map
```

Repeat with `-m ranges.txt` and `--use-molecule-ids` in the first command.
Independently substitute the second atom token by original ID from
`before.map` in the input bytes and compare the complete result to `copy.data`.

Local evidence is in `build/work/ma02/`. All six comparisons and readbacks
passed on PIB (18,772 atoms) and BigTest (46,008 atoms). Range and bond
maps matched MA01. Gzip, bzip2 and xz fixtures produced the expected
plain data (`verify.py`, `verify.log`). Release CI, CLI comparisons against
MA01, R17 error and location checks and the 86-case reader status audit
passed (`ci.log`, `regression.log`, `audit_reader_status/results.tsv`).
Doxygen checks covered 170 HTML pages and 462 LaTeX reference targets.

## MA03 MolAssign trajectory rewrite

Run [Linux CI](#m16-linux-ci) with a fresh Release build. The MolAssign
test changes atom and column order across frames, compares all dump bytes,
checks combined data and map output, and forces a short write with a
64-byte file limit. It checks one-based file, frame and frame-line
locations for missing or duplicate columns, unknown or repeated IDs,
missing rows, malformed counts, truncated frames and empty input.

Repeat the [combined command](README.md#rewrite-a-lammps-trajectory) on
the two-frame PIB gzip and BigTest xz dumps with each molecule source.
Compare the data and map to [MA02](#ma02-molassign-data-rewrite). In
these fixtures the first two columns are id and mol. Substitute just
the second token from the reference map by atom ID and compare the
resulting bytes to the uncompressed output, including both headers.

Local evidence is in `build/work/ma03/`. All six comparisons passed
(18,772 and 46,008 atoms per frame). Valid gzip, bzip2 and xz fixtures
matched and removing six trailing bytes from each caused failure
(`verify.py`, `verify.log`). Initial checks matched diagnostic prefixes
too strictly (`ci.log`, `focused/`). After separating reason and location
assertions, focused tests and Release CI passed (`focused2/`, `ci-recheck.log`).
CLI comparisons, reader error and location checks and the 86-case status
audit passed (`regression.log`, `audit/results.tsv`). Doxygen checks covered
171 HTML pages and 464 LaTeX reference targets. The PDF built with
253 pages (`docs.log`, `pdf.log`).

## MA04 MolAssign trajectory selection

Run [Linux CI](#m16-linux-ci) in a fresh Release directory. The MolAssign
checks cover individual IDs, lists, inclusive and overlapping ranges,
large IDs, gaps, malformed selections and incompatible outputs. They
compare the exact map and dump bytes for two frames with different row
and column order, including whitespace around counts. A duplicate ID
in an excluded molecule must still fail with the correct location.

Repeat the [MA03 comparison](#ma03-molassign-trajectory-rewrite) on PIB
and BigTest with each assignment method. Use `--select-molecule 1,3-5`
except for PIB with the range file, which assigns every atom to molecule 1.
Use `--select-molecule 1` there. Compare the full dump and map to MA03,
then use the MA03 map to filter those reference rows by original atom ID.
Replace only the count in each retained frame header.

Local checks in `build/work/ma04/verify.py` matched all six full and
filtered pairs byte for byte (`verify.log`). The retained counts per
frame were 18,772, 2,888 and 1,274 for PIB and 852, 852 and 62 for
BigTest in range, bond and data-ID order. Release CI, version and help,
CLI comparisons, reader errors and locations and the 86-case status
audit passed (`ci.log`, `regression.log`, `audit/results.tsv`). Doxygen
checked 171 HTML pages and 464 LaTeX reference targets. The PDF built
with 255 pages (`docs.log`, `pdf.log`).

## MA05 MolAssign data selection

Run [Linux CI](#m16-linux-ci) with a fresh Release build. The MolAssign
fixtures check combined and data-only selection, sparse IDs, velocities,
counts, coefficients, all four interaction sections, cross-boundary
interactions and an isolated atom. Invalid references even in discarded
rows, duplicate velocities, inconsistent counts and unsupported sections
must report the file and line before any selected output is created.

Repeat [MA04](#ma04-molassign-trajectory-selection) with `--output-data subset.data`.
Compare the map and dump to MA04 and export a fresh map from the subset
using `--use-molecule-ids`. Check each interaction against the original
rows whose atom references all occur in the map. Compare the velocity
rows by ID and the complete mass and coefficient sections byte for byte.

For a separate load test, run `lmp -in in.load` in each output directory.
Use these commands for PIB with a LAMMPS build supporting CLASS2.

```text
units real
atom_style full
pair_style lj/class2/coul/cut 10.0
bond_style class2
angle_style class2
dihedral_style class2
improper_style class2
read_data subset.data
```

For BigTest use `lj/cut/coul/cut 10.0`, harmonic bonds, angles and
dihedrals, and cvff impropers. These checks load data without running dynamics.

LAMMPS 22 Jul 2025 Update 4 loaded all six outputs with matching counts.
Local evidence is under `build/work/ma05/` in `load.sh`, the individual
`load.log` files, `compare.log` and `recheck.log`. The initial `verify.py`
misread blank section separators and reported zero interactions. Use
`compare.py` for the corrected row comparisons. The final data files matched
the loaded files byte for byte. Gzip, bzip2 and xz inputs matched plain
input and truncated versions failed (`compressed.py`).

| Dataset | Source | Atoms | Bonds | Angles | Dihedrals | Impropers |
|---|---|---:|---:|---:|---:|---:|
| PIB | Ranges | 18772 | 18746 | 37440 | 55926 | 24960 |
| PIB | Bonds | 2888 | 2884 | 5760 | 8604 | 3840 |
| PIB | Data IDs | 1274 | 1222 | 2262 | 2730 | 1430 |
| BigTest | Ranges or bonds | 852 | 848 | 1528 | 2160 | 48 |
| BigTest | Data IDs | 62 | 61 | 114 | 150 | 3 |

Release CI, CLI comparisons, reader errors and locations and the 86-case
status audit passed (`ci.log`, `regression.log`, `audit/results.tsv`).
After documenting two members flagged by Doxygen, 173 HTML pages and
469 LaTeX reference targets passed. The PDF built with 257 pages
(`docs-final.log`, `pdf.log`).

## MA06 MolAssign regression and timing

Run `bash tests/ci.sh "$B"` on a fresh Release build. It generates the
R19/R20 fixtures before running `tests/check_molassign.py`. Each of the
three sources runs with and without selection on plain, gzip, bzip2 and
xz inputs. All 24 combined exports passed. The tests compare dump and
map bytes, reconstruct the map from the exported data, compare compressed
input results with plain input and check that the inputs are unchanged.
Truncating each compressed data, range or dump file produced nine failures
with status 1 and the input filename. Dump errors included frame and file
locations. A failed command may leave a partial trajectory.

Local evidence in `build/work/ma06/` includes the following checks.

- `check.py` compared two-frame PIB and BigTest runs for all three sources.
  All 36 files matched the full MA03 and selected MA05 references byte for
  byte. All 12 data files reproduced their maps. Original inputs were unchanged.
- Release CI, CLI comparisons, reader errors, diagnostic locations and all
  86 exit-status cases passed (`ci.log`, `regression.log`, `audit/results.tsv`).
  Doxygen checks covered 173 HTML pages and 469 LaTeX targets. The PDF
  built with 257 pages (`docs.log`, `pdf.log`).

For the local wall-clock check, set B to the build directory and D to a
fresh run directory. The PIB dump has nine header lines and 18,772 atoms
per frame. Extract the first two complete frames from the same input.

```bash
xz -dc datafiles/PIB/dump-000000.lammpstrj.xz > "$D/long.dump"
head -n 37562 "$D/long.dump" > "$D/short.dump"
TIMEFORMAT="%3R seconds"
for trial in 1 2 3; do
  for mode in full subset; do
    opts=()
    if [ "$mode" = subset ]; then opts=(--select-molecule 1,3-5); fi
    for length in short long; do
      time "$B/src/MolAssign" -i datafiles/PIB/4000000-final.data \
        --molecules-from-bonds -t "$D/$length.dump" "${opts[@]}" \
        --output-trajectory "$D/$trial-$mode-$length.dump"
    done
  done
done
```

Use Bash and record elapsed time only. The local script `isolated.py`
used a monotonic clock around each process, including topology setup and
output close. The table gives medians of three trials from `isolated.log`.
The preliminary series in `time.log` was excluded because it overlapped
the reader audit. Output hashes agreed across repetitions and each short
output matched the corresponding long output prefix.

| Output atoms per frame | Frames | Seconds | Frames/s | Million input atoms/s |
|---:|---:|---:|---:|---:|
| 18,772 | 2 | 0.0537 | 37.2 | 0.70 |
| 18,772 | 501 | 1.6444 | 304.7 | 5.72 |
| 2,888 | 2 | 0.0521 | 38.4 | 0.72 |
| 2,888 | 501 | 1.2176 | 411.5 | 7.72 |

Every input atom is checked even for subsets. These are local uncompressed
runs with normal filesystem caching. They exclude decompression and do
not predict NFS performance. CPU and memory use were outside scope.

## M19 Compatibility review

The reference was a fresh Release build from `git archive v3.0.0`
(verified signed tag, commit `74ed28b`). Local evidence in `build/work/m19/`
includes `reference/`, the unmodified `1b945f2` build in `candidate/` and
the corrected build in `final/`. For a repeat, use fresh directories and
run `bash tests/ci.sh "$B"` on the candidate. For the cross-version CLI
comparison set R to the reference build directory and use

```bash
python3 -B tests/compare_cli.py "$R/src/TraceHBondsLegacy" \
  "$B/src/TraceHBondsLegacy" "$B/src/TraceHBonds" "$R/src/TraceHBonds"
```

### Range files and migration

Use the CI sparse topology and crossing dump with one row per atom.
The local `matrix.py` compares exit status, report bytes and sorted FFV
lines. See `matrix.log` before fixes and `matrix-final.log` afterwards.
The original CI passed despite missing the following compatibility cases.

- Adding `--molecules-from-bonds` made previously unique prefixes ambiguous.
  Exact aliases restore them. All 27 prefix checks matched 3.0.0 across
  the three existing tools (`prefixes.log`). FreeVolume still rejects
  `--m` because of `--max-samples`. Short `-m` works in all three tools.
- Positive signs and an adjacent trailing `#` comment now work again.
  Negative, overflowing and malformed IDs remain invalid in dedicated tools.
- Omit atom 51, assign it twice or append a reversed range. Both dedicated
  tools now exit 1. Previously FreeVolume accepted all three and TraceHBonds
  accepted the last two. With a missing acceptor assignment the old list
  writer dereferenced a missing molecule. TraceHBondsLegacy still received
  SIGSEGV in both versions on that input. Avoid incomplete files.
- Give atoms 29 and 51 the same molecule ID in separate rows. In frame
  one, `ListOfHBonds::SwitchingCount` reports zero switches in TraceHBonds
  and one in 3.0.0 and Legacy. The new grouping extends the documented
  3.0.0 single contiguous range per molecule to disjoint ranges.
  Use distinct IDs for distinct molecules. This supports a minor release
  with explicit migration guidance.

### Numerical and file checks

The two-frame BigTest and PIB inputs from the baseline checks used their
original range files with one and four workers (`external.py`, `external.log`).
Sorted tuples of frame, bond identity, length and angle matched each tool's
3.0.0 output including duplicates. TraceHBonds found 4,793 bonds, also
with bond-based assignments. Legacy found 4,539 using its raw angle policy.
With the CI seed shim and `examples/PIB.radii`, PIB had 736 and 762 hits
in 10,000 samples per frame. Both reported capped legacy stopping.

Release CI passed (`ci-retry.log`). The initial switch test in
`ci-final.log` expected a bond in both Legacy frames. Only the periodic
angle policy finds the second bond. The test now compares the shared
first frame. CLI, reader error and location checks and all 86 reader
status cases passed (`regression.log`, `audit/results.tsv`).

Reviewed exclusive output creation and close checks in `molAssignMain.cpp`
and `RewriteLAMMPS.cpp`, subset preflight in `PlanLAMMPSSubset` and
validation of excluded dump rows. The [MA06 suite](#ma06-molassign-regression-and-timing)
passed again, including byte preservation, compressed inputs, diagnostics
and short writes. Outputs are created sequentially. A later failure can
leave earlier files and a partial current file. Keep inputs stable and
retry with fresh paths.

## M20 Version and release documentation

The 3.1.0 candidate passed these local checks with TeX Live 2026 on PATH.
Use a fresh build directory for each repeat.

```bash
B=build/work/m20/release
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" -j4
python3 -B tests/check_version.py "$B" 3.1.0
bash tests/ci.sh "$B"
cmake --build "$B" --target docs
python3 -B tests/check_docs.py "$B"
kpsewhich listofitems.sty
make -C "$B/docs/latex" LATEX_CMD="pdflatex -interaction=nonstopmode -halt-on-error"
```

The generated header and Doxygen project number matched 3.1.0.
All four tools passed standalone version, help and verbose abbreviation
checks. Both help forms list the dedicated molecule options only where
supported. Linux CI verified linkage and shared state, molecule assignment,
rewrites, selections, snapshots and sampling. The [release example](RELEASE_NOTES_3.1.0.md)
used the CI fixture files `ids/atoms` and `ids/crossing` as `system.data`
and `run.dump`. The selected map contained atoms 11 and 29 in molecule 1.
Reading the output data reproduced the exact map.

Logs in `build/work/m20/` include `build.log`, `ci.log`, `docs.log` and
`pdf.log`. The build retained CMake policy, header guard and ignored
return value warnings. Doxygen logged no warnings or errors. Checks covered
173 HTML pages and 470 LaTeX targets. The 257-page PDF built with duplicate
label warnings but no undefined references in the final LaTeX log.
M21 covers the isolated checkout and external numerical regressions.

## M21 Clean build and regression testing

The signed 3.1.0 candidate `b2170c60f307b71dc5b9bab442309e3794e8f23f`
passed on Gentoo x86-64 with GCC 16.2.1, CMake 4.3.6, Python 3.14.10,
Doxygen 1.16.1 and TeX Live 2026. Verify the commit before cloning.
Use a fresh directory and check out that exact revision if master has
advanced. The local clone had no object alternates, datafiles or prior
build and stayed clean after testing.

```bash
D=$PWD/build/work/m21
mkdir "$D"
git clone --no-local --single-branch --branch master . "$D/source"
cd "$D/source"
git switch --detach b2170c60f307b71dc5b9bab442309e3794e8f23f
git fsck --no-dangling
B=$PWD/build
mkdir build
(cd build && cmake -DCMAKE_BUILD_TYPE=Release .. && make -j4)
bash tests/ci.sh "$B"
cmake --build "$B" --target docs
python3 -B tests/check_docs.py "$B"
kpsewhich listofitems.sty
make -C "$B/docs/latex" LATEX_CMD="pdflatex -interaction=nonstopmode -halt-on-error"
git status --short
```

Local Linux CI passed, including 29 archive members, TraceCore linkage,
shared state and 3.1.0 version and help checks for all four tools.
Doxygen reported no errors or warnings. The checks covered 173 HTML
pages and 470 LaTeX targets. The 257-page PDF had no undefined references.
The [M20 warnings](#m20-version-and-release-documentation) persisted.
See `build.log`, `ci.log`, `docs.log` and `pdf.log` under `build/work/m21/`.

### External comparisons

From the original repository root, the local drivers ran with
`python3 -B "$D/check.py"` and `python3 -B "$D/recheck.py"`. They use
the clone's binaries, read-only two-frame BigTest and PIB fixtures and
separate output directories. Use new directories on repeat runs.

- All 36 data, dump and map files matched [MA06](#ma06-molassign-regression-and-timing)
  byte for byte across both datasets, all three sources and full and
  selected exports. All 12 map readbacks matched. Inputs were unchanged
  (`check.log`). CPU and RAM comparisons were excluded.
- With `SLURM_CPUS_PER_TASK` set to 1 and 4, the [M19](#numerical-and-file-checks)
  3.0.0 reference and candidate agreed on 4,793 BigTest TraceHBonds records
  and 4,539 Legacy records. Dedicated tools ran all three sources.
  Legacy and 3.0.0 used range files. Seeded PIB FreeVolume gave 736 and
  762 hits in 10,000 samples per frame with capped legacy stopping
  (`recheck.log`).
- The first comparison (`external.log`) incorrectly expected identical
  molecule labels across sources. BigTest atom 7841 belongs to molecule
  37 by range and 479 by data ID. The repeat checked every reported
  molecule against the corresponding MA06 map, then compared sorted
  tuples of frame, three atom IDs, length and angle including duplicates.
  This checks geometry independently of the choice of grouping.

The M20 archive matched its original. The first manifest check flagged
the updated restore guide alone. Its previous contents matched the old
checksum. After refreshing that entry all 75 checks passed
(`archives.log`, `archives-retry.log`). Revalidate any revised candidate
before tagging.

## M22 Publication audit

The authenticated read of GitHub heads and tags found `master` at
`189bbb6786a9fad3f2824ec7c075c1b003b05e09`, matching `origin/master`.
All four advertised branch tips and both published tag objects and
their peeled commits matched local refs. No `v3.1.0` tag existed locally
or remotely. No remote writes or dry runs were attempted.

The [M21 clone](#m21-clean-build-and-regression-testing) still had a clean
tree at `b2170c60f307b71dc5b9bab442309e3794e8f23f`. This is the proposed
tag target. Remote master is its ancestor. The only later commit through
local master `1fe973dbe4246fa982074e4b53af3d23eca94ae2` updated
CHANGELOG.md, PROJECT_STATUS.md, TASKS.md and TESTING.md. The release
notes and all build, test and executable sources match the tested commit.

- `git verify-commit` passed for all 21 outgoing commits including the
  merge. One signing key and one author and committer identity were used.
  The address already appears in public history. Git object integrity and
  diff whitespace checks passed.
- Enumerated `git rev-list --objects 1fe973d ^189bbb6` with
  `git cat-file --batch` and compared every recursive tree against the
  remote base. Reviewed 59 tree objects, 144 distinct file revisions and
  commit text. Six files were added and 24 modified. All 30 paths remained
  in the final tree. All changed files were regular non-executable text.
  The largest revision was TESTING.md at 212,222 bytes.
- No suspected credentials, private paths, datasets or binaries surfaced.
  Reviewed matches included safety instructions, disabled credential
  persistence, public links, Git IDs, the pinned checkout action and three
  documented SHA-256 digests. Local pattern and entropy checks can miss
  unfamiliar secrets. Gitleaks and TruffleHog were unavailable.
- Local evidence is in `build/work/m22/audit.py` and `final.log`.
  The M21 archive matched the original and all 76 manifest checks passed.

This audit ends at `1fe973d`. Refresh it through final master in M23,
including the audit report and release tag, before considering publication.

After approval, the local GPG-signed annotated tag `v3.1.0` was created
with object ID `484a61372d0068f3b5bb9ad16c1e6b870846a612`.
Both `git verify-tag v3.1.0` and `git verify-commit b2170c6` passed.
`git rev-parse 'refs/tags/v3.1.0^{commit}'` matched the M21-tested commit
`b2170c60f307b71dc5b9bab442309e3794e8f23f` exactly.

## M23 Publication audit

The proposed updates to `origin` are limited to these two refs.

| Ref | GitHub at audit | Reviewed local object |
| --- | --- | --- |
| `refs/heads/master` | `189bbb6786a9fad3f2824ec7c075c1b003b05e09` | `1568fd2738eea3e0447234c81753ca599f76046a` |
| `refs/tags/v3.1.0` | Absent | `484a61372d0068f3b5bb9ad16c1e6b870846a612` |

The branch update is a fast-forward. All 23 outgoing commit signatures
and the annotated tag signature verified. The tag resolves to the
[M21-tested commit](#m21-clean-build-and-regression-testing) `b2170c6`.
Only CHANGELOG.md, PROJECT_STATUS.md, TASKS.md and TESTING.md changed
between that commit and reviewed master. The release notes match the tag.

Repeated the [M22 checks](#m22-publication-audit) with both reviewed
objects, excluding GitHub master. The scan covered 152 file revisions,
61 trees, 23 commits and the tag. All 30 changed paths were ordinary
text files. No suspected secrets, private paths, datasets or binaries
surfaced. The same pattern and entropy limitations apply. Git integrity
and whitespace checks passed. Local evidence is in `build/work/m23/`
under `audit.py`, `final.log` and `archives.log`.

This report stays on the M23 branch outside the proposed refs. After
approval, the following dry run proposed exactly the fast-forward and
new tag above. The output of `git ls-remote --heads --tags origin`
was identical before and after. No remote refs were written.

```bash
git push --dry-run --atomic --porcelain --no-follow-tags --recurse-submodules=no origin \
  refs/heads/master:refs/heads/master refs/tags/v3.1.0:refs/tags/v3.1.0
```

## M23 Atomic push and hosted CI

After separate approval, the atomic push updated only the two refs in
the audit table. The before and after listings from GitHub confirmed
the reviewed master commit, tag object and peeled commit. All other
advertised branches and tags were unchanged.

Both Linux CI runs passed on their exact commits. The
[master run](https://github.com/olsonbg/TraceHBonds/actions/runs/51709561080)
tested `1568fd2` and the
[tag run](https://github.com/olsonbg/TraceHBonds/actions/runs/51709559553)
tested `b2170c6`. Both built all four executables, passed CLI, TraceCore
and calculation checks and generated the HTML, LaTeX and PDF manuals.
Local evidence in `build/work/m23/` includes `prepush.refs`, `postpush.refs`,
`ci-1568fd2.json` and `ci-b2170c6.json`.

## M23 Release verification

GitHub published [TraceHBonds 3.1.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.1.0)
at 02:34:18 UTC on 25 December 2026. The public page returned HTTP 200.
The release body matched RELEASE_NOTES_3.1.0.md exactly. GitHub reported
a published release with no prerelease flag and no uploaded assets.

Both the [ZIP](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v3.1.0.zip)
and [tar.gz](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v3.1.0.tar.gz)
contained exactly 142 files. Every file matched its Git blob at the
signed tag's commit `b2170c6`. The public README, release notes, changelog,
testing guide, maintenance guide, roadmap and handoff all matched the
tagged files. The tagged documentation predates publication.
Local evidence is in `build/work/m23/release/` under `verify.py`,
`verify.log` and `metadata.json`.

## PD01 PairDist reference cases

Run from the repository root with Python 3.10+ and the standard library.

```sh
python3 -B tests/check_pairdist_reference.py
```

The check enumerates ordered pairs and searches the 27 neighboring images
including the primary cell for these in-cell fixtures. It uses squared
distances and exact fractions to compare every column of the
[reference table](docs/PairDist.md#hand-derived-reference-cases).
All six cases and 11 bins passed, including the shortened final bin,
edge and cutoff ties, overlapping atoms, periodic wrapping and a single atom.
See [PD04](#pd04-reference-pair-counting) for production checks and
[PD10](#pd10-independent-pairdist-validation) for the Debyer comparison.

## PD02 Reusable LAMMPS frame reader

Run [Linux CI](#m16-linux-ci) on a fresh Release build. It compiles
[the synchronous probe](tests/lammps_frames.cpp) against TraceCore and
runs [the frame checks](tests/check_lammps_frames.py) using the FV11
topology. To repeat with the CI output directory in R, choose a fresh
output path.

```bash
python3 -B tests/check_lammps_frames.py "$R/lammps_frames" "$R/ids/atoms" "$R/frames-repeat"
```

The probe moves complete frames into storage and checks them after EOF or
failure. It checks unchanged atom history, shuffled sparse IDs, Cartesian
and scaled rows, changing bounds, signed and large timesteps, cancellation,
plain and compressed input, and a missing XZ trailer after two valid frames.
Only the synchronous interface requires explicit periodic orthorhombic
bounds and strict field separation. Existing tools retain their input policy.

Also run the [R17 and R18 checks](#r17-reader-errors), the
[FV12 memory check](#fv12-direct-snapshots) and the
[API documentation checks](#m12-api-documentation).

PD02 evidence is under `build/work/pd02/`. The Release CI run
(`final-ci.log`) passed, including both snapshot tests with one and four
workers and the indexing audit. The separate reader runs passed 160
trajectory cases, 18 location checks and 86 exit-status cases. The first
probe assertion included topology summaries in the comparison. It now
compares just the FRAME rows. A joined coordinate pair accepted by the old
scanner is covered by a rejection test for the synchronous API.

The first manual check missed ten formula images with mismatched TeX
tools. Using latex and dvips from the same TeX Live installation resolved
it. For the optional profiling syntax check, use the generated build
include directory alone. Adding `-Isrc` shadows the system lzma.h.

The FV12 run (`final-long.log`) matched all 501 PIB frames against
`build/work/m21/source/build` at seed 2 and 10,000 draws per frame.
Peak RSS in KiB was 250440 before and 250712 after with one worker,
34068 before and 33780 after with four. These are single runs.

## PD03 Standalone executable and frame selection

Use a fresh Release build in B and run [Linux CI](#m16-linux-ci).
The [selection checks](tests/check_pairdist_frames.py) use the sparse
topology from check_lammps_ids.py and a compressed nine-frame dump with
repeated, nonmonotonic, negative and large timesteps. Repeat with the CI
output directory in R and a fresh destination.

```bash
python3 -B tests/check_pairdist_frames.py "$B/src/PairDist" "$R/ids" "$R/selection-repeat"
```

Check file order, overlap removal, stride endpoints, default and explicit
all, all molecule sources, invalid inputs, unavailable ordinals and a bad
unselected final frame. A failed run must omit the final selection count.

The optional local PIB check uses the 501-frame dump.

```bash
P=datafiles/PIB
"$B/src/PairDist" -i "$P/4000000-final.data" -m "$P/molecules.txt" \
  -t "$P/dump-000000.lammpstrj.xz" --frames 1,100-500:10,250,501 --verbose
```

PD03 selected 43 distinct frames in order, ending at timestep 3000000.
The stride already includes 250. Linux CI passed, including linkage and
version checks for all five executables. A separate comparison with Python
range unions passed 100 generated selections. The first documentation
build flagged an undocumented entry point. After documenting it, checks
passed for 201 HTML pages and 480 LaTeX targets without warnings.
Local evidence is in `build/work/pd03/` under `ci.log`, `docs-final.log`
and `pib/`. Pair counting is scheduled for PD04.

## PD04 Reference pair counting

Run [Linux CI](#m16-linux-ci) or repeat the focused checks with a Release
build in B and a new output directory in R.

```bash
python3 -B tests/check_pairdist_reference.py
python3 -B tests/check_pair_distribution.py "$B/src/PairDist" "$R"
```

The [CLI check](tests/check_pair_distribution.py) compares bin centers,
R(r), g(r) and G(r) with independent ordered-pair enumeration over periodic
images. Relative and absolute tolerances are both 1e-12. It covers all
11 [PD01 bins](docs/PairDist.md#hand-derived-reference-cases), decimal
edges, a 32-atom system, changing density, oversize cutoffs in selected
and skipped frames, invalid lengths, excessive bin counts and invalid cells.

PD04 passed these checks and Linux CI. Doxygen checks passed for 206 HTML
pages and 491 LaTeX reference targets. Logs are in `build/work/pd04/`.

For a local check, use the [PD03 PIB command](#pd03-standalone-executable-and-frame-selection)
with `--frames 1 --bin-width 0.1 --rmax 10` in place of its selection and
verbose options. Frame 1 had 18,772 atoms and timestep 2000000. All 100
shells gave integral unordered counts from R(r) and consistent g(r) and
G(r) using the frame density. This checks normalization on a real input.
See [PD10](#pd10-independent-pairdist-validation) for independent validation.

## PD05 Molecular components

Run the [PD04 commands](#pd04-reference-pair-counting). The CLI check
also verifies all nine distribution columns and checks that the components
sum to the total in every bin (absolute and relative tolerances 1e-12).
For the three atoms in Wrap, data IDs group the pair at distance 0.5,
ranges group the pair at 1.5 and bonds group the pair at 2. The fixture
uses sparse IDs, shuffled rows and a single dump molecule ID. A second
binning combines all three pairs in one shell. The original analytical
cases put every atom in one molecule and check the negative background
in the intermolecular G(r) even when there are no intermolecular pairs.

PD05 passed Linux CI and the [PIB check](#pd04-reference-pair-counting).
Across all 100 bins, the first four numeric columns matched PD04 as text
and the three component sums matched the totals within tolerance.
See `build/work/pd05/ci.log` and `build/work/pd05/pib/curves`.

The first Doxygen run (`docs.log`) used mismatched dvips and latex and
missed two member comments. With individual comments and matching TeX
Live tools, a fresh run (`manual.log`) passed 208 HTML pages and 495
LaTeX reference targets without Doxygen warnings or errors.

## PD06 Frame averaging and output

Run [Linux CI](#m16-linux-ci) or the [PD04 commands](#pd04-reference-pair-counting)
in a fresh directory. The CLI test compares all nine means for `3,1-3:2`
with separate runs on frames 1 and 3. The box changes from 8×10×12 to
12×10×12 and one atom moves. Check all three molecule sources, overlapping
selections, partial shells, header fields, component sums and identical
individual rows with `--per-frame`. A missing selection or malformed
skipped frame must suppress the mean. The first local test expected
`-m` in the header. The corrected check expects the canonical `--molecules`.

PD06 passed Linux CI and the three-frame default also matched independent
runs. For the [PIB check](#pd04-reference-pair-counting), use `--frames 1,501`
with and without `--per-frame`. All 200 individual numeric rows matched
PD05 as text. The mean matched the arithmetic mean of the PD05 rows
in all 100 bins with relative and absolute tolerances of 1e-12.
See `build/work/pd06/ci.log` and `build/work/pd06/pib/{old,frames,mean}`.

## PD07 Periodic grid acceleration

Run [Linux CI](#m16-linux-ci). [pair_grid.cpp](tests/pair_grid.cpp)
checks candidate uniqueness and coverage against all earlier atoms,
then compares all three integer counts in every shell with exhaustive
enumeration. Cases cover two-cell axes, mixed cell counts, a sparse
box, faces and corners, an exact cutoff and its adjacent floating-point
values, coincident atoms and far-unwrapped fallback. Larger cases must
skip some pairs. Also run the [FreeVolume replay](#r09-periodic-placement)
and compare the replay directories with PD06 using `diff -r --exclude=log`.

PD07 passed Linux CI and all replay files except the excluded timing logs
matched byte for byte. Timing used fresh processes, local Release builds
and the following arguments for both PD06 and PD07.

```bash
P=datafiles/PIB
"$B/src/PairDist" -i "$P/4000000-final.data" -m "$P/molecules.txt" \
  -t "$P/dump-000000-2timesteps.lammpstrj.gz" --frames 1 --bin-width 0.1 --rmax 10
P=datafiles/BigTest
"$B/src/PairDist" -i "$P/S0002.data" -m "$P/Large-molecules.txt" \
  -t "$P/S0002-nve-fixed2.lammpstrj-2frames.xz" --frames 1 --bin-width 0.1 --rmax 10
```

Median elapsed seconds across three paired trials, reversing order on
the second trial, including startup, reading both frames, calculating
frame 1 and writing to a file. All six outputs per system matched exactly.

| System | Atoms | PD06 | PD07 | Speedup |
| --- | ---: | ---: | ---: | ---: |
| PIB | 18,772 | 1.751 | 0.672 | 2.61× |
| BigTest | 46,008 | 8.859 | 1.612 | 5.50× |

See `build/work/pd07/paired.py`, `paired.times`, `ci.log` and `replay.diff`
in that directory. Exclude the preliminary PD06-only timings in
`pd06.times` because the final trial overlapped compilation. No paired
trials were excluded. These speedups depend on cutoff, box and I/O.

The initial Doxygen run flagged undocumented members in the shared
header. After documenting them, the fresh build in `manual/` passed
212 HTML pages and 508 LaTeX targets with a clean Doxygen log and
generated a 269-page PDF. Rebuilt pair checks and FreeVolume replay
passed again after the header comments and declaration formatting.

## PD08 Concurrent frame processing

Run [Linux CI](#m16-linux-ci). [check_pair_workers.py](tests/check_pair_workers.py)
compares one and four workers and a separate four-worker test build.
Only that build uses [pair_order.cpp](tests/pair_order.cpp) with
`THB_TEST_PAIR_ORDER` to hold the first result until the second has
entered the completion queue. It checks that coordinates are released
before publication. Compare complete stdout for mean and per-frame
modes over 17 distinct selected frames from 33, including overlapping
selections and changing box volumes. Repeat with a malformed eighth
frame and an excessive cutoff on frame 2. Require exit 1, ordered
earlier results, no mean or final count and completion within the timeout.

PD08 passed Linux CI including the shared worker, indexing, snapshot and
FreeVolume checks. For the [PD07 PIB command](#pd07-periodic-grid-acceleration)
omit `--frames 1` to calculate both frames. Compare stdout with PD07 using
`SLURM_CPUS_PER_TASK=1` and `4`, with and without `--per-frame`.
Both modes matched byte for byte. Repeating the 33-frame fixture 32 times
also matched PD07 for all 1,056 frames. A verbose selection-only run
started no pool. Redirecting per-frame output to `/dev/full` returned
status 1 with one and four workers. Local evidence is in
`build/work/pd08/` including `ci.log`, `pib/` and `long.dump`.
Doxygen checks passed for 216 HTML pages and 522 LaTeX targets.
The PDF build produced 275 pages.

## PD09 Atom-type partials

Run [Linux CI](#m16-linux-ci) or run the focused check with a fresh output
directory after a Release build.

```bash
python3 -B tests/check_pair_partials.py "$B/src/PairDist" "$B/partials"
```

[The fixture](tests/check_pair_partials.py) has three occupied types with
populations 3, 2 and 1, an unused type, reversed dump rows and two box
volumes. Compare every table with independent directed counts and background
fractions from all ordered type draws with replacement. Include the shortened
last shell, periodic wrap and the singleton background. Sum all six partials
for each of the nine distribution columns. Use relative and absolute
tolerances of 1e-12. Require identical mean and per-frame output across one
and four workers. Reject selection-only use and excessive combined bins.

For PIB use the [PD07 command](#pd07-periodic-grid-acceleration) without
`--frames 1`. Repeat with `--type-partials` and with one and four workers,
both for the mean and for `--per-frame`. PD09 matched PD08 byte for byte
without the option. With it, all 15 type tables together reconstructed
the nine all-atom columns across 100 shells for both frames and their mean
at the same tolerances. Worker outputs matched byte for byte.

Linux CI passed. Doxygen checks covered 218 HTML pages and 530 LaTeX
reference targets. The manual built to 277 pages. Local evidence is in
`build/work/pd09/`, including `final-ci.log`, `pib/`, `docs.log` and `pdf.log`.

## PD10 Independent PairDist validation

[Linux CI](#m16-linux-ci) runs [small exact cases](tests/check_pair_distribution.py)
without Debyer, SciPy or external data. Check a pair just below 2.25,
one exactly at 2.25 and one in the first bin. Verify the conversion
to [midpoint curves](docs/PairDist.md#comparing-with-debyer) independently
from R. Keep the [PD09 partial checks](#pd09-atom-type-partials).

### External comparison

For an optional local replay use Python 3.10+, NumPy, SciPy, the two
[PD07 datasets](#pd07-periodic-grid-acceleration) and serial Debyer 0.3.
Use a fresh output path. Set B to the Release build and DEBYER to the
reference executable. Run from the repository root.

```bash
python3 -B tests/compare_debyer.py "$B/src/PairDist" "$DEBYER" datafiles "$B/comparison"
```

[The script](tests/compare_debyer.py) reads each frame independently,
converts scaled or Cartesian coordinates to the same orthorhombic cell
and writes DL_POLY CONFIG at 17 significant digits. One species suffices
for unit weights. Each Debyer run uses one of `-R`, `-g`, `-G` with
`-w1 -r4 -f0 -t4 -s0.125`. Both tools derive density from N/V.
Compare all 32 centers exactly. Use the same R and convert g and G to
Debyer's midpoint convention. Debyer prints six significant digits.
Use relative tolerance 5e-6 and absolute tolerance 1e-12.

Separately enumerate unordered neighbors with a periodic SciPy cKDTree.
Recompute minimum-image distances, exclude distances ≥ 4, and count
both directions. Check the directed counts recovered by rounding R N w
exactly. Compare all nine curves for every table using relative and
absolute tolerances of 1e-12. Molecules come from the range files.
PIB has one molecule, while BigTest exercises both components.

| Input | Atoms | Type tables | Frame 1 pairs | Frame 2 pairs |
| --- | ---: | ---: | ---: | ---: |
| PIB | 18,772 | 15 | 288,450 | 288,942 |
| BigTest | 46,008 | 45 | 639,887 | 639,935 |

All independent counts matched. Across four snapshots the largest absolute
differences from Debyer after conversion were 4.98e-5 for R, 4.83e-6 for g
and 4.63e-6 for G (upper bounds rounded outwards). All passed the stated
tolerances.

### Reference build and boundary diagnosis

The local Debyer binary required unavailable MPI libraries. In a separate
copy of the 0.3 sources, configure with `./configure --disable-mpi`.
The copied Makefiles requested unavailable aclocal-1.14. The following
Bash commands compile the existing sources directly, including generated
cmdline.c. Use a fresh build directory and set S to the absolute path
of the configured source subdirectory containing debyer.c.

```bash
gcc -O2 -DHAVE_CONFIG_H -I"$S/.." -c "$S"/{cmdline,atomtables}.c
gcc -O2 -std=c11 -D_DEFAULT_SOURCE -DHAVE_CONFIG_H -I"$S/.." -c "$S/debyer.c"
g++ -std=gnu++11 -O2 -DHAVE_CONFIG_H -I"$S/.." "$S"/{main,fileio,lineio}.cc \
  debyer.o cmdline.o atomtables.o -lz -lbz2 -o debyer
```

Debyer 0.3's iloops.h selects sqrtf in GNU mode and sqrt under strict
ANSI compilation. The initial GNU build reported double precision but
moved one BigTest frame 2 pair (IDs 21389 and 21380) from [2.125, 2.25)
to [2.25, 2.375). Its distance is approximately 2.249999988889, which
rounds to 2.25 in single precision. Recompiling debyer.c in strict C11
mode restored agreement without changing the inputs, tolerance or PairDist.
Local evidence under `build/work/pd10/` includes the failed `check1.log`,
the strict run `check2.log` and the repeated comparison in `final.log`.

The fresh Release build passed Linux CI including CLI version and help
checks. Doxygen checks passed for 218 HTML pages and 530 LaTeX targets.
The PDF manual built to 277 pages. See `ci.log`, `docs.log` and `pdf.log`.

## PD11 Atom-type selection

Run [Linux CI](#m16-linux-ci). The [partial checks](tests/check_pair_partials.py)
compare equivalent include and exclude lists with one and four workers.
Excluding type 4 removes the atom connecting IDs 12 and 8. The two
retained atoms must still contribute an intramolecular pair. Check the
singleton selection, malformed lists, absent types, conflicting options,
empty results and a corrupt excluded atom in a skipped frame.

Check each of the nine columns against independent directed counts and
[rescaled unfiltered partials](docs/PairDist.md#atom-type-selection)
with absolute and relative tolerances of 1e-12. Cover individual frames
and their equal-weight mean at two different volumes.

Repeat the [PD10 comparison](#pd10-independent-pairdist-validation)
with a fresh directory and the same reference executable.

```bash
python3 -B tests/compare_debyer.py "$B/src/PairDist" "$DEBYER" datafiles "$B/filtered" --exclude-types 1,3
```

| Input | Retained atoms | Type tables | Frame 1 pairs | Frame 2 pairs |
| --- | ---: | ---: | ---: | ---: |
| PIB | 4,706 | 6 | 15,190 | 15,216 |
| BigTest | 40,608 | 28 | 508,131 | 508,347 |

Independent counts matched exactly and normalized curves and Debyer
totals passed the PD10 tolerances. Unfiltered comparison files matched
PD10 byte for byte. The four-worker PIB mean and per-frame tables without
partials also matched the PD09 reference at width 0.1 and cutoff 10.
Linux CI passed. The expanded worker and help assertions passed separately.
See `build/work/pd11/` for `ci.log`, `filtered.log`, `unfiltered.log`,
`diff.log`, `final-focus/` and `pib/`.
Doxygen checks passed for 218 HTML pages and 530 LaTeX targets. The PDF manual built to 277 pages.

## PD12 PairDist worker scaling

Use one fresh Release build for every trial. Run Linux CI first and
finish all builds before timing. From the repository root, set B to
the build directory, W to the worker count and D to a fresh directory
for the round and worker count. Run the commands separately.

```bash
P=datafiles/PIB
SLURM_CPUS_PER_TASK="$W" "$B/src/PairDist" -i "$P/4000000-final.data" \
  -m "$P/molecules.txt" -t "$P/dump-000000.lammpstrj.xz" \
  --bin-width 0.1 --rmax 10 > "$D/pib.out" 2> "$D/pib.err"
P=datafiles/BigTest
SLURM_CPUS_PER_TASK="$W" "$B/src/PairDist" -i "$P/S0002.data" \
  -m "$P/Large-molecules.txt" -t "$P/S0002-nve-fixed2.lammpstrj.gz" \
  --bin-width 0.1 --rmax 10 > "$D/big.out" 2> "$D/big.err"
```

The local benchmark used commit `e024329` on an Intel Core i5-8400
with affinity to CPUs 0–5. Eight workers exceeded the six available
CPUs. Inputs and results were on local ext4 storage. Counting timestep
headers before timing gave 501 PIB frames (XZ) and 459 BigTest frames
(gzip). PairDist also validated the full BigTest input before timing.
Filesystem caches were left intact.

Run PIB then BigTest in each round, rotating the worker order for both
datasets from 1/2/4 to 2/4/1 to 4/1/2. Time one process at a time
with a monotonic clock from launch through exit, including decompression,
analysis of all atoms and writing the mean table. Check the Linux task
count one second after launch for one main thread plus W workers.
Require exit zero and compare complete stdout against the first
one-worker result for the same input.

Wall times are in seconds. Speedup divides the one-worker median by
the median for W workers. Efficiency divides that speedup by W.

| Input | Workers | Round 1 | Round 2 | Round 3 | Median | Speedup | Efficiency |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| PIB | 1 | 342.488 | 343.003 | 343.798 | 343.003 | 1.00× | 100.0% |
| PIB | 2 | 173.538 | 173.233 | 175.011 | 173.538 | 1.98× | 98.8% |
| PIB | 4 | 88.414 | 88.403 | 88.391 | 88.403 | 3.88× | 97.0% |
| BigTest | 1 | 730.022 | 729.565 | 733.902 | 730.022 | 1.00× | 100.0% |
| BigTest | 2 | 369.155 | 369.218 | 371.978 | 369.218 | 1.98× | 98.9% |
| BigTest | 4 | 188.052 | 187.999 | 189.416 | 188.052 | 3.88× | 97.1% |

Linux CI passed. All 18 timed processes exited successfully with the
expected thread and frame counts. Each input produced byte-identical
stdout across all nine runs, with 100 bins and nine finite distribution
values per bin. No timed trials were excluded. The two-frame BigTest
thread check and input validation runs were untimed.

Both datasets benefited from every increase through four workers.
These measurements apply to local compressed input and mean output.
They do not establish scaling on NFS or beyond four workers.
See `build/work/pd12/` for `host.log`, `ci.log`, `run.py`, `times.log`,
`check.py`, `summary` and each trial's command, output and diagnostics.

## PD13 PairDist plots

Run `python3 -B tests/check_plot_pairdist.py` with NumPy and Matplotlib
installed. This optional test uses the Agg backend to check component
columns, per-run radii, solid lines, all three layouts, four-sided inward ticks and
handling of partial and multiple tables.

With Matplotlib 3.11.2 the test passed. Plotted the three local 100-bin
files from `/dev/shm/pd01` in sets of one, two and three. Inspected all
three layouts and verified PNG, PDF and SVG output and rejection of four
inputs. See `build/work/pd13/run.igpAzp/` for the initial checks and
`build/work/pd13/solid.3bNQxW/` for all three solid-line plots. Interactive
display was untested.

## M24 Compatibility review

Compared signed `v3.1.0` (`b2170c6`) with `ea37385` on Linux using fresh
Release builds. No tested behavior requires migration. The existing
header guard and ignored return value warnings appeared in both builds.
M26 will cover the final versioned candidate and manuals.

### Reader and worker review

- In `src/ReadLAMMPS.cpp`, `streamFrames` calls `ReadLAMMPSFrame` before
  publishing each snapshot. Only `ReadLAMMPSFrames` requests strict periodic
  orthorhombic input. `ReadLAMMPSPositions` keeps the existing parsing
  policy, moves coordinates into a queued snapshot and retains history
  where required. `collectFrames` in `src/TraceHBonds.cpp` frees snapshots
  and waits for the reader and all published jobs even on reader error.
- The extracted `PeriodicGrid` and `binCap` in `src/PeriodicGrid.h` match
  the 3.1.0 FreeVolume code after accounting for comments, whitespace,
  split member declarations and inline linkage. Atom packing stays in
  `src/freeVolume.cpp`.
- `selectFrames` in `src/pairDistMain.cpp` owns the fixed slots and
  immutable membership and type arrays. `MyThread::run` dispatches
  `PairJob::run`, which releases coordinates before returning the slot.
  The coordinator consumes results in selection order and drains pending
  jobs on reported errors. Linux CI forced reordered completion, reader
  failure and cutoff failure. Writing per-frame output to `/dev/full`
  returned 1 with one and four workers. The shared pool still assumes
  stable CPU allocation and successful thread creation. Resource exhaustion
  was outside this review.

### Repeating the checks

Use a fresh D under `build/work/` from the repository root.

```bash
set -eo pipefail
ulimit -c 0
mkdir -p "$D/tag"
git verify-tag v3.1.0
git archive v3.1.0 | tar -x -C "$D/tag"
cmake -S "$D/tag" -B "$D/reference" -DCMAKE_BUILD_TYPE=Release
cmake -S . -B "$D/candidate" -DCMAKE_BUILD_TYPE=Release
for B in "$D/reference" "$D/candidate"; do
  cmake --build "$B" -j5
  python3 -B tests/check_lammps_ids.py "$B" "$B-ids"
  python3 -B tests/check_reader_errors.py "$B" "$B-ids" "$B-errors"
  python3 -B tests/check_reader_locations.py "$B" "$B-ids" "$B-locations"
  python3 -B tests/audit_reader_status.py "$B" "$B-ids" "$B-status"
  python3 -B tests/check_probe_radius.py "$B" "$B-probes"
done
bash tests/ci.sh "$D/candidate"
```

- Linux CI passed. The expanded ID checks passed on both builds. The
  same dump without boundary flags succeeded in both hydrogen-bond tools
  and FreeVolume and failed in PairDist as expected. All 86 reader status
  records matched after normalizing fixture paths, including diagnostics.
  Legacy still reports the unknown ID with exit 0. Dedicated tools exit 1.
- Compared no arguments, help, version, an unknown option and verbose
  plus version across the four existing tools. The first help comparison
  flagged the compilation time. With identical program names and the
  compilation timestamp line excluded, exit status and both streams matched.
- Used the [M21 fixtures](#external-comparisons) with one and four workers.
  Sorted BigTest records including molecule labels, atom IDs, frame, length,
  angle and duplicates matched within each source across builds and worker
  counts. TraceHBonds produced 4,793 rows per source and Legacy produced
  4,539 using ranges. Seeded PIB FreeVolume counted 736 and 762 hits in
  10,000 samples per frame for each source. All 60 probe JSON files matched
  byte for byte, including legacy defaults. MolAssign full data, trajectory
  and map exports matched byte for byte for both inputs and all three
  sources (18 files).
- Local evidence in `build/work/m24/` includes `ci-final.log`, `reader.sh`,
  `reader.log`, the first `compat.log`, corrected `replay.py` and
  `replay.log`, `confirm.py`, `confirm.log` and `full-*.log`.

### PairDist provenance

Reviewed the implementation history, the local PD10 Debyer 0.3 sources
and [attribution](docs/PairDist.md#continuous-definitions). Debyer's
`dbr_get_RDF` and `scale_rdf` use a different histogram and midpoint
calculation. `PairDistribution` uses the FreeVolume grid, directed counts
and exact shell volumes. Debyer is a separate validation executable.
A comment-stripped comparison of 20-token sequences in 13 changed C++
sources and headers against 24 local Debyer sources and headers matched
only generic program entry code. This review found no evidence of copied
calculation code. It cannot establish authorship from text matches alone.

## M25 Version and release documentation

Use a fresh Release build with matching TeX Live tools on PATH. Check
the generated header, Doxygen project number and PDF cover for 3.2.0.

```bash
B="$PWD/build/work/m25/release"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" -j5
python3 -B tests/check_version.py "$B" 3.2.0
bash tests/ci.sh "$B"
kpsewhich listofitems.sty
cmake --build "$B" --target docs
python3 -B tests/check_docs.py "$B"
make -C "$B/docs/latex" LATEX_CMD="pdflatex -interaction=nonstopmode -halt-on-error"
pdftotext -f 1 -l 1 "$B/docs/latex/refman.pdf" -
```

Linux CI and all five version and help checks passed. The build retained
warnings about the header guard in `sizehistPrint.h` and the unused
`remove_if` result in `deleteVectorPointers.cpp`. The manual checks passed
with 218 HTML pages and 530 LaTeX reference targets. The 277-page PDF
showed 3.2.0. LaTeX reported duplicate labels and no undefined references.

For the [release example](RELEASE_NOTES_3.2.0.md), copy the CI fixture
`ci.*/ids/atoms` to `system.data` and `ci.*/ids/crossing` to `run.dump`
in a fresh directory. Put `$B/src` on PATH. Run the example and repeat
with `--per-frame` and a separate output file. Verified 40 mean rows and
80 individual rows with ten finite columns each. Components summed to
totals and means matched the two-frame arithmetic averages with relative
tolerance 1e-9 and absolute tolerance 1e-12. Logs and example files are
in `build/work/m25/`. M26 covers the isolated candidate regression.

## M26 Clean build and final regression testing

Tested the signed M25 commit `a0c87905e87e938d9c3daeb7c3d528433d1d48f1`
on Gentoo x86-64 with GCC 16.2.1, CMake 4.3.6, Python 3.14.10, SciPy
1.18.0, Doxygen 1.16.1 and TeX Live 2026. The clone had no object
alternates, prior build or datafiles and stayed clean.

```bash
D=$PWD/build/work/m26
mkdir "$D"
git clone --no-local --single-branch --branch master . "$D/source"
B=$D/source/build
(
  cd "$D/source" || exit 1
  git switch --detach a0c87905e87e938d9c3daeb7c3d528433d1d48f1
  git fsck --no-dangling
  cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
  cmake --build "$B" -j5
  python3 -B tests/check_version.py "$B" 3.2.0
  bash tests/ci.sh "$B"
  kpsewhich listofitems.sty
  cmake --build "$B" --target docs
  python3 -B tests/check_docs.py "$B"
  make -C "$B/docs/latex" LATEX_CMD="pdflatex -interaction=nonstopmode -halt-on-error"
  git status --short
)
```

Linux CI passed, including 30 archive members, linkage and shared state
for all five tools. All version and help checks passed. Doxygen logged
no errors or warnings. Checked 218 HTML pages, 530 LaTeX targets and
the 277-page PDF with 3.2.0 on its cover. The [M25 warnings](#m25-version-and-release-documentation)
persisted without undefined references. See `build.log`, `ci.log`,
`docs.log` and `pdf.log` in `build/work/m26/`.

### Comparisons with 3.1.0

From the original checkout, the local drivers used the [M21 fixtures](#external-comparisons)
and build at signed `v3.1.0` (`b2170c6`), plus the M24 reference outputs.
Keep each run in a fresh directory. The logs share the driver names.

- `python3 -B "$D/replay.py"` ran BigTest with `--all` and one and four
  workers. Sorted bond identities with lengths, angles and duplicates
  matched within each molecule source (4,793 TraceHBonds rows for each
  source, 4,539 Legacy rows with ranges). Seeded PIB FreeVolume matched
  for all three sources with 736 and 762 hits in 10,000 draws per frame.
- `python3 -B "$D/compare.py"` matched neighbor and lifetime files exactly.
  Chain files matched after ignoring only the scheduling marker
  `# Current Element` as in the ARC comparison. All 60 CI probe JSON
  files matched M24's 3.1.0 reference byte for byte.
- `python3 -B "$D/maps.py"` matched 36 MolAssign map, data and dump
  files against M21 across full and subset exports for both fixtures and
  all three sources. All 12 map readbacks matched. Inputs were unchanged.
- The first reader audit could not find the external ARC fixture in
  the isolated clone. Reran the identical script from the original tree
  with the isolated binaries and a fresh output directory. All 86 records
  matched M24's 3.1.0 reference after normalizing fixture paths, including
  legacy success exits on reader errors. See `candidate-retry/results.tsv`.

### PairDist release checks

Use the [PD10 strict C11 reference](#reference-build-and-boundary-diagnosis)
from the original checkout.

```bash
DEBYER=$PWD/build/work/pd10/strict/debyer
python3 -B "$D/source/tests/compare_debyer.py" "$B/src/PairDist" "$DEBYER" datafiles "$D/full"
python3 -B "$D/source/tests/compare_debyer.py" "$B/src/PairDist" "$DEBYER" datafiles "$D/filtered" --exclude-types 2
```

All four snapshots passed both selections at [PD10 tolerances](#pd10-independent-pairdist-validation).
Independent neighbor counts matched exactly. Molecular components and
212 type tables passed. Debyer totals agreed after midpoint conversion
(`full.log`, `filtered.log`). The local `python3 -B "$D/workers.py"`
repeated both selections with range files, `--type-partials --bin-width
0.125 --rmax 4`, with and without `--per-frame`. All eight comparisons
gave byte-identical stdout with one and four workers (`workers.log`).
Reused [PD12 timings](#pd12-pairdist-worker-scaling) because only PairDist
help changed under `src/` since the timed revision. No new timings were taken.

## M27 Publication audit

GitHub advertised four branches and three annotated tags. All branch
tips, tag objects and peeled commits matched local tracking refs and
tags. GitHub master at `c0888a7569514f264e1dcffe02568bd5bd041303` is
an ancestor of the [M26-tested candidate](#m26-clean-build-and-final-regression-testing)
`a0c87905e87e938d9c3daeb7c3d528433d1d48f1`. Its isolated clone remained
clean. The proposed tag `v3.2.0` was absent locally and remotely.

Local master at `acf42826b7e9b2831f26fb82cbcc418a741a1a90` adds only
the M26 report in PROJECT_STATUS.md, TASKS.md and TESTING.md. Sources,
build files, tests and [release notes](RELEASE_NOTES_3.2.0.md) match the
tested commit.

- Verified all 28 outgoing commits with `git verify-commit --raw`,
  including four merges. One signing key and one author and committer
  identity were used. The address already appears in public history.
  Git object integrity and whitespace checks passed.
- Scanned `git rev-list --objects acf4282 ^c0888a7` with
  `git cat-file --batch` and compared each recursive tree to the base.
  Reviewed commit text, 82 trees and 179 distinct file revisions.
  All 37 changed paths remained in the final tree (17 added, 20 modified).
  All were regular non-executable text. The largest revision was
  TESTING.md at 249,240 bytes.
- No suspected secrets, private paths, datasets or binaries surfaced.
  Reviewed matches included safety guidance, disabled credential
  persistence, public URLs, Git IDs, the pinned checkout action and
  three documented SHA-256 digests. Gitleaks and TruffleHog were
  unavailable. Pattern and entropy checks can miss unfamiliar secrets.
- Local evidence in `build/work/m27/` includes `audit.py`, `final.log`,
  `signatures.log` and `archives.log`. The M26 archive matched its
  original and all 92 manifest entries passed.

Refresh the audit in M28 to include the audit report and release tag.

After approval, created the local GPG-signed annotated tag `v3.2.0`
with object ID `ab320b1ece79badbb9efa1587b7ecf00a28d8f27`.
Both `git verify-tag v3.2.0` and `git verify-commit a0c8790` passed.
`git rev-parse 'refs/tags/v3.2.0^{commit}'` returned the exact M26-tested
commit `a0c87905e87e938d9c3daeb7c3d528433d1d48f1`.

## M28 Publication audit

| Ref | GitHub at audit | Reviewed local object |
| --- | --- | --- |
| `refs/heads/master` | `c0888a7569514f264e1dcffe02568bd5bd041303` | `5fe04479ae9c19a452bca75237dcb6c410b9df32` |
| `refs/tags/v3.2.0` | Absent | `ab320b1ece79badbb9efa1587b7ecf00a28d8f27` |

The branch update is a fast-forward. All 30 outgoing commit signatures
and the tag signature verified. The tag resolves to the [M26-tested
commit](#m26-clean-build-and-final-regression-testing)
`a0c87905e87e938d9c3daeb7c3d528433d1d48f1`. Only PROJECT_STATUS.md,
TASKS.md and TESTING.md changed since that commit. The release notes
are identical.

Repeated the [M27 checks](#m27-publication-audit) over both reviewed
objects excluding GitHub master. Scanned 185 file revisions, 84 trees,
30 commits and the annotated tag. All 37 paths contained regular text
files. No suspected secrets, private paths, datasets or binaries surfaced.
The same pattern and entropy limitations apply. Git integrity and
whitespace checks passed. The M27 archive matched the original and
all 93 manifest entries passed.

Evidence in `build/work/m28/` includes `audit.refs`, `audit.py`,
`final.log`, `signatures.log` and `archives.log`. Keep this report on
`docs/m28-publication` outside the reviewed refs during publication.

The approved atomic dry run proposed only a fast-forward from `c0888a7`
to `5fe0447` and a new `v3.2.0` tag. Both GitHub listings
(`before-dry.refs` and `after-dry.refs`) matched `audit.refs` byte for
byte. See `dry-run.log` for the proposed updates.

```bash
git push --dry-run --atomic --porcelain --no-follow-tags --recurse-submodules=no origin \
  refs/heads/master:refs/heads/master refs/tags/v3.2.0:refs/tags/v3.2.0
```

## M28 Atomic push and hosted CI

The approved atomic push updated only `master` and `v3.2.0`. GitHub
reported the audited branch and tag objects and the expected peeled
commit. All other advertised refs were unchanged. See `prepush.refs`,
`push.log` and `postpush.refs` in `build/work/m28/`.

Both [master CI](https://github.com/olsonbg/TraceHBonds/actions/runs/51780940934)
and [tag CI](https://github.com/olsonbg/TraceHBonds/actions/runs/51780940264)
passed the build, CLI, TraceCore and calculation steps. Both failed
in `tests/check_docs.py` after Doxygen 1.9.8 generated the manuals.
The checker reported `classperiodic_1_1PeriodicGrid.html missing anchor #nested-classes`
across 217 HTML pages and 535 LaTeX targets. Neither run reached PDF
compilation. The local M26 check passed with Doxygen 1.16.1. Reproduce
with the hosted version before attributing the failure to a specific cause.
See `job-160080006478.log` and `job-160080002946.log` in the same directory.

The signed Doxygen fix `637d55027ec3d1e9bd34957c2e9ca6cc3f0e0750`
fast-forwarded local and GitHub `master` from `5fe0447`. The follow-up
push changed only that branch. The tag object and peeled commit still
match the audit table. The [new master run](https://github.com/olsonbg/TraceHBonds/actions/runs/51783723893)
passed all steps, including the manual checks. The original tag run
remains failed. The fix is absent from the tagged sources.

See `build/work/m28/` for `fix-audit.log`, `fix-before.refs`,
`fix-push.log`, `fix-after.refs`, `fix-job.json` and `fix-run.json`.
The local Doxygen archive matched its original. All 94 checksum
entries passed.

## M28 Release verification

GitHub published [TraceHBonds 3.2.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v3.2.0)
at 2026-12-25 12:31:36 UTC. Verified the signatures on the existing
`v3.2.0` tag and commit `a0c87905e87e938d9c3daeb7c3d528433d1d48f1`.
All remote heads and tags matched before and after publication.

The public release page and API returned HTTP 200. The release was
neither a draft nor a prerelease and had no uploaded assets. The API
body matched `RELEASE_NOTES_3.2.0.md` byte for byte. Both Debyer links
resolved, including the direct-space section anchor.

Compared each archive path and Git blob ID with the tagged tree.
Both [ZIP](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v3.2.0.zip)
and [tar.gz](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v3.2.0.tar.gz)
matched all 159 files without extras. Seven public tagged documents
also matched byte for byte. The archives retain the original
[manual link issue](#m28-atomic-push-and-hosted-ci).

Local evidence is in `build/work/m28/release/`, including `metadata.json`,
`verify.py`, `verify.log`, `before.refs` and `after.refs`.

## R21 Compiler warning investigation

At `c8cdac8`, a fresh Release build with GCC 16.2.1 produced nine compiler
warnings at two locations. All five executables built and Linux CI passed
without further compiler warnings. CMake 4.3.6 separately reported a
CMP0167 developer warning for Boost discovery at `src/CMakeLists.txt:46`.

From the root, choose a fresh directory D. The original logs and probes
are in `build/work/r21/`. Use Bash and stop on build or test failure.

```bash
D=$(mktemp -d "$PWD/build/work/r21.XXXXXX")
B="$D/release"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release >"$D/config.log" 2>&1
cmake --build "$B" -j5 >"$D/build.log" 2>&1
bash tests/ci.sh "$B" >"$D/ci.log" 2>&1
grep -i warning "$D"/{config,build,ci}.log
flags=(-Wall -Wextra -DPTHREADS -Isrc -I"$B")
printf '#include "sizehistPrint.h"\n%.0s' 1 2 >"$D/twice.cpp"
c++ "${flags[@]}" -fsyntax-only "$D/twice.cpp"
c++ "${flags[@]}" -E -P "$D/twice.cpp" >"$D/twice.ii"
grep -c '^void PrintHistogramChain(' "$D/twice.ii"
```

### Header guard

Both `Histograms.cpp` and `sizehistPrint.cpp` triggered `-Wheader-guard`.
`src/sizehistPrint.h:5` tests `_sizehistPrint_h` but defines
`sizehistPrint_h`. The probe compiled, yet each histogram declaration
appeared twice. Repeated declarations are legal here. A future definition
could cause a redefinition error. Use the existing defined name in the
test and require one declaration after preprocessing plus a warning-free
syntax check. Compilation alone misses this defect.

### Pointer ownership

All seven explicit instantiations at `src/deleteVectorPointers.cpp:14`
triggered `-Wunused-result`. The predicate deletes each pointee and
always returns true. The returned logical end is the copy's beginning.
Ignoring it does not skip deletion. The copy costs space proportional
to the pointer count and leaves the original vector unchanged, contrary
to the comment in `src/TraceHBonds.h`.

For a standalone probe, include the implementation once to instantiate
the actual template for a counted object. Compile with
`c++ "${flags[@]}" -O3 "$D/cleanup.cpp" -o "$D/cleanup"` and run it with
assertions enabled. The local probe in `probes/cleanup.cpp` used this code.

```cpp
#include "deleteVectorPointers.cpp"
#include <cassert>
#include <cstdio>
static int destroyed[2];
struct Item {
    int id;
    ~Item() { ++destroyed[id]; }
};
int main() {
    std::vector<Item*> v;
    DeleteVectorPointers(v);
    assert(v.empty());
    v = {new Item{0}, nullptr, new Item{1}};
    DeleteVectorPointers(v);
    assert(destroyed[0]==1 && destroyed[1]==1);
    assert(v.size()==3);
    std::printf("destructors %d %d, size %zu\n",destroyed[0],destroyed[1],v.size());
    v.clear();
}
```

The two destructors each ran once. The caller still had three slots.
Never dereference the stale pointers or pass the uncleared vector back
for deletion. Each non-null entry must own a distinct allocation.

Reviewed 31 calls in production and six in tests. No subsequent use of
a deleted pointee was found in these paths.

- `src/ReadLAMMPS.cpp` owns temporary `AtomTypes` in `ReadLAMMPSData`
  and `MoleculeDefs` in `ReadLAMMPSConnections`. Atom force-field strings
  and membership values are copied. Both temporary vectors go out of
  scope after cleanup, including on parse failures.
- In `src/TraceHBonds.cpp`, `collectFrames` transfers hydrogen bonds to
  `hb`. `RemoveDuplicates` deletes marked bonds and removes their slots
  before iterator reconstruction. `Trace` in `src/Trace.cpp` transfers
  chain wrappers to `HBStrings`. They borrow bonds. After worker completion
  `postprocessHydrogenBonds` deletes and clears the wrappers. `doArcFile`
  deletes remaining bonds, molecules, atoms and hydrogen bonds on the
  normal path, including reader failure. Setup and radii failures release
  topology and return. Atom indices, selections and connectivity borrow
  pointers and do not delete them.
- The mains in `src/molAssignMain.cpp` and `src/pairDistMain.cpp` release
  topology after processing. MolAssign's final map write uses numeric IDs.
  Neither main nor `tests/lammps_frames.cpp` or `tests/lammps_molecules.cpp`
  reads deleted objects before returning.

### Separate legacy leak

`ValidateCommandLine` allows TraceHBondsLegacy to load topology without
selecting a calculation. The early return in `doArcFile` at
`src/TraceHBonds.cpp:373` frees only atoms. It never calls the helper
for bonds or molecules. This occurs even with complete molecule assignments.

Use the fresh CI fixture and run these cases in separate directories on
Linux with GCC LeakSanitizer available. Run each independently to capture
the expected nonzero sanitizer result.

```bash
ids=("$B"/ci.*/ids)
args=(-i "$ids/atoms" -t "$ids/valid" -m "$ids/mol" -H hydrogen -A acceptor
      -r 2.5 -a 90 -p HBonds -s .dat)
mkdir "$D/none" "$D/list"
(cd "$D/none" && SLURM_CPUS_PER_TASK=1 LD_PRELOAD=$(c++ -print-file-name=liblsan.so) \
  "$B/src/TraceHBondsLegacy" "${args[@]}")
(cd "$D/list" && SLURM_CPUS_PER_TASK=1 LD_PRELOAD=$(c++ -print-file-name=liblsan.so) \
  "$B/src/TraceHBondsLegacy" "${args[@]}" --list)
```

The ordinary no-mode run returned 0. The initial sandbox blocked process
inspection in both probes. Those fatal errors are retained in `probes/none`
and `probes/list`. With process inspection available, `probes/lsan-none`
reported 304 bytes in eight allocations, including three molecules,
one bond and vector storage (exit 23). `probes/lsan-list` wrote one bond
and exited 0 without a leak report. Counts apply to this fixture and build.

### Proposed cleanup checks

- Replace the copied-vector predicate with a loop over an owning vector
  by reference, then clear it. Update both headers, explicit instantiations
  and redundant caller clears together. Keep duplicate filtering separate.
  Require an empty vector after cleanup, repeat cleanup safely and check
  destructor counts, null entries and all seven types. Run Linux CI and
  sanitizer checks on successful and malformed inputs.
- Independently release bonds and molecules before atoms on the legacy
  early return. Repeat both leak probes and verify unchanged ordinary
  exit status and list output. Neither fix requires suppressing diagnostics.

## R21a Histogram header guard

Run `bash tests/ci.sh "$B"` after a fresh Release build. The script
includes `src/sizehistPrint.h` twice and checks syntax with warnings
treated as errors for this probe only. It preprocesses the same file
and requires one declaration each of `PrintHistogramChain` and
`PrintHistogramMolecules`. Check the build log for guard warnings too.

The [R21 probe](#header-guard) reproduced two declarations per function
on `a154a08`. The new test rejected that header at the syntax check.
A disposable copy without a guard passed syntax but failed the count.
With `TRACEHBONDS_SIZEHISTPRINT_H`, GCC 16.2.1 and Clang 23.1.6 both
passed the probe without warnings and produced one declaration each.

The GCC Release build produced all five executables without header guard
warnings. Linux CI passed. Seven ignored-result warnings remain for R21b and the CMake
CMP0167 warning remains for R21d. All 24 numbered histogram files from
the sparse LAMMPS tests matched R21 byte for byte across TraceHBonds
and TraceHBondsLegacy, with one and four workers.

See `build/work/r21a/` for logs, preprocessed files and the `negative`
and `unguarded` controls. The R21 baseline archive matched the originals.
All 95 entries in `build/archives/SHA256SUMS` passed verification.

## R21b Pointer cleanup

Run `bash tests/ci.sh "$B"` after a fresh Release build. The
[cleanup test](tests/pointer_cleanup.cpp) links TraceCore and exercises
all seven instantiations with empty vectors, two objects, a null slot
and repeated cleanup. The vector must be empty after each call. The
test failed as expected against R21a at the first populated vector.

Repeat the [R21 destructor probe](#pointer-ownership) with `assert(v.empty())`
in place of the size check. Replace the final clear with another cleanup
call and recheck both counts and emptiness. The two counts stayed at one
and the vector size was zero in both optimized and sanitizer runs.
Only pass distinct owned objects after their borrowers finish.

GCC 16.2.1 built all five Release executables without compiler warnings.
Linux CI passed. All 40 `HBonds*.dat` files under `ci.*/ids/` matched
R21a byte for byte with one and four workers across TraceHBonds and
TraceHBondsLegacy. The CMake CMP0167 warning remains for R21d.

### Sanitizer checks

Use a fresh directory D on Linux with process inspection available for
LeakSanitizer. Run from the repository root with assertions enabled in
the standalone tests.

```bash
B="$D/asan"
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O1 -g1 -fno-lto -fsanitize=address -fno-omit-frame-pointer"
cmake --build "$B" -j2
c++ -fsanitize=address -fno-omit-frame-pointer -g1 -O1 -DPTHREADS -Isrc -I"$B" \
  tests/pointer_cleanup.cpp "$B/src/libTraceCore.a" -pthread \
  -lboost_iostreams -lbz2 -llzma -lz -o "$D/asan-cleanup"
export ASAN_OPTIONS=detect_leaks=1:halt_on_error=1:exitcode=99
"$D/asan-cleanup"
python3 -B tests/check_lammps_ids.py "$B" "$D/ids"
python3 -B tests/check_pairdist_frames.py "$B/src/PairDist" "$D/ids" "$D/frames"
python3 -B tests/check_reader_locations.py "$B" "$D/ids" "$D/locations"
```

The cleanup, LAMMPS, PairDist and 18 reader location cases passed with
no sanitizer reports. The location cases require the external R17 fixture.
MolAssign also exported the sparse map and rejected a malformed second
range and an unknown bond endpoint without producing maps. These checks
exclude the [legacy early return](#separate-legacy-leak) scheduled for R21c.

With these sanitizer flags GCC warned that `NewMolecule` might be
uninitialized at `src/ReadCarMdf.cpp:185`. Compiling the same translation
unit from `f948c80` reproduced it. The error path requires an active
molecule and the name parse failure returns before processing atom rows.
No MDF code changed.

### Local evidence

See `build/work/r21b/` for the build logs, `counted.cpp`, `sanitizers.sh`,
`checked/`, `locations/` and `baseline/`. The initial documentation build
mixed TeX installations and failed to render formulas. With TeX Live 2026
first on PATH, the fresh manual check passed for 220 HTML pages and 531
LaTeX targets. The R21a archive matched its originals and all 96 checksum
entries passed.

## R21c Legacy topology leak

Linux CI runs `tests/check_legacy_cleanup.sh` with the sparse topology
from `check_lammps_ids.py`. The legacy command loads the bond and returns
0 both without a calculation and with `--list`. Only the latter writes
the expected one-bond list. To repeat the [original probes](#separate-legacy-leak)
with GCC LeakSanitizer and process inspection available, use a fresh
Release build B after one Linux CI run.

```bash
ids=("$B"/ci.*/ids)
lsan=$(c++ -print-file-name=liblsan.so)
test -f "$lsan" && LEGACY_LSAN="$lsan" bash tests/check_legacy_cleanup.sh \
  "$B" "$ids" "$(mktemp -d "$B/lsan.XXXXXX")/runs"
```

R21b (`fef053a`) leaked 304 bytes in eight allocations without a
calculation. Both R21c probes exited 0 with empty stderr. The private
`releaseTopology` helper releases bonds, molecules and atoms in order.
It runs at the original cleanup sites, after all borrowed work finishes
if jobs were dispatched.

The fresh Release build and Linux CI passed. CMP0167 remains for R21d.
Ordinary stdout, stderr, files and exit status matched R21b for both
legacy probes, an unknown trajectory atom (legacy 0, TraceHBonds 1),
a malformed molecule range (TraceHBonds 1) and a missing radius
(FreeVolume 1). All 40 hydrogen-bond data files from the one- and
four-worker sparse tests matched byte for byte.

See `build/work/r21c/` for `control.log`, `lsan/`, `final-ci.log`, and
`checked.log`. The initial comparison stopped on a fixture and directory
name collision. The rerun used separate output directories. All 97
archive checksums passed, including the new R21b archive.

## R21d Boost discovery

Use fresh Unix Makefiles builds. The first should find BoostConfig.cmake.
For the second, hide every spelling of its directory, including symlink
aliases. Adjust the paths below for the local installation. Check both
cache entries because an overlooked alias can select the package twice.

```bash
set -e
D=$(mktemp -d "$PWD/build/work/boost.XXXXXX")
ignore=/usr/lib64/cmake/Boost-1.91.0
ignore="$ignore;/lib64/cmake/Boost-1.91.0;/usr/lib/cmake/Boost-1.91.0;/lib/cmake/Boost-1.91.0"
for mode in package module; do
    B="$D/$mode"
    mkdir "$B"
    options=()
    if [[ $mode == module ]]; then options+=("-DCMAKE_IGNORE_PATH=$ignore"); fi
    (cd "$B" && cmake -DCMAKE_BUILD_TYPE=Release "${options[@]}" "$OLDPWD") >"$B-config.log" 2>&1
    grep '^Boost_DIR:' "$B/CMakeCache.txt"
    cmake --build "$B" -- -j3 >"$B-build.log" 2>&1
    bash tests/ci.sh "$B" >"$B-ci.log" 2>&1
done
```

Expect a directory in package mode and `Boost_DIR-NOTFOUND` in module
mode. Inspect the logs for compiler warnings and CMP0167. The Linux
archive check verifies Boost.Iostreams on all five executable link lines.
A copied link line with that dependency removed failed as expected.
The LAMMPS and MolAssign checks include gzip, bzip2 and xz input.

CMake 3.10.3 with Boost 1.91 reported the libraries but omitted component
targets when forced through FindBoost. The initial generation failed.
The fallback now wraps the module's include directories and libraries
only when the component target is absent. The old module still warns
about the newer Boost version. CMake 3.10.3 also omits the cached project
version, so the first CI attempt failed its version check. CI now reads
the generated header when that cache entry is absent.

All five fresh Release builds passed Linux CI. Local CMake 4.3.6 and
3.10.3 each tested both paths with GCC 16.2.1 and Boost 1.91. Ubuntu 24.04
tested the package with CMake 3.28.3, GCC 13.3 and Boost 1.83. Both local
4.3.6 builds had zero compiler warnings and no CMP0167 warning.

Across four local runs, 159 of 160 sparse hydrogen-bond files matched
R21c byte for byte. The 3.10.3 module run wrote the four-worker crossing
list in reverse frame order. Sorting complete rows preserved duplicates
and confirmed identical results. See `build/work/r21d/` for `final*`,
`old-*`, `ubuntu.log`, `negative.log` and `results.log`. All 98 local
archive checksums passed, including the R21c archive.

## R23 Frame selection

Run `bash tests/ci.sh "$B"` on a fresh Release build. The suite compares
10,000 small unions against explicit enumeration in
[frame_selection.cpp](tests/frame_selection.cpp) and checks interleaved
ranges through the maximum representable position. It also runs the
[analysis checks](tests/check_analysis_frames.py) with one and four workers.
To compare defaults with an earlier build, set `RUN` to the CI output
directory, `OLD` to the prior build and `OUT` to a new directory.

```bash
python3 -B tests/check_analysis_frames.py "$B" "$RUN" "$OUT" "$OLD"
```

The seven-frame fixtures cover LAMMPS and ARC, skipped malformed rows,
truncated gzip streams, unavailable positions, overlapping strides,
nonzero lifetime origins and an empty first selected frame. Compare seeded
FreeVolume summaries by frame and pocket files byte for byte. Compare
histograms with a shortened trajectory because counts span the selection.
The existing six-frame lifetime unit forces out-of-order completion.

Local R23 checks used R21d as the binary reference because R22 changed
only documentation. See `build/work/r23/`. The initial comparisons in
`check1` and `check2` exposed selection-wide histogram counts and
interleaved pocket messages. Extract complete frame summaries even when
other workers print on the same line. The revised comparison passed.
Reader errors, reader locations, 160 malformed ARC cases and CLI comparisons
passed. After two comment fixes, Doxygen reported no warnings and the
manual check covered 225 HTML pages and 544 LaTeX targets.

The fresh Release build was warning-free. Linux CI and the separate
R21d comparison passed in `final` and `final-baseline`.

## FV17 Trajectory JSON

Run `bash tests/ci.sh "$B"` after a fresh Release build. To repeat the
[trajectory test](tests/check_volume_json.py) using the seed shim and
fixtures in that CI run, set `RUN` to its output directory and `OUT` to
a fresh directory.

```bash
python3 -B tests/check_volume_json.py "$B" "$RUN/probes" "$OUT"
```

Compare arrays by one-based frame ID with one and four workers. Check
all frames and overlapping selections, stdout counts, zero hits, both
stopping rules and capped and converged pocket files. Reject existing
paths and missing parents. A child file size limit forces a write failure.
A missing requested frame and a malformed tail exercise cleanup after
jobs have started. No failure should publish a new destination.

Local evidence is in `build/work/fv17/`. The first build rejected const
access to Point coordinates. The serializer now uses the existing accessors.
The first full run with the new test passed JSON checks but found a
completion-order difference in two ARC histogram comments. See
`final-ci.log`. As in check_arc.py, ignore only the numeric Current Element
comment when comparing size histograms. Twelve R23 comparisons then passed,
as did the fresh warning-free Release build, full suite in `retry-ci.log`,
CLI comparisons and Doxygen checks (229 HTML pages and 552 LaTeX targets).

## FV18 Compressed trajectory JSON

Run `bash tests/ci.sh "$B"` on a fresh Release build with zlib, BZip2 and
LibLZMA. The [FV17 command](#fv17-trajectory-json) now checks gzip, bzip2
and XZ with Python's independent readers. Compare complete objects by
frame ID at one and four workers. Exercise selection, zero hits, capped
and converged cells, pockets, existing paths, unavailable frames and
malformed tails. A child file size limit tests buffered close failure
and a larger pocket run forces short writes during filter output.
No failed run may publish the destination or leave private storage.

The warning-free Release build, Linux CI and FV17 CLI and frame comparisons
passed. Doxygen emitted no warnings and the manual checker verified 230
HTML pages and 553 LaTeX targets. The expanded short
write test also passed separately in `build/work/fv18/test2`. With CMake
package discovery disabled for ZLIB, BZip2 and LibLZMA, plain JSON still
worked. Each compressed suffix returned 1 with the missing codec identified
and no destination. See `build/work/fv18/no-codecs` and `disabled`.

### Two-frame PIB comparison

Run the Release binary with four workers and the CI seed shim (seed 2).
Use `datafiles/PIB/4000000-final.data`, `molecules.txt` and
`dump-000000-2timesteps.lammpstrj.gz` from that directory, plus
`examples/PIB.radii`. Use the default probe and stopping rule. Vary the
`--json` suffix, then repeat with `--analyze-pockets`. Run each case three
times, rotating format order. Report median file bytes and elapsed seconds
including input, calculation, compression and close.

| Format | Cell bytes | Cell seconds | Pocket bytes | Pocket seconds |
|---|---:|---:|---:|---:|
| Plain | 657 | 0.245 | 4,876,342 | 1.729 |
| gzip | 240 | 0.253 | 1,255,860 | 1.849 |
| bzip2 | 291 | 0.263 | 859,535 | 1.907 |
| XZ | 292 | 0.245 | 1,148,120 | 2.194 |

All 24 results matched plain JSON by source frame, with no exclusions.
Plain cells and pockets matched the FV17 size trial. CI ran concurrently,
so treat small elapsed differences as indicative. The local driver and
trial records are `build/work/fv18/bench.py`, `timing.log` and `timing/`.

## FV19 Zstd JSON output

Install the Zstd development library, Boost.Iostreams with Zstd support
and the `zstd` command for independent decoding. Run [Linux CI](#m16-linux-ci)
and confirm `TRACE_ZSTD:INTERNAL=ON` in `CMakeCache.txt`. Repeat the
[JSON test](#fv17-trajectory-json) with a second Release build configured
with `-DENABLE_ZSTD=OFF`, reusing the first run's probes. The disabled
build must reject `.zst` with exit 1 and no output while preserving all
other formats. The enabled build must pass the [FV18 checks](#fv18-compressed-trajectory-json)
including independent decompression and short writes.

Both builds were warning-free. Linux CI, the disabled test and the FV18
CLI and frame comparisons passed. CMake 3.10.3 also detected Zstd. A
separate configure with an invalid library path disabled the codec.
The first manual run used mismatched TeX tools and missed ten formula
images. A fresh run with matching TeX Live 2026 tools passed without
warnings (230 HTML pages and 553 LaTeX targets). See `build/work/fv19/`,
including `docs.log` and `docs2.log`.

Repeat the [two-frame PIB comparison](#two-frame-pib-comparison) with
Zstd at its default level. Each row reports medians of three four-worker
runs per mode. All 30 outputs matched FV18 plain JSON by source frame.

| Format | Cell bytes | Cell seconds | Pocket bytes | Pocket seconds |
|---|---:|---:|---:|---:|
| Plain | 657 | 0.238 | 4,876,342 | 1.704 |
| gzip | 240 | 0.236 | 1,255,860 | 1.777 |
| bzip2 | 291 | 0.236 | 859,535 | 1.862 |
| XZ | 292 | 0.236 | 1,148,120 | 2.023 |
| Zstd | 237 | 0.244 | 1,321,695 | 1.697 |

Zstd saved 73% of pocket bytes. The final trial overlapped CI startup,
so small timing differences are inconclusive. No runs were excluded.
See `build/work/fv19/bench.py`, `timing.log` and `timing/`.

## R26 Shared Zstd input

Use the [FV19 dependencies](#fv19-zstd-json-output) and run
[Linux CI](#m16-linux-ci). Set `B` to the Release build, `RUN` to its
CI output directory and `OUT` to a fresh directory. Repeat with a second
build configured with `-DENABLE_ZSTD=OFF`, reusing the first run's fixtures.

```bash
python3 -B tests/check_zstd_input.py "$B" "$RUN" "$OUT"
```

Compare plain and signature-detected LAMMPS inputs across all five tools at
one and four workers. Check ARC, CAR and MDF, multiple compressed members
split inside a row, buffer refills, no final newline, corrupt checksums,
truncated headers, blocks and trailers, and trailing garbage. A missing
trailer after two complete frames must drain both jobs, report file line 25
and withhold combined JSON. A disabled build must identify unsupported
Zstd input. When linking probes directly to the static archive, add
`-lzstd` if `TRACE_ZSTD:INTERNAL=ON` in the build's `CMakeCache.txt`.

The fresh Release build was warning-free. The initial anonymous filter
type triggered a GCC warning in Boost's unused output adapter under LTO.
The named TraceCore filter resolved it without disabling diagnostics.
The first test drafts rejected expected sample warnings and PairDist
topology counts on stderr. The corrected tests passed with and without
Zstd. Linux CI, [reader checks](#r17-reader-errors), 86 status cases,
160 malformed CAR/ARC checks and FV19 CLI and frame comparisons passed.
The manual check verified 249 HTML pages and 556 LaTeX targets.

Using the [two-frame PIB fixture](#two-frame-pib-comparison), compress
the data, ranges and decompressed dump separately with `zstd`. Run four
workers with seed 2, `--analyze-pockets` and `--json pockets.json.zst`.
Both decompressed objects matched FV19 plain output by frame ID.
See `build/work/r26/` for `final-build.log`, `ci.log`, `reader.log`,
`audit/results.tsv`, `test6/`, `test7/`, `docs.log` and `pib/`.

## R24 Molecule source validation

Run [Linux CI](#m16-linux-ci) on a fresh Release build. Set `B` to that
build directory and `P` to the R26 Release build. Compare the same
argument vectors in an empty working directory with identical program names.

```bash
python3 -B tests/check_molecule_sources.py "$B" "$P"
```

All 77 cases matched in exit code, stdout and stderr across the five
programs after normalizing the help compilation timestamp. Missing, empty,
repeated and conflicting choices preserve the original diagnostic order.
The legacy test in `check_molecule_ids.py` also compares histogram files
after an empty filename followed by a valid `--molecule` option.

The first CI run caught a sampling warning splitting the LAMMPS filename
from its error prefix in `release/ci.BhMjyd/zstd/garbage-FreeVolume-4`.
Repeat that corrupt dump with four workers, seed preload, a 17-sample
limit and JSON output. Require status 1, no JSON and separate decoder and
reader lines including frame 3, frame line 1 and file line 25. R26 split
messages in 16 of 300 runs. The first candidate launch overlapped linking
and failed to start. After linking, all 300 candidate runs passed.
See `build/work/r24/` for `ci.log`, `stress.py`, `stress.log` and `repeat.log`.

The final warning-free Release build passed Linux CI, including MolAssign,
PairDist frame selection, FreeVolume CLI exclusions and Zstd failures.
Reader locations, 86 exit-status cases, CLI and selected-frame comparisons
against R26 passed. Doxygen checks covered 251 HTML pages and 562 LaTeX
reference targets. See `final-build.log`, `final-ci.log`, `reader.log`,
`audit/results.tsv` and `docs.log` under the same directory.

## R25 Topology cleanup

Run [Linux CI](#m16-linux-ci) and both [legacy leak probes](#r21c-legacy-topology-leak)
on a fresh Release build. The pointer test now exercises partially populated
and complete topologies, null slots and repeated destruction. Verify that
all three owning vectors are empty. Keep borrowed selections out of this test.

Repeat the [R21b sanitizer checks](#sanitizer-checks) with process inspection
available. Add `-lzstd` to standalone link commands when enabled. Build
`pair_order` as in tests/ci.sh with the sanitizer flags in place of LTO.
With B set to the sanitizer build and W a fresh directory containing the
sanitizer ID fixtures and a link named `molecules` to the CI molecule fixtures,
run the following additional checks.

```bash
bash tests/check_legacy_cleanup.sh "$B" "$W/ids" "$W/legacy"
python3 -B tests/check_atom_radii.py "$B/src/FreeVolume" "$W/maps"
python3 -B tests/check_pair_workers.py "$B/src/PairDist" "$D/pair_order" "$W/ids" "$W/workers"
python3 -B tests/check_molassign.py "$B" "$W"
```

Sandbox tracing prevented LeakSanitizer from starting its inspection in
the first legacy and pointer probes. With process inspection available,
both legacy probes and all five tools passed AddressSanitizer and leak
checks on valid and malformed inputs. Cases included failure in ARC frame
two, missing radii, a PairDist reader failure after seven queued frames,
and MolAssign map byte comparisons after cleanup. The sanitizer build
repeated the [R21b warning](#sanitizer-checks) in unchanged ReadCarMdf.cpp.

The warning-free Release build passed Linux CI. CLI, worker, molecule
source and selected-frame comparisons matched R24. Manual validation
covered 251 HTML pages and 564 LaTeX targets. See `build/work/r25/`
for `ci.log`, `compare.log`, `lsan-repeat/`, `asan-build.log`,
`checks.xhUy96/` and `docs.log`.

## UX01 TraceHBonds argument validation

Run the [R23 analysis checks](#r23-frame-selection) with the pre-UX01 build
as `OLD` after Linux CI. The [driver](tests/check_analysis_frames.py)
checks each invalid command for status 1, an actionable diagnostic,
no worker startup message and no output files. It tests both readers at
one and four workers. Invalid numeric tokens precede valid cutoffs to
ensure later options cannot mask a malformed value.

Release CI passed. After reorganizing the test helper, the first comparison
stopped on a Python indentation error before launching any executable.
The corrected driver passed all 96 rejection cases. Long options with
0 and 179.99 degrees selected list labels 1 and 4 for `--frames 2,5`.
Small positive cutoffs allowed legitimate zero-bond runs. Legacy retained
permissive parsing. Lifetime gap checks passed and default ARC, LAMMPS
and seeded FreeVolume comparisons matched the Release build of `ed7cd98`.
See `build/work/ux01/ci.log` and `build/work/ux01/comparison/`.

## UX02 Output failure reporting

Linux Release CI runs [check_analysis_output.py](tests/check_analysis_output.py)
after generating the LAMMPS ID fixtures. To repeat it with the CI output
directory in `RUN`, the build in `B` and a fresh path in `OUT`, run
`python3 -B tests/check_analysis_output.py "$B" "$RUN/ids" "$OUT"`.

- At one and four workers, missing or empty prefix and suffix arguments
  failed before startup. A missing parent and directories blocking each
  bond output failed with the affected path. Frame-specific diagnostics
  used the original positions. A valid empty frame omitted the list and
  returned 0. Legacy kept its historical status for the missing parent.
- A one-byte file limit forced buffered write failures. All six pocket
  failures were reported. With just frame 3 blocked, the other four
  selected frames completed. Redirecting cell output to `/dev/full`
  returned 1. CI also repeated the combined JSON publication checks.
- The initial test expected a frame field in individual JSON files.
  Those encode position in the filename. The corrected test checked the
  filenames and parsed sampling counts. Both attempts are under
  `build/work/ux02/` in `output/` and `output2/`.
- Release CI passed, including sampling, snapshots, groups and version
  checks. [Frame comparisons](#r23-frame-selection) matched UX01.
  Six-frame LAMMPS `--all --jsonall` comparisons matched all 19 files
  per executable and worker count for TraceHBonds and TraceHBondsLegacy
  after sorting list rows and ignoring worker-dependent chain indices.
  See `build/work/ux02/ci.log`, `compare/` and `TraceHBonds*/`.
- Both experimental FreeVolume drivers compiled with the new return type.
  The connectivity control and density driver version check passed.
  Production-scale density studies were outside this output change.

## UX03 Output collisions and partial results

Run `bash tests/ci.sh "$B"` after a fresh Release build. To repeat the
collision checks with the generated CI directory in `RUN` and a fresh
directory in `OUT`, use
`python3 -B tests/check_output_collisions.py "$B" "$RUN/ids" "$OUT"`.

- At one and four workers, TraceHBonds and FreeVolume preserved earlier
  results by default and on short writes. Explicit replacement produced
  a bond list, pocket JSON and a readable gzip trajectory. Abbreviated
  replacement, linked targets and input aliases failed. A malformed
  trajectory preserved the previous compressed file. Empty reruns flagged
  stale list, lifetime, histogram, structure, angle and length files.
- MolAssign rejected a conflict at each of three destinations, equivalent
  names and a missing parent before creating files. A 512-byte limit
  allowed the dump to finish and stopped the padded data rewrite. Both
  paths appeared in stderr and no map was created.
- Release CI passed, including version reporting, sampling and all four
  compression codecs. The expanded stale and malformed input cases passed
  separately. [Frame comparisons](#r23-frame-selection) matched UX02 on
  LAMMPS and ARC selection, lifetime origins and seeded pockets. See
  `build/work/ux03/ci.log`, `check3/` and `compare/`.

## UX04 Required filename arguments

Run `bash tests/ci.sh "$B"` after a fresh Release build. To repeat just the
argument checks, set `RUN` to the generated CI directory and `OUT` to a fresh
path, then run `python3 -B tests/check_filename_arguments.py "$B" "$RUN/ids" "$OUT"`.

- The UX03 binary accepted `--json --analyze-pockets` and wrote cell-only
  results to a file named `--analyze-pockets`. UX04 returned 1, identified
  `--json` and created no file. See `build/work/ux04/repro-ux03/` and
  `repro-ux04/` for the comparison.
- All four dedicated commands rejected recognized options supplied as
  separate filename arguments. Checks included input and output paths,
  TraceHBonds prefixes and suffixes, abbreviated options, short options
  and `--version`. The Legacy prefix case still accepted a literal switch.
- `--json results.json --analyze-pockets` included pockets in both frames.
  Quoted paths with spaces, gzip, explicit relative paths and attached
  values worked. An unrecognized double-dash filename remained valid.
- [Frame comparisons](#r23-frame-selection) matched UX03 for LAMMPS and ARC,
  lifetime origins and seeded pockets. See `build/work/ux04/compare/`.

## UX05 FreeVolume worker messages

Run `bash tests/ci.sh "$B"` after a fresh Release build. To compare against
UX04, set `RUN` to the CI output directory, `OUT` to a fresh directory and
`REF` to the UX04 build. Run
`python3 -B tests/check_volume_messages.py "$B" "$RUN/probes" "$OUT" "$REF"`.
Without `REF` the test uses the candidate with one worker as its reference.

- Five repetitions of 80 seeded frames in each mode at one and four workers
  produced 1,600 intact reports with stdout and stderr redirected together.
  The test checks cell percentages, pocket fractions, volumes, frame
  boundaries and exact cell and group cap warnings. All combined JSON
  records matched UX04 by frame. In `build/work/ux05/compare/pockets-4-0/log`,
  frame 6 reported before frame 4 and before the final reader message.
- Release CI passed, including seeded sampling, selected frames, compression,
  replay, output failures and version checks. All 98 individual JSON files
  under the CI probe and frame selection directories matched UX04 byte for
  byte. See `build/work/ux05/ci.log` and `compare/`.
- [Reader checks](#r17-reader-errors) passed. The initial status audit
  in `audit_reader_status/` stopped because UX01 rejects a zero distance
  cutoff. With the zero-bond control set to 0.1 Å, all 86 exit statuses
  and output counts agreed in `audit-ux04/` and `audit-ux05/`.

## UX06 Help and migration examples

Linux CI runs `python3 -B tests/check_help_examples.py "$B" "$RUN" "$OUT"`
after the probe and sparse ID tests. Use a Release build for `B`, its
CI directory containing `probes/` and `ids/` for `RUN` and a new path for
`OUT`. Keep the probe seed shim for reproducible Legacy pocket sampling.

- Redirected `-h` and 80-column pseudo-terminal `--help` agreed for all
  five tools after terminal newline conversion. Both returned 1. TraceHBonds
  and Legacy used stderr and the other tools used stdout.
- All 16 commands ran verbatim under `/bin/sh` in separate directories.
  Checks covered the ARC bond row, two seeded pocket files per volume
  run, the selected molecule in data and dump output and 50 bins in the
  two-frame PairDist mean. Both Legacy migrations ran in each capture.
- The first fixture assertion in `build/work/ux06/examples/` assumed
  one-based list output. The first ARC list row uses index 0. The first
  CI run in `ci.log` rejected dedicated flags in the FreeVolume migration
  example. The revised test still checks Legacy usage, options and parser
  rejection. See `build/work/ux06/final-ci.log` for the rerun.
- Running `tests/check_analysis_frames.py` with the UX05 Release build
  as the reference passed LAMMPS and ARC frame selection, lifetime and
  seeded pocket comparisons. See `build/work/ux06/compare/`.

## UX07 Cross-executable CLI regression suite

After the [Linux Release build](#m16-linux-ci), run the following from
the repository root to check all four tools without the compiled unit tests.

```bash
bash tests/cli.sh build
```

The [runner](tests/cli.sh) prints its fresh `build/cli.XXXXXX` directory.
An optional second argument selects an existing empty directory.
[Full CI](tests/ci.sh) supplies its own fresh `ci.XXXXXX` directory.
Both routes generate synthetic fixtures and use the same checks. No
external trajectories or reference binaries are required.

| Original review findings | Evidence in the suite |
| --- | --- |
| UX01, UX02 | [Analysis frames](tests/check_analysis_frames.py) checks malformed cutoffs, stray arguments, corrected selections, zero-based list labels and contiguous lifetime frames. |
| UX03 | [Output failures](tests/check_analysis_output.py) checks errors, exit status, worker completion and valid empty results. |
| UX04, UX07 | [Collisions](tests/check_output_collisions.py) checks replacement, stale files, partial results and a MolAssign retry that preserves the original map and verifies all three new outputs. |
| UX05 | [Filename checks](tests/check_filename_arguments.py) cover missing arguments and literal option-like paths. |
| UX06 | [Worker reports](tests/check_volume_messages.py) and [JSON](tests/check_volume_json.py) check complete messages, units, cell and pocket fields, frame identity and seeded values. |
| UX08, UX09 | [Help examples](tests/check_help_examples.py) run eight terminal and redirected examples. |

[Version checks](tests/check_version.py) cover standalone `--version`,
`--v` versus `--verbose`, help streams and status. [PairDist checks](tests/check_pair_distribution.py)
compare numeric output to independent enumeration, including component
sums and means. For historical Legacy checks use the tests and fixtures
from the same revision as the combined executable.

The UX07 review matched all four Legacy migration commands to the README
after joining continuations. The guide now explains how to capture help.
Help still exits 1 and its stream varies by executable. Legacy retains
historical error handling. A late failure can leave earlier files or
partial stdout, so check status before using dedicated tool results.
The suite covers the nine reported issues on Linux. It does not test
every shell, concurrent writers or external production datasets.

On the UX06 base `60c7311` with UX07 tests, both the standalone suite
and full Release CI passed. The runner rejected reuse of a populated
directory. See `build/work/ux07/final-cli.log`, `ci.log` and `reuse.log`.

## UX08 LAMMPS molecule totals

Run `bash tests/cli.sh "$B"` and `bash tests/ci.sh "$B"` in a fresh Release
build. The [count check](tests/check_molecule_totals.py) uses the same
three sparse atoms for all tools. Expect one molecule for repeated range
IDs, three for two zeros and a positive data ID, and two for a bonded
pair and an isolated atom. Require one summary on stderr, including
multi-frame runs and MolAssign selecting only molecule 1. Invalid
assignments and conflicting sources must give no summary.

The suite covers old and new spellings, missing filenames and the ambiguous
`--molecules-from-` prefix. The [mapping checks](tests/check_molecule_ids.py)
also exercise the original 3.0.0 range prefixes. PairDist keeps the old
source labels in its output headers for compatibility.

Local evidence is under `build/work/ux08/`. PairDist stdout in
`pair.zPlTXo/` matched the BL06 build byte for byte for all three sources.
The initial comparison in `pair.GCEWYH/` referenced an incomplete fixture.
See `release.8lQlYO/` for the standalone suite (`cli2.log`), the indexing
recheck (`index.log`) and full CI (`ci2.log`). The first runs exposed a
help test treating punctuation as part of an alias and an indexing test
expecting empty stderr. Both original logs are retained.

## M29 Compatibility and retirement baseline

See the [dependency and migration audit](docs/LegacyRetirement.md).
The verified signed tag `v3.2.0` resolves to `a0c8790`. Its remote tag
object and commit matched the local references. Built an export of the
tag and the clean five-tool tree at `3b1f713` in separate directories
under `build/work/m29/` (W below). Both used CMake 4.3.6, Unix Makefiles,
GCC 16.2.1, Release, native optimization, LTO, pthreads and six build jobs.
The tag emitted the historical header guard and ignored-return warnings.
The current build enabled Zstd and had no compiler warnings.

### Compatibility evidence

- `bash tests/ci.sh "$W/release"` passed, including the CLI suite.
  `audit.py` ran 45 commands per build with one worker, core dumps
  disabled and the CI seed shim. See `cases.log` and `cases/` for exact
  arguments, statuses, stdout, stderr and file sizes. The case named
  `reader` used a nonexistent path ending in `truncated`. The separate
  reader matrix below includes actual truncation.
- In each build, `python3 -B tests/audit_reader_status.py "$B" "$CI/ids" "$OUT"`
  passed with a fresh output directory. The first six TSV columns matched
  for all 86 cases across `reader-ref/` and `reader-release/`. Both builds
  reproduced the historical Legacy SIGSEGV separately in the missing
  assignment case. Dedicated TraceHBonds rejected it before writing.
- `legacy.py` compared the combined tool on both builds with one worker.
  `measure.py` compared the four dedicated tools across both builds.
  Identity, length and angle tuples were sorted together with duplicates.
  Dedicated neighbor, lifetime and chain outputs matched after ignoring
  only the scheduling-dependent Current Element marker in chain files.
  MolAssign map, data and trajectory bytes, PairDist stdout and per-frame
  pocket JSON matched. Cell hit counts matched by source frame.

### Rerun for M32

Local drivers, raw outputs, logs and manifests stay under W and in the
milestone archive after integration. Restore the archive under a fresh
directory if necessary. If restored, set W to the restored `m29` directory. Use the
same checkout and external input paths, since PairDist echoes filenames.
Build a fresh candidate B and set OUT to a new directory under M32.
From the repository root run

```bash
W=${W:-build/work/m29}
CI="$W/release/ci.yD1rPW"
timeout 180 python3 -B "$W/replay.py" "$B" "$CI" "$OUT" 3 "$W/base"
```

The driver uses the original probe fixtures and seed-2 shim from
`tests/check_probe_radius.py`. It verifies input hashes before and after
the run against `base/inputs.json`. If W moved, keep the external paths
unchanged and compare the four relocated probe files by hash, updating
their path keys only in a disposable copy of the baseline manifest.
`base/digest.json` records the expected outputs. Each trial stores
arguments, worker count, exit code and elapsed time in `run.json`.
Use the M29 `timed.log` for wall times. The initial `base.log` and
`tag-compare.log` runs used Python timeout polling, which rounded short
times upward. Retain those results for correctness only. All 33 retimed
runs passed. No retimed runs were excluded.

### M29 measurements

Median process wall seconds and observed range over three trials per
configuration on an i5-8400, affinity 0–5. Worker order alternated using
`SLURM_CPUS_PER_TASK`. MolAssign is serial. The small inputs include
startup and I/O, so use these as regression checks only.

| Case | One worker | Four workers |
| --- | --- | --- |
| BigTest two-frame LAMMPS `--all`, 4,793 bonds | 1.4236 (1.4097–1.4278) | 0.8608 (0.8553–0.9042) |
| D4out-NPT331 single-frame ARC `--all`, 649 bonds | 0.3640 (0.3635–0.3721) | 0.3431 (0.3092–0.3652) |
| PIB two-frame cell, 736 and 762 hits in 10,000 draws each | 0.0882 (0.0875–0.0884) | 0.0865 (0.0858–0.0866) |
| Sparse two-frame pockets, 2 and 4 sites | 0.0073 (0.0071–0.0148) | 0.0070 (0.0060–0.0157) |
| PIB MolAssign full map and both rewrites | 0.0777 (0.0766–0.0785) | — |
| PIB PairDist mean, type partials, width 0.125, cutoff 4 | 0.1632 (0.1618–0.1636) | 0.1339 (0.1333–0.1473) |

The external runs used range files. Both PIB cell estimates reached the
cap. The sparse pocket fixture checks repeatability only. For M32 also
run the full ARC and lifetime comparisons and check all molecule sources
in CI. The short M29 timings cannot establish long-trajectory scaling.

## M30 Four-tool build

Use the [Linux CI procedure](#m16-linux-ci) in a new directory. Old build
trees can still contain a stale TraceHBondsLegacy executable. The archive
check rejects that executable or its link rule. For earlier milestones
use the matching revision of the tests and sources. See the
[historical build](MAINTENANCE.md#historical-combined-tool).

Local evidence under `build/work/m30/` against M29 at `2b6551d` follows.

- The first configure caught a missing FreeVolume target declaration.
  Restored it and configured `current/` from scratch. Release CI and
  standalone CLI passed. All four programs reported 3.2.0 and passed
  help checks. Each linked its own entry point and one 32-member
  TraceCore archive. No Legacy target or binary remained.
- `check_arc_frames.py` passed 80 malformed cases. The first six columns
  of `readers/results.tsv` from `audit_reader_status.py` matched the 50
  dedicated cases in M29. One [baseline replay](#rerun-for-m32) per
  configuration matched all 11 output digests. M32 retains the full
  regression and repeated timing work.
- The first manual lacked ten formula images because dvips and latex
  came from different installations. With matching TeX Live tools first
  on PATH, a fresh build in `manual/` passed 262 HTML pages and 577 LaTeX
  targets and produced a 299-page PDF. Sorted Doxygen warnings matched
  the M29 export in `before-docs.log` (11 undocumented members and two
  unresolved doArcFile references). See `manual.log` and `pdf.log`.

## M31 TraceCore cleanup

Use the [M29 inventory](docs/LegacyRetirement.md#m31-tracecore-boundaries)
to review the removals. Local evidence is under `build/work/m31/`.
The final Release build tested source commit `6370ba3`.

- After parser and topology cleanup, `bash tests/cli.sh "$B"` passed
  (`cli.log`). After reader and angle cleanup, Linux CI passed
  (`reader-ci.log`), including periodic angles, one- and four-worker
  snapshots and lifetime tests. `check_arc_frames.py` passed all 80 cases.
  The first six columns of both `reader-matrix/results.tsv` and
  `final-readers/results.tsv` from `audit_reader_status.py` matched
  all 50 M30 cases.
- After sampling cleanup the 128 KiB stack test, explicit draw replay
  and volume bounds passed in `vol/`. The independent exhaustive DFS in
  `tests/freevolume_groups.cpp` checks membership and traversal order.
  The final build passed `check_probe_radius.py` and `check_cell_density.py`
  (`probe.log`, `density.log`). The [connectivity observer](#r12-sampling-density-and-connectivity)
  checked both PIB frames at 80,000 and 800,000 draws with seed 47,
  four workers and the default radius (`connectivity/`).
- After output cleanup, a fresh [Linux CI run](#m16-linux-ci) in `final/`
  passed including all four tools, archive linkage, protected output,
  write failures and compressed JSON (`final-ci.log`). One [M29 replay](#rerun-for-m32)
  per configuration matched all 11 digests (`replay/digest.json`).
  `check_snapshot_memory.py` matched M30 on all 501 seeded PIB frames
  with one and four workers (`long.log`). Reserve repeated timing and
  full trajectory comparisons for M32.
- The [manual checks](#m12-api-documentation) passed 262 HTML pages and
  576 LaTeX reference targets. The PDF has 301 pages. Nine undocumented
  member warnings remain in `docs.log`. Both M30 doArcFile reference
  warnings cleared. See `pdf.log` for the manual build.

## M32 Dedicated tool regression

Tested local `master` at `3143552` against the dedicated binaries in
the [M29 baseline](#m29-compatibility-and-retirement-baseline) at `3b1f713`.
Evidence lives under `build/work/m32/`. A fresh Release build in `release/`
used the same compiler, flags, Zstd support and six build jobs as M29.
No compiler warnings appeared. Linux CI passed, including linkage,
all three molecule sources, MolAssign rewrites and PairDist components.

### Numerical checks

- For the 1,000-frame D4out-NPT331 ARC, run the [R14](#r14-periodic-hydrogen-bond-angles)
  periodic command with M29 at one worker and M32 at four and one workers
  in fresh directories. Use `tests/check_arc.py` against the M29 output
  and `tests/check_lifetimes.py --periodic` on each run. See `arc.log`
  and `arc.sha256`. Compare identity, length and angle together with
  duplicates. Ignore only the Current Element number in chain tables.
  Both worker counts matched 665,235 bonds and all 1,007 files. All three
  runs matched 500 independently recomputed lifetime rows. Input hashes
  held. These runs overlapped other checks and are excluded from timing.
- For extra pocket coverage, use the two-frame PIB replay inputs,
  `examples/PIB.radii`, the seed-2 shim and
  `--analyze-pockets --max-samples 80000 --cell-stopping confidence --json result.json`.
  M29 with one worker and M32 with one and four matched every JSON field
  by frame and all warnings after sorting. The two frames had 5,974 and
  6,172 hits, 1,709 and 1,694 groups and 393 and 383 capped integrations.
  Both cell estimates reached the cap. These checks establish repeatability
  only. The first local summary assumed every group had a sampling field.
  Only capped groups report it. The corrected `pib.py` rechecked the same
  files without rerunning the calculations (`pib-verified.log`).

### M32 timings

After CI and full ARC validation finished, ran the [M29 replay](#rerun-for-m32)
with three trials per configuration and alternating worker order.
All 13 input hashes, arguments and 33 runs matched. This includes
4,793 LAMMPS bonds and the chain and lifetime tables, 649 single-frame
ARC bonds, both seeded cell hit counts and pocket files, MolAssign map
and both rewrites, and PairDist mean and partials. No timed runs failed
or were excluded. See `timed.log`, `timed/` and `summary.py`.

Median wall seconds (minimum–maximum) including startup and I/O on the
same i5-8400 with affinity 0–5. Suffixes give workers. MolAssign is serial.

| Case | M29 | M32 |
| --- | --- | --- |
| ARC-1 | 0.3640 (0.3635–0.3721) | 0.3237 (0.3227–0.3379) |
| ARC-4 | 0.3431 (0.3092–0.3652) | 0.3237 (0.3061–0.3245) |
| BigTest-1 | 1.4236 (1.4097–1.4278) | 1.4482 (1.4288–1.4664) |
| BigTest-4 | 0.8608 (0.8553–0.9042) | 0.8688 (0.8584–0.8756) |
| cell-1 | 0.0882 (0.0875–0.0884) | 0.0898 (0.0880–0.0907) |
| cell-4 | 0.0865 (0.0858–0.0866) | 0.0911 (0.0866–0.1028) |
| map-1 | 0.0777 (0.0766–0.0785) | 0.0774 (0.0772–0.0791) |
| pair-1 | 0.1632 (0.1618–0.1636) | 0.1601 (0.1598–0.1642) |
| pair-4 | 0.1339 (0.1333–0.1473) | 0.1330 (0.1322–0.1340) |
| pockets-1 | 0.0073 (0.0071–0.0148) | 0.0069 (0.0068–0.0070) |
| pockets-4 | 0.0070 (0.0060–0.0157) | 0.0061 (0.0060–0.0062) |

The four-worker cell median rose by 4.6 ms and one-worker BigTest by
24.6 ms. Repeated both workloads at both worker counts for eight pairs
each, alternating which binary ran first (`paired.py`, `paired.log`).
Median paired changes in wall time at one and four workers were −0.11%
and −0.68% for the cell and +2.21% and +0.12% for BigTest.
Eight more one-worker BigTest pairs pinned to CPU 3 with `taskset -c 3`
gave +0.44% (`pinned.log`). All 80 follow-ups passed output checks.
The small one-worker difference varied with affinity and the ranges
overlapped. Its cause remains uncertain. These trials cannot establish
a long-trajectory speed change.

## M33 Version 4.0.0 and migration documentation

The tested source candidate is the GPG-signed commit
`40918ad9a5f9b3650bd06c57bf92df9d363bb849`. Later handoff changes
are separate. Use a fresh directory under `build/work/m33/`. From
a checkout with the candidate on the local M33 branch, run

```bash
set -e
W=$(mktemp -d "$PWD/build/work/m33/recheck.XXXXXX")
B="$W/release"
git clone --no-local --single-branch --branch docs/m33-version-4 . "$W/source"
cd "$W/source"
git switch --detach 40918ad9a5f9b3650bd06c57bf92df9d363bb849
git fsck --no-dangling
cmake -S . -B "$B" -DCMAKE_BUILD_TYPE=Release
cmake --build "$B" -j6
python3 -B tests/check_version.py "$B" 4.0.0
bash tests/ci.sh "$B"
```

Use the [manual procedure](#m25-version-and-release-documentation)
with the same B and matching TeX tools. Local evidence under
`build/work/m33/` includes the following checks.

- The isolated clone had no object alternates, external inputs or prior
  build. The generated header, all four version and help checks and
  the Doxygen project number showed 4.0.0. Linux CI passed (`ci.log`).
  Four examples ran in both redirected and terminal modes. The two
  migration commands in the README, release notes and manual matched
  the tested examples after joining continuations (`examples.log`).
- The [historical build](MAINTENANCE.md#historical-combined-tool) from
  verified tag `v3.2.0` at `a0c8790` produced TraceHBondsLegacy 3.2.0
  separately. Its old header guard and ignored-return warnings remain
  in `historical-build.log`. The candidate compiled without warnings.
- From the original repository root, repeated the [M32 checks](#m32-dedicated-tool-regression)
  against the isolated binaries. Used the [replay driver](#rerun-for-m32)
  with one trial per configuration and `build/work/m32/timed` as reference.
  All 11 configurations and 13 input hashes matched (`replay.log`).
  The two-frame PIB confidence run matched the M32 one-worker JSON by
  frame and all sorted warnings at one and four workers. Both full ARC
  runs matched all 1,007 files, 665,235 bonds and 500 independently
  recomputed lifetime rows (`arc.log`). These checks overlapped other
  work and provide no new performance measurements.
- The manual checker passed 262 HTML pages and 576 LaTeX targets.
  The 301-page PDF showed 4.0.0 on the cover and both migration commands
  in section 1.1. The nine Doxygen warnings for undocumented members
  matched M31. LaTeX retained duplicate labels with no undefined references.
  See `docs.log`, `pdf.log` and `release/docs/latex/refman.log`.

## M34 Publication audit

Before tagging, GitHub advertised four branches and four annotated tags.
All branch tips, tag objects and peeled commits matched the corresponding
local refs. GitHub master at `6586a5b8cbe12f24c36068e2fc4ee6920e155fb4`
is an ancestor of the [M33 candidate](#m33-version-400-and-migration-documentation)
`40918ad9a5f9b3650bd06c57bf92df9d363bb849`. The isolated checkout remained
clean at that commit. Local master at `67dd5046dd385b3ac856b5daa9607d7f833bda28`
adds only evidence in PROJECT_STATUS.md, TASKS.md and TESTING.md.
The [release notes](RELEASE_NOTES_4.0.0.md) are unchanged.

- All 50 outgoing commits, including two merges, passed
  `git verify-commit --raw` with one signing key. The one email address
  already appears in public history. Git integrity and whitespace checks passed.
- Repeated the [M27 object and tree checks](#m27-publication-audit) for
  local master excluding GitHub master. Scanned 383 distinct file revisions,
  123 trees and 50 commits. All new files were regular UTF-8 text.
  The largest revision was TESTING.md at 310,156 bytes.
- Parent-relative history and the final diff cover the same 89 paths
  (24 added, 64 modified and only src/legacyMain.cpp deleted). Comparing
  every snapshot directly with GitHub master also surfaced 20 inherited
  differences from older branches. Their commits `e46abfd` and `5e78d0b`
  changed only project records relative to their original parents.
- No suspected secrets, private paths, external datasets or binaries
  surfaced. Matches included test directories, section anchors, the pinned
  checkout action and three documented digests. Gitleaks and TruffleHog
  were unavailable. Pattern and entropy checks can miss unfamiliar secrets.
- The signed v3.2.0 object `ab320b1ece79badbb9efa1587b7ecf00a28d8f27`
  verified at `a0c87905e87e938d9c3daeb7c3d528433d1d48f1`. The proposed
  v4.0.0 tag was absent locally and remotely.

Evidence under `build/work/m34/` includes `audit.refs`, `signatures.log`,
`audit.py`, `review.log`, `history.paths` and `final.paths`. The M33 archive
matched its original and all 119 checksums passed. Refresh the audit in
M35 to cover subsequent commits and the approved tag.

After approval, `git verify-tag v4.0.0` confirmed a good GPG signature
on local annotated tag object `1e73131edba988ec8c88fe029407ae6ed9e4bdb4`.
`git rev-parse 'refs/tags/v4.0.0^{commit}'` matched the tested commit
`40918ad9a5f9b3650bd06c57bf92df9d363bb849` exactly. Only PROJECT_STATUS.md,
TASKS.md and TESTING.md changed between that commit and audit commit
`9d1f405`. The v3.2.0 signature verified again and both its object and
peeled commit matched the values above. No refs were pushed.

## M35 manual compatibility

The approved atomic push updated GitHub master from `6586a5b` to
`771a998` and created signed tag `v4.0.0` (object
`1e73131edba988ec8c88fe029407ae6ed9e4bdb4`, commit `40918ad`).
The remote refs matched the dry run. All 52 outgoing commit signatures
and the tag verified. The scan included 389 file revisions and 125 trees.
All 120 archive checksums passed. See `build/work/m35/audit-summary.txt`
and `build/work/m35/push.ae7a61/` for the pre-push audit and hosted logs.

- [Master CI](https://github.com/olsonbg/TraceHBonds/actions/runs/51838968018)
  passed the build and calculation tests, then failed the HTML link check.
- [Tag CI](https://github.com/olsonbg/TraceHBonds/actions/runs/51838964661)
  passed the same tests and failed on the same two links before PDF generation.
  The signed tag remains unchanged and excludes this fix.

Doxygen 1.9.8 reproduced both missing `#nested-classes` anchors locally.
A minimal header reproduced the broken link for a private nested struct
and for `struct stat previous{};` but not for `struct stat previous;`.
Retain the initializer. Limit `@cond` to the private Range definition in
FrameSelection and the previous member in ResultFile. Preprocessing each
header with `g++ -E -P -x c++` produced byte-identical output before and
after the change.

Repeat the [manual checks](#m12-api-documentation) in fresh builds.
The checker requires public method declarations in HTML and LaTeX.
Removing only the HTML declaration of `all()` and the LaTeX declaration of
`publish()` in disposable copies triggered both expected failures.

- Doxygen 1.9.8 passed 261 HTML pages and 581 LaTeX reference targets.
  Its nine undocumented-member and two graph-size warnings persisted.
- Doxygen 1.16.1 passed 262 pages and 576 targets. TeX Live 2026 built a
  301-page PDF with existing duplicate labels and no undefined references.
- The fresh Release build and `bash tests/ci.sh` passed. See
  `build/work/m35/doxygen/` for the reproducer, logs and generated manuals.
- A disposable Ubuntu 24.04 container with the CI dependencies passed
  the same 261-page HTML and 581-target LaTeX checks and built a 307-page
  PDF with Doxygen 1.9.8 and TeX Live 2023. The first container ran the
  checker from the wrong directory. See `ubuntu.log` for that failure
  and `ubuntu-retry.log` for the successful run from the source root.

## M35 release verification

Only `master` advanced from `771a998` to signed fix `a80766d`.
[Master CI](https://github.com/olsonbg/TraceHBonds/actions/runs/51841879042)
passed every step, including the manuals. The original
[tag run](https://github.com/olsonbg/TraceHBonds/actions/runs/51838964661)
remains failed for the [Doxygen 1.9.8 links](#m35-manual-compatibility).
The source archives retain those links.

GitHub published [TraceHBonds 4.0.0](https://github.com/olsonbg/TraceHBonds/releases/tag/v4.0.0)
at 2026-12-25 20:28:32 UTC. The signatures on `v4.0.0` and commit
`40918ad9a5f9b3650bd06c57bf92df9d363bb849` verified. All remote heads
and tags matched before and after publication.

The public release was neither a draft nor a prerelease and had no
uploaded assets. Its body matched RELEASE_NOTES_4.0.0.md byte for byte.
The [ZIP](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v4.0.0.zip)
and [tar.gz](https://github.com/olsonbg/TraceHBonds/archive/refs/tags/v4.0.0.tar.gz)
each matched all 182 tagged files by path and content with no extras.
The tagged [migration examples](https://github.com/olsonbg/TraceHBonds/blob/v4.0.0/README.md#migrating-from-22)
and [historical build](https://github.com/olsonbg/TraceHBonds/blob/v4.0.0/MAINTENANCE.md#historical-combined-tool)
anchors resolved. Five public documents and the PIB radii example also
matched. See `build/work/m35/fix-a80766d/` and `build/work/m35/release/`
for CI results, remote refs, metadata and archive comparisons.

## Version 4.1.0 candidate

Tested signed commit `706e96e438dbaebc0242fdc1c2c4cd87f21eaf27` using the
[isolated clone procedure](#m33-version-400-and-migration-documentation)
with branch `docs/v4.1.0-release` and expected version 4.1.0. Git fsck
passed, the clone had no alternates and the checkout stayed clean.
Evidence is in `build/work/v4.1.0/check.fItyM1/`.

- Fresh Release build with Zstd enabled, all four version and help checks
  and Linux CI passed, including molecule totals and aliases (`ci.log`).
- Doxygen 1.16.1 and TeX Live 2026 passed the [manual checks](#m25-version-and-release-documentation)
  with 262 HTML pages, 577 LaTeX targets and 4.1.0 on the 301-page PDF.
  Nine existing undocumented member warnings and duplicate LaTeX labels
  remain. No formula failures or undefined references surfaced.
- [PD13](#pd13-pairdist-plots) passed headlessly. The release example
  produced a one-page PDF from the local all-atom and hydrogen-excluded
  tables. Interactive display was untested.
- Two sandboxed Blender processes stalled at shutdown after import and
  mesh checks and were terminated. Retained the initial logs. Outside
  the sandbox, Blender 5.3.1 passed `bash tests/blender.sh` including
  renders and the [BL11 checks](#bl11-pocket-colors-and-filters) including
  periodic placement (`blender-retry.log`, `pockets-retry.log`).
