# TraceHBonds 3.0.0

## Migrating from 2.2

Choose the executable by calculation. All three share the TraceCore static
library and report their version with `--version` alone.

**Hydrogen bonds.** Keep using `TraceHBonds` for Discover CAR/ARC or LAMMPS
inputs. Select at least one analysis, such as `--list`, or use `--all`.
This example needs a matching `sample.mdf.xz` beside the ARC file.

```bash
TraceHBonds -i sample.arc.xz -p HBonds -s .dat -H h1o -A o2h -A o1= -r 2.5 -a 90 --list
```

**Free volume.** Replace `TraceHBonds --freevolume` with `FreeVolume`.
Keep the three LAMMPS inputs and add `--atom-radii FILE`. Supply one row
per atom type used in the data file, with the integer type ID and positive
finite radius in Å separated by whitespace. Omit headers and comments.
Check that the [PIB example](https://github.com/olsonbg/TraceHBonds/blob/v3.0.0/examples/PIB.radii)
matches your type assignments before using it.

```bash
FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz --atom-radii PIB.radii
```

The default reports whole-cell fractional free volume (FFV) on stdout.
Add `--analyze-pockets` for site grouping, pocket volumes and per-frame
JSON. Use a fresh output directory for each run. The probe radius defaults
to 0.75 Å and can be changed with `--probe-radius`.

**Compatibility.** Use `TraceHBondsLegacy` for the combined CLI, including
`--freevolume` with built-in PIB radii and uncapped sampling. Shared
corrections below can affect legacy results too.

**Scripts.** TraceHBonds and FreeVolume exit 1 on topology or trajectory
failure. Discard partial FreeVolume results from failed runs. A successful
TraceHBonds run with zero bonds exits 0 and writes no bond list.
TraceHBondsLegacy can still exit 0 after a reader failure. Check stderr
and the processed frame count.

## Comparing with earlier results

- TraceHBonds now uses the nearest periodic images of donor and acceptor
  relative to hydrogen for every angle test. This can change bond counts,
  chains and lifetimes across cell boundaries. Use TraceHBondsLegacy for
  raw-coordinate angles and keep one convention throughout a comparison.
- Both hydrogen-bond tools fix concurrent ARC coordinate reads and match
  LAMMPS coordinates by atom ID. Recheck older parallel ARC results and
  LAMMPS runs without `--sizehist`, `--neighborhist` or `--all`. Even
  sorted one-based IDs could give incorrect bonds in those runs.
- Recompute lifetimes if later frames had more bonds than frame zero.
  Both tools now follow only frame-zero pairs in chronological order.
- FreeVolume now places overlapping probe spheres across periodic
  boundaries before integrating groups of three or more sites. Pocket
  volumes and convergence can change even for the same sampled sites.
  Check frame and group sampling warnings. A Monte Carlo estimate can
  exceed the reported maximum, especially in a short capped run.
- FreeVolume keeps `--cell-stopping legacy` by default. The optional
  `--cell-stopping confidence` targets 2% relative FFV error with at most
  5% risk across checks per frame under independent uniform sampling.
  The default limit of 10 million draws applies separately to each frame
  and each integrated pocket. Capped estimates lack a precision guarantee.
  Even converged FFV cannot establish pocket connectivity. See the
  [sampling guide](https://github.com/olsonbg/TraceHBonds/blob/v3.0.0/README.md#free-volume).

## Building from source

The tested configuration is a threaded Linux Release build with GCC 16.2.1.
Build on the target CPU with CMake 3.10+, a C++ compiler, pthreads and
Boost.Iostreams. Install development libraries for the compression formats
you use (zlib, BZip2, LibLZMA). Windows, serial builds and visualization
rendering remain unverified. See the [build instructions](https://github.com/olsonbg/TraceHBonds/blob/v3.0.0/README.md#installation).

The signed tag `v3.0.0` identifies commit `74ed28b`. Its project handoff,
roadmap and changelog predate completion of release validation. The older
version in that handoff describes the previous build. Use `--version` to
identify the executable you are running.
