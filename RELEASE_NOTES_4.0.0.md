# TraceHBonds 4.0.0

**Breaking change.** TraceHBondsLegacy and its CMake target have been
removed. Build in a new directory to avoid running a stale binary.
TraceHBonds, FreeVolume, MolAssign and PairDist share TraceCore.

## Move a hydrogen-bond analysis to TraceHBonds

Keep the matching `molecule.mdf` beside `molecule.arc`. Choose hydrogen
and acceptor types from your topology. With the tools on PATH, run

```bash
TraceHBonds -i molecule.arc -p HBonds -s .dat \
  -r 2.5 -a 90 -H h1o -A o2h --list
```

Supply a positive distance cutoff in angstroms and an angle cutoff in
degrees from 0 inclusive to 180 exclusive. The H–A distance must fall
below the cutoff and the D–H–A angle must exceed its cutoff. TraceHBonds
uses periodic images for both vectors from the hydrogen. Results near
a boundary can differ from the combined program's raw-coordinate angles.
A successful run with zero bonds can omit the list.

## Move a free-volume analysis to FreeVolume

Replace the combined command and its `--freevolume` flag with FreeVolume.
Supply a positive radius in angstroms for every LAMMPS type in the data
file. Check the example mapping against your material before running

```bash
FreeVolume -i PIB.data -m molecules.txt -t dump.lammpstrj.gz \
  --atom-radii examples/PIB.radii --analyze-pockets
```

Omit `--analyze-pockets` for whole-cell fractional free volume alone.
The default `--cell-stopping legacy` retains the stability test.
Unlike the uncapped combined program, both `legacy` and `confidence`
enforce a draw limit.
The default is 10 million draws per frame
and independently per integrated pocket. Periodic placement and confidence
stopping can change pocket volumes. Check cap warnings. Convergence of
the cell estimate does not establish pocket resolution.

## Update scripts

- For LAMMPS, cover every atom exactly once in molecule ranges.
  Repeated molecule IDs join ranges. Alternatively use topology IDs
  (`--use-molecule-ids`) or connectivity (`--molecules-from-bonds`).
- TraceHBonds and FreeVolume accept one-based file positions with
  `--frames`. Lifetime analysis, including `--all`, requires contiguous frames.
- FreeVolume can write one trajectory array with `--json results.json.gz`.
  Match records by frame number. Optional Zstd support adds compressed
  input and `.json.zst` output.
- Use new output paths. TraceHBonds and FreeVolume require explicit
  `--overwrite` to replace regular results. MolAssign requires new files.
  Check exit status before consuming results. Input or output failures
  in TraceHBonds and FreeVolume return 1 and can leave earlier files.
  Read stderr and retry in a fresh directory.

## Build and reproduce

Use CMake 3.10 or later, a C++ compiler, pthreads and Boost.Iostreams.
Install the development libraries for the compression formats you need.
From a clean source tree on Linux run

```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build .
src/TraceHBonds --version
```

For published calculations preserve the original revision, inputs,
compiler and command. The signed v3.2.0 tag is the last release with
TraceHBondsLegacy. Follow the separate build instructions in MAINTENANCE.md
in a Git checkout. Check diagnostics even when that executable returns 0.
