# TraceHBonds 3.2.0

PairDist calculates R(r), g(r) and G(r) from LAMMPS trajectories. Each
table separates pairs within molecules from pairs between molecules.
You can average selected frames, inspect individual frames or restrict
the calculation to particular atom types.

Existing 3.1.0 commands for TraceHBonds, FreeVolume, MolAssign and
TraceHBondsLegacy require no migration. Legacy still requires a molecule
range file for LAMMPS input and can report reader errors with exit status
zero. Check its diagnostics.

## Average the first two frames

With PairDist on your PATH, use the bonds in the data file to identify
molecules and write an equally weighted mean to standard output.

```bash
PairDist -i system.data -t run.dump --molecules-from-bonds --frames 1-2 \
  --bin-width 0.1 --rmax 4 > pairs.dat
```

- Supply a data file with `Atoms # full`. Alternatively, replace
  `--molecules-from-bonds` with `--use-molecule-ids` for data-file IDs
  or `--molecules FILE` for explicit atom ID ranges. Membership stays
  fixed throughout the trajectory.
- Use fully periodic orthorhombic frames with `ITEM: BOX BOUNDS pp pp pp`.
  Start atom columns with `id mol x y z` or `id mol xs ys zs`. PairDist
  ignores dump molecule IDs. Every frame must list every topology atom
  exactly once, including when filtering. Discard partial output on failure.
- Count frames from 1 in file order, independent of LAMMPS timesteps.
  Use `--frames 1,5,9` or `--frames 1-9:4` for the same three frames.
  Omit the option for all frames. Add `--per-frame` for individual tables.
- Specify lengths in coordinate units. The cutoff cannot exceed half the
  shortest box side of any selected frame. Omit both length options to
  validate the selection without calculating distributions.

## Interpret the tables

Each row gives the bin midpoint followed by three sets of R, g and G
for all retained pairs, intramolecular pairs and intermolecular pairs.
The two components sum to the total. The intermolecular G includes the
entire background subtraction.

PairDist uses unit weights and minimum-image distances, excludes self
pairs and counts each distinct pair in both directions. Bins include
their lower edge and exclude their upper edge. A shortened final bin
ends at the cutoff and uses its actual width, midpoint and shell volume.
For directed count H, retained atom count N, density ρ = N/V, width w,
exact shell volume S and midpoint r, the totals are R = H/(Nw),
g = H/(NρS) and G = 4πrρ(g − 1). Each frame uses its own volume before
averaging. X-ray and neutron scattering weights are unsupported.

Use `--exclude-types 2` or `--include-types 1,3` to recalculate density
and normalization for a subset while preserving the full topology's
molecule assignments. Add `--type-partials` for contributions from each
unordered type pair. Summing those tables recovers the selected totals.

## Validation and performance

PairDist follows Marcin Wojdyr's [Debyer direct-space definitions](https://debyer.readthedocs.io/en/latest/#direct-space-patterns).
Independent counts checked molecular components and type partials.
Total curves agreed within the documented tolerances after accounting
for Debyer's midpoint approximation on the validation inputs.
[Debyer](https://github.com/wojdyr/debyer) 0.3 was a separate validation
program. PairDist builds and runs independently.

Median elapsed times for three runs per worker count on a six-core
Intel Core i5-8400 with local storage included decompression and output.

| Trajectory | One worker | Four workers | Speedup |
| --- | ---: | ---: | ---: |
| PIB, 501 frames, XZ | 343.003 s | 88.403 s | 3.88× |
| BigTest, 459 frames, gzip | 730.022 s | 188.052 s | 3.88× |

Mean tables were byte-identical across one, two and four workers for
each input. On Linux, prefix the command with `SLURM_CPUS_PER_TASK=4`
to request four workers. Each worker can hold a private histogram.
Scaling depends on storage and workload. See `TESTING.md` (PD10 and
PD12) and `docs/PairDist.md` in the source archive for details.

## Build from source

Use CMake 3.10 or later, a C++ compiler, pthreads and Boost.Iostreams.
Install development libraries for zlib, BZip2 and LibLZMA for compressed
input. From a fresh source tree on Linux run

```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
src/PairDist --version
```
