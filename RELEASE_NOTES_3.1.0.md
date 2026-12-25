# TraceHBonds 3.1.0

TraceHBonds and FreeVolume can now use LAMMPS molecule IDs or infer
molecules from bonds without a separate range file. The new MolAssign
utility exports the same assignments and can extract molecules into a
matched data file and trajectory.

## Choose one molecule source

- Use `--molecules FILE` (`-m FILE`) for explicit ranges, especially when
  the data file contains residue IDs. Give a molecule ID and inclusive
  first and last atom IDs on each row. Cover every atom exactly once.
- Use `--use-molecule-ids` for molecule IDs in the second field of
  `Atoms # full`. Each zero-ID atom receives its own unused positive ID
  in ascending atom ID order.
- Use `--molecules-from-bonds` for connected components of the data file
  bonds. Numbering starts at 1 in order of smallest atom ID. Crosslinks
  join groups. Each isolated atom forms a separate molecule.

Membership stays fixed throughout a trajectory. The dump needs a `mol`
column, but its values never override the topology. Changing connectivity
during a run is unsupported.

## Extract and verify a molecule

With MolAssign on your PATH, select the component containing the lowest
atom ID, then compare the exported map with one read from the new data.

```bash
MolAssign -i system.data --molecules-from-bonds --select-molecule 1 \
  --output-data first.data -t run.dump --output-trajectory first.dump \
  --output-map first.map
MolAssign -i first.data --use-molecule-ids --output-map check.map
cmp first.map check.map
```

Omit the selection to rewrite all molecule IDs. For a map alone, supply
the data file, molecule source and `--output-map`. No dump is needed.
Use positive molecule IDs in range files for data output.

- Supply full-style data and, for trajectory output, a text dump with
  `id` and `mol`. Each input frame must contain every topology atom
  exactly once, even for a subset. Atom order may vary.
- Every selected ID must exist, including each ID in ranges like `2,5-8`.
  Subsets preserve atom IDs and retain interactions only when all their
  atoms survive. Data selection rejects unsupported sections.
- Keep inputs unchanged across passes. Selecting data reads it three
  times. Choose new paths for uncompressed outputs. Discard partial
  outputs if a command fails.

## Migrating from 3.0.0

Complete, nonoverlapping range files with distinct IDs per row need no
changes. TraceHBonds and FreeVolume still accept `--molecule FILE`.
Correct reversed ranges, overlaps and gaps in atom coverage.

**Check repeated IDs before comparing TraceHBonds `--sizehist` results.**
Separate rows with the same molecule ID now form one molecule. In 3.0.0
a transition between those rows counted as a switch. Assign distinct IDs
to distinct molecules to preserve those switches.

TraceHBondsLegacy retains the combined CLI, requires a range file for
LAMMPS and counts rows separately. Incomplete assignments can still cause
a crash. Inspect legacy diagnostics because reader errors can return success.

## Building from source

Use CMake 3.10 or later, a C++ compiler, pthreads and Boost.Iostreams.
Install development libraries for zlib, BZip2 and LibLZMA for compressed
input. From a fresh source tree on Linux run

```bash
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make
src/MolAssign --version
```

Compared with the published 3.0.0 source, Linux CI on GitHub Actions
replaces Travis and checks all four tools and the API manuals. The Ubuntu
PDF build also installs `texlive-plain-generic` for `listofitems.sty`.
