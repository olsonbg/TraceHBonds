# TraceHBonds 4.1.0

## Check molecule assignments

TraceHBonds, FreeVolume, MolAssign and PairDist now print `Molecules: N`
once to standard error after reading a LAMMPS topology. The count covers
the entire system before any selection. Scripts that capture standard
output separately can continue to read the same analysis tables.

Choose one molecule source. Use `--molecules-from-file FILE` for atom
ranges, `--molecules-from-ids` for data-file IDs or `--molecules-from-bonds`
for connected components. The aliases `-m FILE`, `--molecules FILE` and
`--use-molecule-ids` still work. Replace ambiguous abbreviations such as
`--molecules-from-` with the full option name.

## Visualize chains and pockets

The optional Blender scripts now require **Blender 5 or newer**. The four
analysis tools run without Blender. POV-Ray support has ended. The legacy
export and example remain available.

- Inspect smooth hydrogen-bond chains and closed loops grouped by length.
  Add a chemical overlay with `--chemfile`.
- Preview FreeVolume pockets as a point cloud or use `--surface` for
  editable meshes. Filter large groups before meshing to limit memory.
  Color by volume, probe count or group ID.
- Use the same lighting and camera orbit for both kinds of scene.

## Compare PairDist runs

Plot one to three runs with Python 3, NumPy and Matplotlib 3.6 or newer.
From the source directory, pass two PairDist tables to save a comparison.

```bash
python3 scripts/plot_pairdist.py first.dat second.dat -o comparison.pdf
```

Omit `-o comparison.pdf` to open a window with a graphical backend.
