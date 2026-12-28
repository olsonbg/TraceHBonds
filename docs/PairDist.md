# PairDist mathematical conventions

[PD01](../TASKS.md#pd01-mathematical-conventions-and-reference-cases)
specifies the reference calculation for one selected LAMMPS frame.
[PD03](../TASKS.md#pd03-standalone-executable-and-frame-selection)
provides input validation and frame selection.
[PD04](../TASKS.md#pd04-reference-pair-counting) implements the
[reference calculation](../src/PairDistribution.cpp) in TraceCore.

## Per-frame totals

```bash
PairDist -i system.data -t run.dump --molecules-from-ids --frames 1 \
  --bin-width 0.1 --rmax 10 > frame1.dat
```

Provide both lengths to calculate the curves. Omit both to validate input
and count selected frames. The default output is one [mean table](#frame-averaging)
on standard output. Add `--per-frame` for separate tables labeled by
frame number and timestep. Both modes use comment lines beginning
with `#` for input paths, molecule source, frame selection, bin settings,
conventions, column names and final selection count.
The first four columns are bin center, R(r), g(r) and G(r).
[PD05](#molecular-components) appends the same three functions for
intramolecular pairs, then for intermolecular pairs. Setup messages go
to standard error during calculations. Discard partial output on failure.

PairDist reuses histogram storage and limits each histogram to 1,000,000
bins to bound memory use. Bin edges use integer multiples of the width
rounded to coordinate precision. No tolerance shifts an edge or cutoff.
Molecule labels do not affect these totals.

## Plotting distributions

The optional [plotter](../scripts/plot_pairdist.py) uses Python 3, NumPy
and Matplotlib 3.6 or newer. From the repository root, run

```bash
python3 scripts/plot_pairdist.py frame1.dat
python3 scripts/plot_pairdist.py first.dat second.dat -o comparison.pdf
python3 scripts/plot_pairdist.py a-all.csv a-no-H.csv a-O-only.csv \
  --labels "All atoms" "Without H" "O only" -o comparison.png
```

Edit `FILES` near the top of the script to run without filename arguments.
Paths are absolute or relative to the working directory. Adjust
`DISTANCE_LABEL` if your coordinates use units other than Å. Omit `-o`
for an interactive window with a graphical Matplotlib backend.

One run overlays only $g_{\mathrm{intra}}(r)$ and $g_{\mathrm{inter}}(r)$.
Two or three runs share a distance axis across total, intra and inter
panels. Solid lines use a distinct color for each run. Each curve uses its own
bin centers. Use the same distance units across files.

Supply one PairDist distribution per file (mean or single frame).
The plotter reads whitespace-separated output regardless of extension
and skips appended type-pair tables.

## Atom-type selection

```bash
PairDist -i system.data -t run.dump --molecules-from-bonds --exclude-types 2,5 \
  --bin-width 0.1 --rmax 10 --type-partials > retained.dat
```

If the data file contains types 1 through 5, `--include-types 1,3,4` gives
the same curves. Omit both filters to analyze every atom. Supply at most
one filter, once, with both length options. Use positive decimal IDs
separated by commas without spaces or ranges. Repeated IDs count once.
Every listed ID must occur in the data file's Atoms section and at least
one atom must remain. The output header records the filter and population.

PairDist assigns molecules using the complete topology. If A and C are
connected through B, excluding B preserves their intramolecular pair.
The reader still validates every atom in every frame. Only the retained
coordinates enter the periodic grid. The frame volume stays unchanged.
Use the retained population for N, density and all type fractions below.

To recover a filtered curve from unfiltered partials, sum only tables
for which both types are retained. Let q be the original atom count divided
by the retained count. Multiply each retained sum for R and G by q and
each sum for g by q². The G background shares in the retained tables
sum to 1/q² before rescaling. These factors apply to the total, intra
and inter columns, including equal-weight means, because the topology
and type selection are fixed across frames.

## Atom-type partials

```bash
PairDist -i system.data -t run.dump --molecules-from-ids --type-partials \
  --bin-width 0.1 --rmax 10 > types.dat
```

For the mean or each `--per-frame` result, read `# All atoms` (or
`# Retained atoms` with a filter) first, then one `# Types a b` table
for each unordered pair of retained types. Tables are ordered by increasing b, then a,
with a ≤ b. Both directions of an unlike pair go into the same table.
Unused types are omitted. Each table has the same columns and shells.
Omitting the flag keeps the original single table per result.

For each shell of width w, volume Vₛ and midpoint r, let H be the directed
count for the type pair and molecular component. Use the retained atom count N
and frame density ρ throughout. With xₐ = Nₐ/N, the background share B is
xₐ² for like types and 2xₐxᵦ for unlike types. These shares sum to one
because they expand the square of the sum of the type fractions.

- R = H / (N w)
- g = H / (N ρ Vₛ)
- G = 4πrρ (g − B) for total and intermolecular curves. Use B = 0 for
  the intramolecular curve.

A singleton type has no like pairs but still has a background share.
For populations 3 and 1, the shares are 9/16, 6/16 and 1/16. Add each
of the nine columns across type tables to reconstruct the corresponding
total, up to rounding. All atoms retain unit weight. Normalize
before [averaging](#frame-averaging).

With T retained types and K shells, each worker stores K × (1 + T(T+1)/2)
bins, limited to 1,000,000 per frame. The mean uses the same number of
accumulator rows. Increase the bin width, reduce the cutoff or omit
`--type-partials` if the calculation exceeds this limit.

## Concurrent frames

For calculations the main thread reads and validates the trajectory.
It queues selected frames as they arrive using the same [worker pool](../src/WorkerThreads.cpp)
as FreeVolume and TraceHBonds. On Linux, [NumberOfCPUs](../src/cpu.h)
checks `SLURM_CPUS_PER_TASK`, then `SLURM_CPUS_ON_NODE`, then CPU affinity
and online CPU count. Selection-only checks start no workers.

There is one [job slot](../src/PairJob.h) per worker plus the snapshot being
read. Each job has its own coordinates, grid and histogram. Workers share
read-only molecule IDs and release coordinates before returning a result.
When the slots fill, the reader waits for the earliest outstanding frame
before reusing its slot. More workers can increase memory use, particularly
with fine radial bins.

The coordinator writes tables or accumulates sums in trajectory order even
when a later job finishes first. It drains every queued job on error and
suppresses the mean and final count. Discard partial per-frame tables.

## Periodic pair search

Each selected frame gets a fresh [periodic grid](../src/PeriodicGrid.h)
using its own box lengths and the search cutoff, independent of the radial
bin width. The grid uses at most the integer part of side length divided
by cutoff on each axis. Rounding safeguards and a storage cap may reduce
that number. Cells are at least as wide as the cutoff.

For each atom, visit its cell and the adjacent cells, wrapping at the box
faces. Visit each cell once even when the two neighbors coincide. Consider
only earlier topology indices and apply the same minimum-image distance
and exclusive cutoff as the exhaustive calculation. With three or fewer
cells on every axis, all pairs remain candidates. If a coordinate lies
outside the interval from minus one to two box lengths relative to the
origin (upper end excluded), use exhaustive enumeration for the frame
to avoid losing precision when assigning cells.

## Frame averaging

```bash
PairDist -i system.data -t run.dump --molecules-from-bonds --frames 1-101:10 \
  --bin-width 0.1 --rmax 10 > mean.dat
```

This example averages 11 frames. For each shell, normalize the counts
using that frame's volume, including the background term in G(r). For
each of the nine resulting columns, add the values in trajectory order
and divide by the number of distinct selected frames. Each frame
contributes once, regardless of volume or timestep spacing. The radius
grid is fixed. Averaging raw counts and applying one density can give
different results when the box changes.

The mean uses nine long-double sums per bin and retains no frame history.
Only emit the mean after validating the entire trajectory and selection.
With `--per-frame`, emit tables in trajectory order and omit the mean.
A later error can leave partial tables. Check the exit status before use.

## Frame selection

Pass `-i DATA -t DUMP` and exactly one of `--molecules-from-file RANGES`, `--molecules-from-ids`
or `--molecules-from-bonds`. The count on stderr includes all molecules before type selection.
See [molecule sources](../README.md#molecule).
Use `--verbose` to see selected frame numbers and their signed timesteps.

| Option | Selected frame numbers |
| --- | --- |
| Omitted or `--frames all` | Every frame in file order |
| `--frames 100` | The hundredth frame |
| `--frames 1,25,50` | 1, 25 and 50 |
| `--frames 100-500` | 100 through 500 inclusive |
| `--frames 100-500:10` | 100, 110, …, 500 |
| `--frames 5,1-10:4` | 1, 5 and 9 |

Specify the option once. Use positive decimal integers without spaces.
Each stride starts at the lower bound and stops before exceeding the
upper bound. Only the frame numbers reached must exist. Duplicate and
overlapping terms select a frame once in file order. The reader validates
even skipped frames through the end of the stream. A missing requested
frame or a read error returns status 1 and suppresses the final count.
Earlier verbose messages can still appear.

## Streaming input

[PD02](../TASKS.md#pd02-reusable-lammps-frame-reader) adds
[ReadLAMMPSFrames](../src/ReadLAMMPS.h) to TraceCore. Pass the topology
and matching index from ReadLAMMPSConnections. The reader assigns each
atom's snapshotIndex, so keep the topology stable and exclusive to the
reader for the duration of the call. No analysis workers are required.

The visitor receives a complete LammpsFrame in file order. Use its one-based
number for frame selection. The signed timestep may differ from that number.
The dump must declare `ITEM: BOX BOUNDS pp pp pp` and begin its atom columns
with `id mol x y z` or `id mol xs ys zs`. The reader ignores dump molecule
values, subtracts the lower bounds from Cartesian positions and converts
scaled positions using the current side lengths. Coordinates follow topology
order. The frame also retains the original lower bounds.

Return true to continue, including for unselected frames. Move the frame
to keep it beyond the visit. Returning false aborts the read. Only report
success after the reader returns true, since malformed later frames and
incomplete compressed trailers can invalidate a run after earlier visits.

## Continuous definitions

PairDist uses the notation and continuous definitions in Marcin Wojdyr's
[Debyer documentation, “Direct-space patterns”](https://debyer.readthedocs.io/en/latest/#direct-space-patterns)
with unit weights for every atom. Debyer credits *Underneath the Bragg
Peaks* for the names and symbols.

We ran [Debyer 0.3](https://github.com/wojdyr/debyer) separately to
validate the total R(r), g(r) and G(r) curves. PairDist implements the
calculation in [TraceCore](../src/PairDistribution.cpp) using its own
[finite-bin normalization](#finite-bins). Its molecular components and
type contributions were checked against independent pair counts.

Let $N$ be the number of retained atoms,
$V=L_x L_y L_z$ the frame volume and $\rho=N/V$ its mean number density.
For positive radius, using the distance $d_{ij}$ between distinct atoms,

$$
R(r)=\frac{2}{N}\sum_{i<j}\delta(r-d_{ij}),\qquad
g(r)=\frac{R(r)}{4\pi\rho r^2},\qquad
G(r)=4\pi r\rho\,[g(r)-1].
$$

$R$ counts neighbors per atom per unit radius, $g$ is the pair distribution
relative to uniform density and $G$ is the reduced pair distribution.
Use the same length unit as the coordinates and cell for all distances,
bin widths and cutoffs. For inputs in Å, $R$ has units Å⁻¹, $g$ is
dimensionless and $G$ has units Å⁻². No scattering factors enter.

## Geometry and counts

- Require at least one atom, finite coordinates and a fully periodic
  orthorhombic box with finite positive side lengths. Use each selected
  frame's own box. Reject unsupported cells.
- For each axis of length $L$, replace the coordinate difference $x$
  by $x-L\,\mathrm{round}(x/L)$. Take the Euclidean length of the three
  wrapped components. Either sign at a half-box tie gives the same distance.
  This is the displacement convention in [Point.cpp](../src/Point.cpp).
- Require finite positive bin width $h$ and cutoff $c$ with
  $c\leq\min(L_x,L_y,L_z)/2$ in every selected frame. Reject an oversized
  cutoff. Keep one radial grid across selected frames.
- Start at zero. For each integer $k\geq0$ with $kh<c$, use
  $a=kh$, $b=\min((k+1)h,c)$, width $w=b-a$ and center $s=(a+b)/2$.
  Count $a\leq d_{ij}<b$. An internal edge belongs to the bin on its
  right. Exclude the cutoff itself. Shorten the last bin when needed,
  including the single bin when $h>c$. Emit empty bins too.
- Count each unordered pair inside the cutoff once and add two to its bin count $H$ for the
  two choices of central atom. Exclude self-pairs and extra periodic
  images. Include bonded neighbors and distinct atoms at the same position.
  Row order and molecule labels cannot change total counts.

## Finite bins

Use exact shell volume $S=4\pi(b^3-a^3)/3$ and report at $s$.

$$
R_k=\frac{H}{Nw},\qquad
g_k=\frac{H}{N\rho S},\qquad
G_k=4\pi s\rho\,(g_k-1).
$$

Integrating $R$ over the bin gives $H/N$. Thus $R_k$ is a radial average
and $g_k$ is a shell-volume average. The center value for $G_k$ approximates
the continuous function using this shell average. Even in the first bin
$s>0$. An empty bin gives $R_k=g_k=0$ and $G_k=-4\pi s\rho$.

These are PairDist's histogram choices. Since
$S=4\pi w(s^2+w^2/12)$, substituting $R_k$ directly into the continuous
formula at $s$ gives $g_k(1+w^2/(12s^2))$. The factor is 4/3 in the
first bin. Account for this distinction when comparing finite bins with
other software.

The sum of $R_k w$ is the mean number of neighbors inside the cutoff.
For independent uniform positions each distinct pair lands in a shell
with probability $S/V$. Hence the expected $g_k$ is $(N-1)/N$.
Keep $N/V$ in the denominator even for small systems.

## Comparing with Debyer

Debyer 0.3 evaluates the continuous expressions at the midpoint. For
the same unit-weight counts in equal-width shells, compare its three
total curves with these values derived from PairDist.

$$
R_D=R_k,\qquad g_D=g_k\left(1+\frac{w^2}{12s^2}\right),\qquad
G_D=G_k+4\pi s\rho(g_D-g_k).
$$

Apply the adjustment per frame using that frame's density. It affects
the pair term alone. Multiplying all of G by the factor would also
rescale the background. Use a cutoff divisible by the bin width for
this comparison. Keep PairDist's exact shell volume for normal use.

[PD10](../TESTING.md#pd10-independent-pairdist-validation) checked both
frames of the PIB and BigTest fixtures. All 128 shells agreed with Debyer
within its six-significant-digit output precision after conversion and
with double-precision distance calculations. Independent periodic counts
also matched each molecular component and type pair. Single-precision
square roots can move pairs across bin edges even in a build labeled
double precision.

## Molecular components

The selected [molecule source](../README.md#molecule) fixes membership by
atom ID for every frame. Ignore the dump's `mol` column. A pair with equal
assigned IDs contributes to $H_{\mathrm{intra}}$. All other pairs contribute
to $H_{\mathrm{inter}}$. Their sum gives $H$ for each shell.

Use each component count in the formulas for $R$ and $g$ with the same
retained atom count and frame density as the total. Subtract the uniform
background once, in the intermolecular term.

$$
G_{\mathrm{intra}}=4\pi s\rho\,g_{\mathrm{intra}},\qquad
G_{\mathrm{inter}}=4\pi s\rho\,(g_{\mathrm{inter}}-1).
$$

Thus each pair of components sums to its total up to rounding. Even
when all atoms belong to one molecule, $G_{\mathrm{inter}}=-4\pi s\rho$.
The two components describe contributions to the selected population.

## Hand-derived reference cases

Lengths below are in Å. The table gives exact coefficients $P=\pi g_k$
and $G_k=A-B\pi$ so no decimal rounding is required.

**Wrap.** In an $8\times10\times12$ cell use three atoms at
$x=0.25,7.75,1.75$ with $y=z=0$, $h=1$ and $c=2.5$. The three distances
are 0.5 across the periodic boundary, 1.5 and 2. The last distance lies
on an internal edge. Each shell receives one unordered pair. With
$\rho=1/320$, the three values of $b^3-a^3$ are 1, 7 and 61/8, so
$P=160/(b^3-a^3)$. The last half-width bin doubles $R_k$.

**Edge.** In an 8 Å cube use atoms at the origin and $(2,0,0)$,
$h=2$ and $c=4$. Only the second shell is occupied. Here $\rho=1/256$
and $P=192/(4^3-2^3)=24/7$ there. Moving the second atom to $(4,0,0)$
puts it at the excluded cutoff (**Limit**). Moving it to the origin
instead gives two directed neighbors in the first shell (**Overlap**).

**Corner.** In an 8 Å cube use the origin, $(0,7,7)$ and $(7,0,7)$.
All three minimum distances are $\sqrt{2}$. With $h=5$ and $c=4$ the
one shell receives six directed neighbors. Removing both noncentral
atoms leaves one atom and only the background term (**Solo**).

| Case | a | b | s | H | R | P | A | B |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Wrap | 0 | 1 | 1/2 | 2 | 2/3 | 160 | 1 | 1/160 |
| Wrap | 1 | 2 | 3/2 | 2 | 2/3 | 160/7 | 3/7 | 3/160 |
| Wrap | 2 | 5/2 | 9/4 | 2 | 4/3 | 1280/61 | 36/61 | 9/320 |
| Edge | 0 | 2 | 1 | 0 | 0 | 0 | 0 | 1/64 |
| Edge | 2 | 4 | 3 | 2 | 1/2 | 24/7 | 9/56 | 3/64 |
| Limit | 0 | 2 | 1 | 0 | 0 | 0 | 0 | 1/64 |
| Limit | 2 | 4 | 3 | 0 | 0 | 0 | 0 | 3/64 |
| Overlap | 0 | 2 | 1 | 2 | 1/2 | 24 | 3/8 | 1/64 |
| Overlap | 2 | 4 | 3 | 0 | 0 | 0 | 0 | 3/64 |
| Corner | 0 | 4 | 2 | 6 | 1/2 | 4 | 3/16 | 3/64 |
| Solo | 0 | 4 | 2 | 0 | 0 | 0 | 0 | 1/64 |

Run the [reference check](../TESTING.md#pd01-pairdist-reference-cases)
and the [executable checks](../TESTING.md#pd04-reference-pair-counting) together.
