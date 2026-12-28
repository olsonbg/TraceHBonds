#!/usr/bin/env python3
"""Plot one to three PairDist distributions with NumPy and Matplotlib."""

# Edit this list for repeated use. Keep one to three paths, relative to the
# working directory or absolute. Command-line filenames override the list.
FILES = [
    "a-all.csv",
    "a-no-H.csv",
    "a-O-only.csv",
]
DISTANCE_LABEL = "r (Å)"  # Change the unit to match your LAMMPS coordinates.

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import AutoMinorLocator
import numpy as np


CURVES = (r"$g(r)$", r"$g_{\mathrm{intra}}(r)$", r"$g_{\mathrm{inter}}(r)$")
STYLES = (("#155b9e", "-"), ("#cf5016", "--"), ("#00816d", "-."))


def read_run(path):
    """Read the overall distribution, skipping any appended type-pair tables."""
    def rows(stream):
        partial = False
        for line in stream:
            if line.startswith("# Types "):
                partial = True
            elif line.startswith("# Frame ") and partial:
                raise ValueError("use mean output or select a single frame")
            if not partial:
                yield line

    with path.open() as stream:
        data = np.loadtxt(rows(stream), ndmin=2)
    if data.shape[1] != 10 or not data.size:
        raise ValueError("expected the ten-column PairDist distribution table")
    if not np.isfinite(data).all():
        raise ValueError("non-finite data in distribution")
    if np.any(np.diff(data[:, 0]) <= 0):
        raise ValueError("r must increase within one table. Omit --per-frame or select one frame")
    # PairDist writes r followed by R, g, G for total, intra and inter.
    return data[:, [0, 2, 5, 8]].T


def plot_runs(runs, labels):
    single = len(runs) == 1
    fig, axes = plt.subplots(1 if single else 3, 1, sharex=True, squeeze=False,
                             figsize=(8, 4.5 if single else 8), layout="constrained")
    axes = axes[:, 0]

    def draw(ax, x, y, index, label):
        color, style = STYLES[index]
        ax.plot(x, y, color=color, linestyle=style, linewidth=1.7, label=label,
                marker="o" if len(x) == 1 else None)

    if single:
        r, _, intra, inter = runs[0]
        draw(axes[0], r, intra, 0, CURVES[1])
        draw(axes[0], r, inter, 1, CURVES[2])
        axes[0].set_ylabel("Pair distribution")
        fig.suptitle(labels[0], parse_math=False)
    else:
        for k, ax in enumerate(axes):
            ax.set_ylabel(CURVES[k], fontsize=13)
            for i, run in enumerate(runs):
                draw(ax, run[0], run[k + 1], i, labels[i])

    axes[0].legend(loc="lower center", bbox_to_anchor=(0.5, 1), ncol=3,
                   frameon=False, handlelength=3)
    for ax in axes:
        ax.spines[:].set_visible(True)
        ax.xaxis.set_minor_locator(AutoMinorLocator())
        ax.yaxis.set_minor_locator(AutoMinorLocator())
        ax.tick_params(which="both", direction="in", top=True, right=True,
                       bottom=True, left=True)
        ax.tick_params(which="major", length=6)
        ax.tick_params(which="minor", length=3)
        ax.margins(x=0.015, y=0.08)
        ax.set_ylim(bottom=0)
    axes[-1].set_xlabel(DISTANCE_LABEL, fontsize=12)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("files", nargs="*", type=Path, help="override FILES in the script")
    parser.add_argument("--labels", nargs="+", help="one display name per file, after filenames")
    parser.add_argument("-o", "--output", type=Path, help="save PNG, PDF or SVG instead of showing")
    args = parser.parse_args()
    paths = args.files or [Path(name) for name in FILES]
    if not 1 <= len(paths) <= 3:
        parser.error("supply one to three PairDist files")
    labels = args.labels or [path.stem for path in paths]
    if len(labels) != len(paths):
        parser.error("supply one label per file")
    if len(set(labels)) != len(paths):
        parser.error("use --labels to give each run a distinct name")
    if args.output and args.output.resolve() in [path.resolve() for path in paths]:
        parser.error("output must differ from the inputs")
    runs = []
    for path in paths:
        try:
            runs.append(read_run(path))
        except (OSError, ValueError) as error:
            parser.error(f"{path}: {error}")
    fig = plot_runs(runs, labels)
    if args.output:
        fig.savefig(args.output, dpi=200, bbox_inches="tight")
    else:
        plt.show()


if __name__ == "__main__":
    main()
