"""Check the exact PD01 table independently of the production geometry."""

from fractions import Fraction
from itertools import permutations, product
from math import prod
from pathlib import Path


ORIGIN = (0, 0, 0)
CUBE = (8, 8, 8)
CASES = {
    "Wrap": ((8, 10, 12), [(Fraction(x, 4), 0, 0) for x in (1, 31, 7)], 1, Fraction(5, 2)),
    "Edge": (CUBE, [ORIGIN, (2, 0, 0)], 2, 4),
    "Limit": (CUBE, [ORIGIN, (4, 0, 0)], 2, 4),
    "Overlap": (CUBE, [ORIGIN, ORIGIN], 2, 4),
    "Corner": (CUBE, [ORIGIN, (0, 7, 7), (7, 0, 7)], 5, 4),
    "Solo": (CUBE, [ORIGIN], 5, 4),
}


def squared_distance(first, second, box):
    # All fixture positions are in the primary cell.
    return min(
        sum((x - y + shift * length) ** 2
            for x, y, shift, length in zip(first, second, image, box))
        for image in product((-1, 0, 1), repeat=3)
    )


def reference(box, positions, step, cutoff):
    n = len(positions)
    density = Fraction(n, prod(box))
    # Permutations distinguish atoms even when their positions coincide.
    distances = [squared_distance(i, j, box) for i, j in permutations(positions, 2)]
    left = Fraction(0)
    while left < cutoff:
        right = min(left + step, cutoff)
        center = (left + right) / 2
        width = right - left
        count = sum(left**2 <= d < right**2 for d in distances)
        radial = count / (n * width)
        # Compute pi*g via the mean squared radius across the bin.
        p = radial / (4 * density * (center**2 + width**2 / 12))
        background = 4 * center * density
        yield left, right, center, count, radial, p, background * p, background
        left = right


def main():
    document = Path(__file__).resolve().parents[1] / "docs" / "PairDist.md"
    header = "| Case | a | b | s | H | R | P | A | B |"
    lines = document.read_text(encoding="utf-8").splitlines()
    rows = {name: [] for name in CASES}
    for line in lines[lines.index(header) + 2:]:
        if not line.startswith("|"):
            break
        name, *values = line.strip("|").split("|")
        rows[name.strip()].append(tuple(Fraction(value.strip()) for value in values))

    for name, inputs in CASES.items():
        expected = list(reference(*inputs))
        if rows[name] != expected:
            raise SystemExit(f"{name} mismatch\nDocumented {rows[name]}\nCalculated {expected}")
    print(f"Verified {len(rows)} PairDist cases and {sum(map(len, rows.values()))} bins")


if __name__ == "__main__":
    main()
