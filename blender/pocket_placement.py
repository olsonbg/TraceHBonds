"""Periodic sphere placement in source units, following FreeVolume's GroupAxis."""

import numpy as np


def place_centers(xyz, sides, radius, placement, limit, gid):
    """Return centers and axes requiring a one-period mesh intersection."""
    clip = []
    for axis, length in enumerate(sides):
        values = xyz[:, axis]
        values %= length
        if placement == "unwrap":
            if values.max() - values.min() + 2 * radius < length:
                continue
            # Cut at the first widest internal gap, including exact tangency.
            positions = np.sort(values)
            gaps = np.diff(positions)
            if gaps.size and gaps.max() >= 2 * radius:
                cut = positions[gaps.argmax() + 1]
                values[values >= cut] -= length
                continue
        clip.append(axis)

    # Expand one axis at a time so edge and corner images are included.
    for axis in clip:
        length = sides[axis]
        low = xyz[:, axis] < radius
        high = length - xyz[:, axis] < radius
        size = len(xyz) + np.count_nonzero(low) + np.count_nonzero(high)
        if size > limit:
            raise ValueError(f"Group {gid} periodic images exceed --max-voxels")
        if size == len(xyz):
            continue
        plus, minus = xyz[low], xyz[high]
        plus[:, axis] += length
        minus[:, axis] -= length
        xyz = np.concatenate((xyz, plus, minus))
    return xyz, clip
