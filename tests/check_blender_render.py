"""Inspect the two PNGs just rendered by tests/blender.sh inside Blender."""

import bpy
import numpy as np


def read_frame(frame):
    path = bpy.context.scene.render.frame_path(frame=frame)
    image = bpy.data.images.load(path, check_existing=False)
    try:
        width, height = image.size
        assert width == height == 512, path
        rgba = np.empty(width * height * 4, dtype=np.float32)
        image.pixels.foreach_get(rgba)
        rgba = rgba.reshape(height, width, 4)
    finally:
        bpy.data.images.remove(image)
    alpha = rgba[:, :, 3]
    assert not alpha[[0, -1], :].any() and not alpha[:, [0, -1]].any(), path
    assert (alpha > 0.5).mean() > 0.01, path
    return rgba


front = read_frame(1)
quarter = read_frame(31)
assert np.abs(front[:, :, 3] - quarter[:, :, 3]).mean() > 0.01
# Only the controlled fixture guarantees both extremes of the palette.
if bpy.context.scene.render.filepath.endswith("synthetic-####"):
    red, green, blue, alpha = front.transpose(2, 0, 1)
    assert ((alpha > 0.9) & (red > blue + 0.1)).sum() > 100
    assert ((alpha > 0.9) & (blue > red + 0.1)).sum() > 100
print("Rendered views passed")
