"""Source-based group selection and coloring for both pocket representations."""

from colorsys import hsv_to_rgb
from dataclasses import dataclass
import math

from hbond_presentation import material


@dataclass(frozen=True)
class PocketStyle:
    color_by: str | None = None
    group_ids: frozenset | None = None
    min_volume: float | None = None
    max_volume: float | None = None
    min_count: int | None = None
    max_count: int | None = None

    def __post_init__(self):
        if self.color_by not in (None, "id", "volume", "count"):
            raise ValueError("Unknown pocket color field")
        if self.group_ids is not None and any(
                type(i) is not int or not 0 <= i < 2**31 for i in self.group_ids):
            raise ValueError("Invalid group ID")
        for field, low, high in (("volume", self.min_volume, self.max_volume),
                                 ("count", self.min_count, self.max_count)):
            types = (int,) if field == "count" else (float, int)
            for value in (low, high):
                if value is not None and (type(value) not in types or
                                          not math.isfinite(value) or value < 0):
                    raise ValueError(f"Expected finite nonnegative {field} bounds")
            if low is not None and high is not None and low > high:
                raise ValueError(f"Minimum {field} exceeds maximum")

    def matches(self, group):
        # Also usable before locations, when only some fields may be known.
        if self.group_ids is not None and type(group.get("id")) is int:
            if group["id"] not in self.group_ids:
                return False
        for key, low, high in (("count", self.min_count, self.max_count),
                               ("volume", self.min_volume, self.max_volume)):
            if type(group.get(key)) in (int, float):
                if low is not None and group[key] < low:
                    return False
                if high is not None and group[key] > high:
                    return False
        return True


def sampling_status(group):
    if "status" in group:
        return group["status"]
    converged = group.get("sampling", {}).get("converged")
    return {True: "converged", False: "capped"}.get(converged, "unreported")


class Palette:
    def __init__(self, field):
        self.field = field
        self.low = math.inf
        self.high = -math.inf
        self.materials = {}

    def include(self, group):
        if self.field:
            value = group[self.field]
            self.low = min(self.low, value)
            self.high = max(self.high, value)

    def rgb(self, value):
        if self.field == "id":
            return hsv_to_rgb((value * 13 % 32) / 32, 0.9, 0.85)
        t = 0.5 if self.low == self.high else (value - self.low) / (self.high - self.low)
        t = round(32 * t) / 32
        blue, teal, gold = (0.025, 0.06, 0.65), (0.01, 0.55, 0.4), (1, 0.7, 0.025)
        a, b = (blue, teal) if t <= 0.5 else (teal, gold)
        weight = 2 * t if t <= 0.5 else 2 * t - 1
        return tuple(x + (y - x) * weight for x, y in zip(a, b))

    def paint_mesh(self, mesh, group):
        rgb = self.rgb(group[self.field])
        if rgb not in self.materials:
            self.materials[rgb] = material(f"Pocket {self.field} {len(self.materials)}", rgb)
        mesh.materials.clear()
        mesh.materials.append(self.materials[rgb])

    def paint_points(self, cloud, runs):
        import numpy as np

        colors = np.empty((len(cloud.points), 4), dtype=np.float32)
        start = 0
        for count, value in runs:
            colors[start:start + count] = (*self.rgb(value), 1)
            start += count
        attr = cloud.attributes.new("color", "FLOAT_COLOR", "POINT")
        attr.data.foreach_set("color", colors.ravel())
        mat = material(f"Pocket {self.field}", (1, 1, 1))
        tree = mat.node_tree
        node = tree.nodes.new("ShaderNodeAttribute")
        node.attribute_name = attr.name
        tree.links.new(node.outputs["Color"], tree.nodes["Principled BSDF"].inputs["Base Color"])
        cloud.materials.append(mat)
