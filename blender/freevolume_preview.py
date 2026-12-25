"""Preview one FreeVolume snapshot as a native Blender point cloud."""

import argparse
from array import array
import json
import math

import bpy

from hbond_presentation import add_object, collapse_collections, draw_cell
from hbond_scene import child


class Reader:
    """Stream the large arrays, leaving individual JSON values to the decoder."""

    def __init__(self, stream):
        self.stream = stream
        self.decoder = json.JSONDecoder()
        self.buffer = ""
        self.pos = 0

    def refill(self):
        block = self.stream.read(65536)
        if not block:
            return False
        self.buffer = self.buffer[self.pos:] + block
        self.pos = 0
        return True

    def peek(self):
        while True:
            while self.pos < len(self.buffer):
                char = self.buffer[self.pos]
                if char not in " \t\r\n":
                    return char
                self.pos += 1
            if not self.refill():
                return ""

    def expect(self, char):
        if self.peek() != char:
            raise ValueError(f"Expected {char!r} in FreeVolume JSON")
        self.pos += 1

    def value(self):
        self.peek()
        while True:
            try:
                value, end = self.decoder.raw_decode(self.buffer, self.pos)
            except json.JSONDecodeError:
                if len(self.buffer) - self.pos > 65536 or not self.refill():
                    raise
                continue
            # A number may have been split within its digits or exponent.
            if end == len(self.buffer) or self.buffer[end] in ".eE":
                if self.refill():
                    continue
            self.pos = end
            return value

    def items(self):
        self.expect("[")
        if self.peek() != "]":
            while True:
                yield
                if self.peek() == "]":
                    break
                self.expect(",")
        self.expect("]")

    def keys(self):
        self.expect("{")
        seen = set()
        if self.peek() != "}":
            while True:
                key = self.value()
                if not isinstance(key, str) or key in seen:
                    raise ValueError("Invalid or repeated JSON key")
                seen.add(key)
                self.expect(":")
                yield key
                if self.peek() == "}":
                    break
                self.expect(",")
        self.expect("}")


def number(value):
    return type(value) in (int, float) and math.isfinite(value)


def triple(values):
    return isinstance(values, list) and len(values) == 3 and all(map(number, values))


def read_groups(reader, keep, scale):
    coords, ids = array("f"), array("i")
    groups = set()
    for _ in reader.items():
        fields = {}
        count = None
        for key in reader.keys():
            if key != "locations":
                fields[key] = reader.value()
                continue
            count = 0
            for _ in reader.items():
                point = reader.value()
                if not triple(point):
                    raise ValueError("Expected three finite probe coordinates")
                if keep:
                    coords.extend(x / scale for x in point)
                count += 1
        gid = fields.get("id")
        if type(gid) is not int or not 0 <= gid < 2**31 or gid in groups:
            raise ValueError("Invalid or duplicate group ID")
        groups.add(gid)
        if type(fields.get("count")) is not int or count != fields["count"]:
            raise ValueError(f"Group {gid} count does not match locations")
        if keep:
            ids.extend(array("i", [gid]) * count)
    return coords, ids, len(groups)


def read_frame(reader, frame, scale):
    selected = None
    seen = set()
    for _ in reader.items():
        fields = {}
        points = None
        for key in reader.keys():
            if key == "freevolume":
                keep = frame is None or fields.get("frame", frame) == frame
                points = read_groups(reader, keep, scale)
            else:
                fields[key] = reader.value()
        source = fields.get("frame")
        if "frame" in fields and (type(source) is not int or source < 1):
            raise ValueError("Expected a positive integer frame ID")
        if source in seen:
            raise ValueError("Duplicate FreeVolume frame ID")
        seen.add(source)
        if len(seen) > 1 and (None in seen or frame is None):
            raise ValueError("Multiple frames require frame IDs and --frame ID")
        if frame is None or source == frame:
            selected = fields, points
    if reader.peek():
        raise ValueError("Unexpected data after FreeVolume frames")
    if not selected:
        raise ValueError("No matching frame ID. Omit --frame for a per-frame file")
    fields, points = selected
    if points is None:
        raise ValueError("Cell-only input has no probes. Use --analyze-pockets")
    return fields, points


def import_preview(filename, frame=None, scale=5.0):
    if frame is not None and (type(frame) is not int or frame < 1):
        raise ValueError("Expected a positive integer frame ID")
    if not number(scale) or scale <= 0:
        raise ValueError("Scale must be finite and positive")
    with open(filename, encoding="utf-8") as stream:
        fields, (coords, ids, groups) = read_frame(Reader(stream), frame, scale)
    box = fields.get("PBC", {})
    sides = box.get("xyz")
    if not triple(sides) or min(sides) <= 0 or box.get("angles") != [90, 90, 90]:
        raise ValueError("Expected a positive orthorhombic cell")
    radius = fields.get("probe", {}).get("size")
    if not number(radius) or radius <= 0:
        raise ValueError("Expected a finite positive probe size")
    if "resize" not in bpy.types.PointCloud.bl_rna.functions:
        raise RuntimeError("Point cloud preview requires Blender with PointCloud.resize (tested on 5.3.1)")

    scene = bpy.data.scenes.new("FreeVolume")
    root = child(scene.collection, "FreeVolume")
    collection = child(root, "Groups")
    draw_cell(child(root, "PBC"), [side / scale for side in sides])
    if "frame" in fields:
        root["source_frame"] = fields["frame"]
    root["group_count"] = groups
    root["probe_count"] = len(ids)
    root["probe_radius"] = radius
    for key in ("cell status", "pocket resolution", "fractional free volume"):
        if key in fields:
            root[key] = fields[key]
    if ids:
        cloud = bpy.data.pointclouds.new("Probes")
        cloud.resize(len(ids))
        cloud.attributes["position"].data.foreach_set("vector", coords)
        cloud.attributes.new("radius", "FLOAT", "POINT").data.foreach_set(
            "value", array("f", [radius / scale]) * len(ids))
        cloud.attributes.new("group_id", "INT", "POINT").data.foreach_set("value", ids)
        add_object(collection, "Probes", cloud)
    if bpy.context.window:
        bpy.context.window.scene = scene
        collapse_collections(scene)
        if not bpy.app.background:
            for area in bpy.context.window.screen.areas:
                if area.type == "VIEW_3D":
                    view = area.spaces.active.region_3d
                    view.view_location = tuple(side / scale / 2 for side in sides)
                    view.view_distance = 3 * max(sides) / scale
    print(f"Imported {scene.name} ({len(ids)} probes, {groups} groups)")
    return scene


def main(argv):
    parser = argparse.ArgumentParser(description="Preview FreeVolume pocket samples")
    parser.add_argument("-f", "--file", required=True, help="Plain FreeVolume JSON")
    parser.add_argument("--frame", type=int, help="Source frame ID in trajectory JSON")
    parser.add_argument("-s", "--scale", type=float, default=5, help="Divide lengths by this value")
    args = parser.parse_args(argv)
    import_preview(args.file, args.frame, args.scale)
