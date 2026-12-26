"""Import one FreeVolume snapshot as a point cloud or group surfaces."""

import argparse
from array import array
import json
import math
from contextlib import nullcontext
from tempfile import TemporaryFile

import bpy
from mathutils import Vector

from hbond_presentation import add_object, collapse_collections, draw_cell, setup_view
from hbond_scene import child
from pocket_style import Palette, PocketStyle, sampling_status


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


def read_groups(reader, keep, scale, spool, limit, style):
    records = []
    palette = Palette(style.color_by, style.white)
    total = visible = selected = capped = 0
    statuses = array("i")
    coords, ids = array("d" if spool is not None else "f"), array("i")
    groups = set()
    for _ in reader.items():
        fields = {}
        count = None
        start = len(coords)
        for key in reader.keys():
            if key != "locations":
                fields[key] = reader.value()
                continue
            # With locations first, defer selection until all fields are validated.
            buffer = keep and style.matches(fields)
            count = 0
            for _ in reader.items():
                point = reader.value()
                if not triple(point):
                    raise ValueError("Expected three finite probe coordinates")
                if buffer and (spool is None or count < limit):
                    coords.extend(point if spool is not None else (x / scale for x in point))
                count += 1
        gid = fields.get("id")
        if type(gid) is not int or not 0 <= gid < 2**31 or gid in groups:
            raise ValueError("Invalid or duplicate group ID")
        groups.add(gid)
        if type(fields.get("count")) is not int or count != fields["count"]:
            raise ValueError(f"Group {gid} count does not match locations")
        total += count
        if not keep:
            continue
        if style.color_by == "volume" or style.min_volume is not None or style.max_volume is not None:
            if not number(fields.get("volume")) or fields["volume"] < 0:
                raise ValueError(f"Group {gid} requires a finite nonnegative volume")
        palette.include(fields)
        if not style.matches(fields):
            del coords[start:]
            continue
        visible += count
        selected += 1
        status = sampling_status(fields)
        capped += status == "capped"
        if spool is not None:
            if count > limit:
                raise ValueError(f"Group {gid} exceeds the --max-voxels probe buffer limit")
            # Keep only one group of coordinates in RAM, even when probe
            # radius and source frame ID appear after the group array.
            records.append((fields, spool.tell()))
            coords.tofile(spool)
            coords = array("d")
        else:
            ids.extend(array("i", [gid]) * count)
            code = {"converged": 1, "capped": 0}.get(status, -1)
            statuses.extend(array("i", [code]) * count)
            if style.color_by:
                records.append((count, fields[style.color_by]))
    stats = dict(source_group_count=len(groups), source_probe_count=total,
                 group_count=selected, probe_count=visible, capped_group_count=capped)
    if style.color_by:
        stats["color_by"] = style.color_by
        palette.apply_bounds(style)
        # A one-sided filter can exclude the entire source range.
        if palette.low <= palette.high:
            stats.update(color_min=palette.low, color_max=palette.high)
            if style.color_by != "id":
                stats["color_white"] = palette.midpoint
    return coords, ids, statuses, stats, records, palette


def read_frame(reader, frame, scale, spool, limit, style):
    selected = None
    seen = set()
    for _ in reader.items():
        fields = {}
        points = None
        for key in reader.keys():
            if key == "freevolume":
                keep = frame is None or fields.get("frame", frame) == frame
                points = read_groups(reader, keep, scale, spool, limit, style)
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


def import_preview(filename, frame=None, scale=5.0, *, surface=False, resolution=8,
                   max_voxels=16_000_000, max_faces=5_000_000, placement="exported",
                   style=PocketStyle(), numframes=120):
    if type(numframes) is not int or not 1 <= numframes <= 1048573:
        raise ValueError("Expected 1..1048573 animation frames")
    with TemporaryFile() if surface else nullcontext() as spool:
        return build_scene(filename, frame, scale, spool, resolution, max_voxels, max_faces, placement,
                           style, numframes)


def build_scene(filename, frame, scale, spool, resolution, max_voxels, max_faces, placement,
                style, numframes):
    if placement not in ("exported", "cell", "unwrap"):
        raise ValueError("Unknown pocket placement")
    if spool is None and placement != "exported":
        raise ValueError("Periodic placement requires --surface")
    if type(resolution) is not int or resolution < 4:
        raise ValueError("Resolution must be at least 4 voxels per radius")
    if type(max_voxels) is not int or max_voxels < 1:
        raise ValueError("Expected a positive voxel budget")
    if type(max_faces) is not int or max_faces < 1:
        raise ValueError("Expected a positive face budget")
    if frame is not None and (type(frame) is not int or frame < 1):
        raise ValueError("Expected a positive integer frame ID")
    if not number(scale) or scale <= 0:
        raise ValueError("Scale must be finite and positive")
    with open(filename, encoding="utf-8") as stream:
        fields, data = read_frame(Reader(stream), frame, scale, spool, max_voxels, style)
    coords, ids, statuses, stats, records, palette = data
    box = fields.get("PBC", {})
    sides = box.get("xyz")
    if not triple(sides) or min(sides) <= 0 or box.get("angles") != [90, 90, 90]:
        raise ValueError("Expected a positive orthorhombic cell")
    radius = fields.get("probe", {}).get("size")
    if not number(radius) or radius <= 0:
        raise ValueError("Expected a finite positive probe size")
    if spool is not None:
        from pocket_mesh import make_pockets
        pockets = make_pockets(spool, records, radius, scale, resolution, max_faces,
                               sides, placement, max_voxels)
    elif "resize" not in bpy.types.PointCloud.bl_rna.functions:
        raise RuntimeError("Point cloud preview requires Blender with PointCloud.resize (tested on 5.3.1)")

    scene = bpy.data.scenes.new("FreeVolume")
    root = child(scene.collection, "FreeVolume")
    collection = child(root, "Groups")
    cell = [side / scale for side in sides]
    draw_cell(child(root, "PBC"), cell)
    if "frame" in fields:
        root["source_frame"] = fields["frame"]
    for key, value in stats.items():
        root[key] = value
    root["probe_radius"] = radius
    for key in ("cell status", "cell stopping", "pocket resolution", "fractional free volume", "sampling"):
        if key in fields:
            root[key] = fields[key]
    if spool is not None:
        for obj, (group, _) in zip(pockets, records, strict=True):
            obj["sampling_status"] = sampling_status(group)
            if style.color_by:
                palette.paint_mesh(obj.data, group)
            collection.objects.link(obj)
    elif ids:
        cloud = bpy.data.pointclouds.new("Probes")
        cloud.resize(len(ids))
        cloud.attributes["position"].data.foreach_set("vector", coords)
        cloud.attributes.new("radius", "FLOAT", "POINT").data.foreach_set(
            "value", array("f", [radius / scale]) * len(ids))
        cloud.attributes.new("group_id", "INT", "POINT").data.foreach_set("value", ids)
        cloud.attributes.new("sampling_status", "INT", "POINT").data.foreach_set("value", statuses)
        if style.color_by:
            palette.paint_points(cloud, records)
        add_object(collection, "Probes", cloud)
    # Imported objects use identity transforms. Fit their bounds as well as
    # the cell so unwrapped groups stay visible throughout the orbit.
    scene.view_layers[0].update()
    corners = (Vector(corner) for obj in collection.objects for corner in obj.bound_box)
    setup_view(scene, child(root, "Presentation"), corners, cell, radius / scale, numframes)
    if bpy.context.window:
        bpy.context.window.scene = scene
        collapse_collections(scene)
        if not bpy.app.background:
            for area in bpy.context.window.screen.areas:
                if area.type == "VIEW_3D":
                    if style.color_by and spool is None:
                        # Solid shading ignores per-point color attributes.
                        area.spaces.active.shading.type = "MATERIAL"
                    view = area.spaces.active.region_3d
                    view.view_location = tuple(side / scale / 2 for side in sides)
                    view.view_distance = 3 * max(sides) / scale
    print(f"Imported {scene.name} ({stats['probe_count']} probes, {stats['group_count']} groups, "
          f"{stats['capped_group_count']} capped)")
    return scene


def main(argv):
    parser = argparse.ArgumentParser(description="Preview FreeVolume pocket samples")
    parser.add_argument("-f", "--file", required=True, help="Plain FreeVolume JSON")
    parser.add_argument("--frame", type=int, help="Source frame ID in trajectory JSON")
    parser.add_argument("-s", "--scale", type=float, default=5, help="Divide lengths by this value")
    parser.add_argument("-n", "--numframes", type=int, default=120, help="Camera orbit frames")
    parser.add_argument("--surface", action="store_true", help="Bake one mesh per group")
    parser.add_argument("--placement", choices=("exported", "cell", "unwrap"), default="exported",
                        help="Surface placement (default exported)")
    parser.add_argument("--resolution", type=int, default=8, help="Voxels per probe radius (minimum 4)")
    parser.add_argument("--max-voxels", type=int, default=16000000,
                        help="Per-group surface budget (default 16000000)")
    parser.add_argument("--max-faces", type=int, default=5_000_000,
                        help="Total output polygon budget (default 5000000)")
    parser.add_argument("--color-by", choices=("volume", "count", "id"), help="Source group field")
    parser.add_argument("-w", "--white", type=float,
                        help="White at this volume or count (default color range midpoint)")
    parser.add_argument("--group-id", type=int, action="append", help="Include this ID (repeatable)")
    for field, kind in (("count", int), ("volume", float)):
        for bound in ("min", "max"):
            parser.add_argument(f"--{bound}-{field}", type=kind,
                                help=f"Inclusive {field} filter and {field} color endpoint")
    args = parser.parse_args(argv)
    style = PocketStyle(args.color_by, frozenset(args.group_id) if args.group_id else None,
                        args.min_volume, args.max_volume, args.min_count, args.max_count, white=args.white)
    import_preview(args.file, args.frame, args.scale, surface=args.surface,
                   resolution=args.resolution, max_voxels=args.max_voxels, max_faces=args.max_faces,
                   placement=args.placement, style=style, numframes=args.numframes)
