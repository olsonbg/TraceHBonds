"""Blender 5 materials, orthorhombic cell and rotating camera."""

from itertools import product
from math import atan, cos, hypot, sin, tan, tau

import bpy
from mathutils import Vector

from diverging_map import ColorMapCreator


def material(name, rgb):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*rgb, 1)
    mat.use_nodes = True
    shader = mat.node_tree.nodes.get("Principled BSDF")
    shader.inputs["Base Color"].default_value = mat.diffuse_color
    shader.inputs["Roughness"].default_value = 0.28
    return mat


def diverging_colors(longest, white):
    """Return the chain palette with a one-based neutral index."""
    pivot = min(white, longest)
    blue, neutral, red = (59, 76, 192), (221, 221, 221), (180, 4, 36)
    colors = ColorMapCreator(blue, neutral, numColors=pivot, quiet=True).colorMap.tolist()
    if white == 1:
        colors[0] = [c / 255 for c in neutral]
    if longest > pivot:
        hot = ColorMapCreator(neutral, red, numColors=longest - pivot + 1, quiet=True)
        colors.extend(hot.colorMap.tolist()[1:])
    return [tuple(rgb) for rgb in colors]


def length_materials(counts, white):
    # The original palette indexes hydrogen bonds, not atom records.
    longest = max((max(1, (n - 1) // 2) for n in counts), default=1)
    colors = diverging_colors(longest, white)
    return {n: material(f"Length{n:03d}", colors[max(0, (n - 3) // 2)])
            for n in counts}


def add_object(collection, name, data):
    obj = bpy.data.objects.new(name, data)
    collection.objects.link(obj)
    return obj


def draw_cell(collection, sides):
    wire = bpy.data.curves.new("PBC", "CURVE")
    wire.dimensions = "3D"
    wire.bevel_depth = min(sides) * 0.0025
    wire.materials.append(material("PBC", (0.002, 0.002, 0.002)))
    for corner in product(*[(0, length) for length in sides]):
        for axis in range(3):
            if corner[axis] == 0:
                end = list(corner)
                end[axis] = sides[axis]
                edge = wire.splines.new("POLY")
                edge.points.add(1)
                edge.points[0].co = (*corner, 1)
                edge.points[1].co = (*end, 1)
    add_object(collection, "PBC", wire)


def setup_view(scene, collection, points, sides, radius, frames, atoms=(), scale=1):
    scene.render.engine = "CYCLES"
    scene.cycles.samples = 64
    scene.render.resolution_x = scene.render.resolution_y = 1024
    scene.render.resolution_percentage = 100
    scene.render.film_transparent = True
    scene.view_settings.view_transform = "Standard"
    scene.world = bpy.data.worlds.new("TraceHBonds")
    scene.world.color = (0.22, 0.25, 0.30)

    center = Vector(sides) / 2 if sides else Vector()
    pivot = add_object(collection, "RotationBox", None)
    pivot.location = center
    pivot.empty_display_size = radius
    camera = add_object(collection, "Camera", bpy.data.cameras.new("Camera"))
    camera.parent = pivot
    tilt = atan(0.2)
    # Fit a square frame over a full Y orbit. For each point, maximize
    # depth + projected offset / tan(half FOV) over the four image edges.
    zoom = 1.05 / tan(camera.data.angle_x / 2)
    c, s = cos(tilt), sin(tilt)

    def fit(point):
        x, y, z = point - center
        radial = hypot(x, z)
        horizontal = s * y + radial * hypot(c, zoom)
        vertical = max((s + sign * c * zoom) * y + radial * abs(c - sign * s * zoom)
                       for sign in (-1, 1))
        return max(horizontal, vertical)

    distance = max((fit(point) for point in points), default=0)
    if sides:
        distance = max(distance, fit(Vector(sides)), fit(Vector()))
    distance += hypot(1, zoom) * max(radius, min(sides) * 0.0025 if sides else 0)
    distance = max(distance, max((fit(p) + hypot(1, zoom) * 0.36 / scale for p in atoms),
                                 default=0))
    camera.location = Vector((0, 0.2, 1)).normalized() * distance
    camera.rotation_euler.x = -tilt
    camera.data.clip_start = distance / 1000
    camera.data.clip_end = distance * 2
    scene.camera = camera
    for name, direction, energy in [("Key", (-0.5, 0.7, 1), 3.2),
                                    ("Fill", (1, -0.4, 0.3), 1.1)]:
        light = add_object(collection, name, bpy.data.lights.new(name, "SUN"))
        light.parent = pivot
        light.data.energy = energy
        light.data.angle = 0.25
        light.rotation_euler = Vector(direction).to_track_quat("Z", "Y").to_euler()

    scene.frame_start, scene.frame_end = 1, frames
    pivot.keyframe_insert("rotation_euler", index=1, frame=1)
    pivot.rotation_euler.y = tau
    pivot.keyframe_insert("rotation_euler", index=1, frame=frames + 1)
    animation = pivot.animation_data
    strip = animation.action.layers[0].strips[0]
    curve = strip.channelbag(animation.action_slot).fcurves[0]
    for key in curve.keyframe_points:
        key.interpolation = "LINEAR"
    scene.frame_set(1)


def collapse_collections(scene):
    """Wait for the new scene's Outliner tree to be drawn before folding it."""
    if bpy.app.background:
        return
    window = bpy.context.window

    def fold():
        if window.scene != scene:
            return
        for area in window.screen.areas:
            if area.type != "OUTLINER" or area.spaces.active.display_mode != "VIEW_LAYER":
                continue
            region = next(r for r in area.regions if r.type == "WINDOW")
            with bpy.context.temp_override(window=window, area=area, region=region):
                # Fold object data, objects, length buckets and both parents.
                for _ in range(6):
                    bpy.ops.outliner.show_one_level(open=False)

    bpy.app.timers.register(fold, first_interval=0.3)
