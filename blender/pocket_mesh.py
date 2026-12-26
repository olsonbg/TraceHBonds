"""Bake one sparse signed-distance grid at a time into an editable pocket."""

import math

import bpy
import numpy as np

from pocket_placement import place_centers


def surface_nodes(tree, radius, resolution):
    for direction in ("INPUT", "OUTPUT"):
        tree.interface.new_socket(name="Geometry", in_out=direction, socket_type="NodeSocketGeometry")
    source = tree.nodes.new("NodeGroupInput")
    result = tree.nodes.new("NodeGroupOutput")
    points = tree.nodes.new("GeometryNodeMeshToPoints")
    grid = tree.nodes.new("GeometryNodePointsToSDFGrid")
    surface = tree.nodes.new("GeometryNodeGridToMesh")
    grid.inputs["Radius"].default_value = radius
    grid.inputs["Voxel Size"].default_value = radius / resolution
    surface.inputs["Threshold"].default_value = 0
    surface.inputs["Adaptivity"].default_value = 0
    tree.links.new(source.outputs[0], points.inputs["Mesh"])
    tree.links.new(points.outputs[0], grid.inputs["Points"])
    tree.links.new(grid.outputs[0], surface.inputs[0])
    # Smooth the SDF before clipping so that new cut faces stay flat.
    smooth = tree.nodes.new("GeometryNodeSetShadeSmooth")
    tree.links.new(surface.outputs["Mesh"], smooth.inputs[0])
    tree.links.new(smooth.outputs[0], result.inputs[0])


def check_budget(group, xyz, radius, resolution, limit):
    # Include periodic copies in both estimates before allocating the grid.
    width = 2 * (resolution + 3) + 2
    span = np.ptp(xyz, axis=0)
    box = math.prod(math.ceil(length * resolution / radius) + width for length in span)
    voxels = min(box, len(xyz) * width**3)
    if voxels > limit:
        raise ValueError(f"Group {group['id']} needs a budget of {voxels} voxels. "
                         "Lower --resolution or increase --max-voxels")


def clipping_box(scene, xyz, sides, radius, scale, clip):
    # Extend past the entire surface on axes with a finite unwrapped span.
    lo = xyz.min(axis=0) - 2 * radius
    hi = xyz.max(axis=0) + 2 * radius
    for axis in clip:
        lo[axis], hi[axis] = 0, sides[axis]
    corners = [[(hi if index & (1 << axis) else lo)[axis] / scale
                for axis in range(3)] for index in range(8)]
    mesh = bpy.data.meshes.new("Period")
    mesh.from_pydata(corners, [], [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4),
                                   (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)])
    box = bpy.data.objects.new("Period", mesh)
    scene.collection.objects.link(box)
    return box


def bake(scene, tree, coords, name, box):
    """Evaluate the SDF and optional closed intersection in the scratch scene."""
    centers = bpy.data.meshes.new("Probe centers")
    source = bpy.data.objects.new("Probe centers", centers)
    try:
        centers.vertices.add(len(coords) // 3)
        centers.vertices.foreach_set("co", coords)
        centers.update()
        scene.collection.objects.link(source)
        source.modifiers.new("Pocket", "NODES").node_group = tree
        if box is not None:
            cut = source.modifiers.new("One period", "BOOLEAN")
            cut.operation = "INTERSECT"
            cut.solver = "EXACT"
            cut.object = box
        with bpy.context.temp_override(scene=scene, view_layer=scene.view_layers[0]):
            deps = bpy.context.evaluated_depsgraph_get()
            mesh = bpy.data.meshes.new_from_object(source.evaluated_get(deps))
    finally:
        bpy.data.objects.remove(source, do_unlink=True)
        bpy.data.meshes.remove(centers)
        if box is not None:
            data = box.data
            bpy.data.objects.remove(box, do_unlink=True)
            bpy.data.meshes.remove(data)
    if not mesh.polygons:
        bpy.data.meshes.remove(mesh)
        raise ValueError(f"{name} produced no surface")
    mesh.name = name
    return mesh


def make_pockets(stream, groups, radius, scale, resolution, max_faces, sides, placement, max_voxels):
    """Keep output detached until all conversions succeed."""
    scratch = bpy.data.scenes.new("Pocket conversion")
    tree = bpy.data.node_groups.new("Pocket SDF", "GeometryNodeTree")
    objects = []
    faces = 0
    try:
        surface_nodes(tree, radius / scale, resolution)
        for group, offset in groups:
            volume = group.get("volume")
            if type(volume) not in (int, float) or not math.isfinite(volume) or volume < 0:
                raise ValueError(f"Group {group['id']} requires a finite nonnegative volume")
            name = f"Group{group['id']:03d}"
            count = group["count"]
            clip = []
            image_count = 0
            if count:
                stream.seek(offset)
                xyz = np.fromfile(stream, dtype=np.float64, count=3 * count).reshape(-1, 3)
                if placement != "exported":
                    xyz, clip = place_centers(xyz, sides, radius, placement, max_voxels, group["id"])
                image_count = len(xyz) - count
                check_budget(group, xyz, radius, resolution, max_voxels)
                coords = (xyz / scale).astype(np.float32).ravel()
                box = clipping_box(scratch, xyz, sides, radius, scale, clip) if image_count else None
                del xyz
                mesh = bake(scratch, tree, coords, name, box)
                del coords
            else:
                mesh = bpy.data.meshes.new(name)
            obj = bpy.data.objects.new(name, mesh)
            objects.append(obj)
            faces += len(mesh.polygons)
            if faces > max_faces:
                raise ValueError(f"{name} brings the total to {faces} faces, exceeding "
                                 "--max-faces. Lower --resolution or use the point preview")
            obj["group_id"] = group["id"]
            obj["probe_count"] = count
            obj["placement"] = placement
            obj["periodic_images"] = image_count
            obj["period_axes"] = "".join("XYZ"[i] for i in clip)
            obj["probe_radius"] = radius
            obj["volume"] = float(group["volume"])
            obj["voxels_per_radius"] = resolution
            if "sampling" in group:
                obj["sampling"] = group["sampling"]
            if "status" in group:
                obj["status"] = group["status"]
        return objects
    except Exception:
        for obj in objects:
            mesh = obj.data
            bpy.data.objects.remove(obj)
            bpy.data.meshes.remove(mesh)
        raise
    finally:
        bpy.data.scenes.remove(scratch)
        bpy.data.node_groups.remove(tree)
