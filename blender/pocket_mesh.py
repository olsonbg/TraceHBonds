"""Bake one sparse signed-distance grid at a time into an editable pocket."""

from array import array
import math

import bpy
import numpy as np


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
    tree.links.new(surface.outputs["Mesh"], result.inputs[0])


def check_budget(groups, radius, resolution, limit):
    # Enclose the probe and a three-voxel band, rounding out at both ends.
    width = 2 * (resolution + 3) + 2
    for group, _, span in groups:
        volume = group.get("volume")
        if type(volume) not in (int, float) or not math.isfinite(volume) or volume < 0:
            raise ValueError(f"Group {group['id']} requires a finite nonnegative volume")
        box = math.prod(math.ceil(length * resolution / radius) + width for length in span)
        voxels = min(box, group["count"] * width**3)
        if voxels > limit:
            raise ValueError(f"Group {group['id']} needs a budget of {voxels} voxels. "
                             "Lower --resolution or increase --max-voxels")


def bake(scene, tree, coords, name):
    """Only the scratch object participates in the dependency graph."""
    centers = bpy.data.meshes.new("Probe centers")
    source = bpy.data.objects.new("Probe centers", centers)
    try:
        centers.vertices.add(len(coords) // 3)
        centers.vertices.foreach_set("co", coords)
        centers.update()
        scene.collection.objects.link(source)
        source.modifiers.new("Pocket", "NODES").node_group = tree
        with bpy.context.temp_override(scene=scene, view_layer=scene.view_layers[0]):
            deps = bpy.context.evaluated_depsgraph_get()
            mesh = bpy.data.meshes.new_from_object(source.evaluated_get(deps))
    finally:
        bpy.data.objects.remove(source, do_unlink=True)
        bpy.data.meshes.remove(centers)
    if not mesh.polygons:
        bpy.data.meshes.remove(mesh)
        raise ValueError(f"{name} produced no surface")
    mesh.name = name
    mesh.polygons.foreach_set("use_smooth", np.ones(len(mesh.polygons), dtype=bool))
    return mesh


def make_pockets(stream, groups, radius, scale, resolution, max_faces):
    """Keep output detached until all conversions succeed."""
    scratch = bpy.data.scenes.new("Pocket conversion")
    tree = bpy.data.node_groups.new("Pocket SDF", "GeometryNodeTree")
    objects = []
    faces = 0
    try:
        surface_nodes(tree, radius / scale, resolution)
        for group, offset, _ in groups:
            name = f"Group{group['id']:03d}"
            count = group["count"]
            if count:
                stream.seek(offset)
                coords = array("f")
                coords.fromfile(stream, 3 * count)
                mesh = bake(scratch, tree, coords, name)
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
