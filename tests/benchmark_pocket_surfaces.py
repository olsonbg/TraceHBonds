"""BL08. Run one conversion per fresh Linux Blender process (see TESTING.md)."""

import json
import math
import resource
import sys
import time

import bpy
import numpy as np


def geometry(method, step):
    tree = bpy.data.node_groups.new("Pocket", "GeometryNodeTree")
    for direction in ("INPUT", "OUTPUT"):
        tree.interface.new_socket(name="Geometry", in_out=direction, socket_type="NodeSocketGeometry")
    source = tree.nodes.new("NodeGroupInput")
    result = tree.nodes.new("NodeGroupOutput")
    points = tree.nodes.new("GeometryNodeMeshToPoints")
    tree.links.new(source.outputs[0], points.inputs["Mesh"])
    if method in ("density", "default"):
        grid = tree.nodes.new("GeometryNodePointsToVolume")
        grid.inputs["Resolution Mode"].default_value = "Size"
        grid.inputs["Density"].default_value = 1
        surface = tree.nodes.new("GeometryNodeVolumeToMesh")
        surface.inputs["Threshold"].default_value = 0.5 if method == "density" else 0.1
    else:
        grid = tree.nodes.new("GeometryNodePointsToSDFGrid")
        surface = tree.nodes.new("GeometryNodeGridToMesh")
        surface.inputs["Threshold"].default_value = 0
    grid.inputs["Radius"].default_value = 1
    grid.inputs["Voxel Size"].default_value = step
    surface.inputs["Adaptivity"].default_value = 0
    tree.links.new(points.outputs[0], grid.inputs["Points"])
    tree.links.new(grid.outputs[0], surface.inputs[0])
    tree.links.new(surface.outputs["Mesh"], result.inputs[0])
    return tree


def fixture(case):
    # A rectangular lattice allows exact nearest-center lookup by rounding.
    shape, spacing = {"single": ((1, 1, 1), 1.), "pair": ((2, 1, 1), 1.),
                      "large": ((48, 48, 48), 0.5)}[case]
    xyz = np.indices(shape, dtype=np.float32).reshape(3, -1).T * spacing
    return np.ascontiguousarray(xyz), np.array(shape) - 1, spacing


def measure(mesh, case, last, spacing):
    assert len(mesh.polygons) > 0, "No surface"
    edges = np.empty(len(mesh.loops), dtype=np.int32)
    mesh.loops.foreach_get("edge_index", edges)
    assert np.all(np.bincount(edges, minlength=len(mesh.edges)) == 2), "Open or non-manifold edge"
    vertices = np.empty((len(mesh.vertices), 3), dtype=np.float32)
    mesh.vertices.foreach_get("co", vertices.ravel())
    triangles = np.empty((len(mesh.loop_triangles), 3), dtype=np.int32)
    mesh.loop_triangles.foreach_get("vertices", triangles.ravel())
    a, b, c = vertices.astype(np.float64)[triangles].transpose(1, 0, 2)
    volume = np.einsum("ij,ij->", a, np.cross(b, c)) / 6
    assert volume > 0 and np.isfinite(volume)
    samples = np.concatenate((vertices, (a + b + c) / 3))
    nearest = np.clip(np.rint(samples / spacing), 0, last) * spacing
    error = np.abs(np.linalg.norm(samples - nearest, axis=1) - 1)
    stats = dict(triangles=len(triangles), volume=float(volume),
                 rms=float(np.sqrt(np.mean(error**2))), maximum=float(error.max()))
    if case != "large":
        # Center separation 1 removes two spherical caps of height 1/2.
        exact = 4 * math.pi / 3 if case == "single" else 9 * math.pi / 4
        stats["volume_percent"] = float(100 * (volume / exact - 1))
    return stats


def peak():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def run(method, case, resolution):
    assert method in ("density", "default", "sdf")
    xyz, last, spacing = fixture(case)
    mesh = bpy.data.meshes.new("Centers")
    mesh.vertices.add(len(xyz))
    mesh.vertices.foreach_set("co", xyz.ravel())
    mesh.update()
    obj = bpy.data.objects.new("Centers", mesh)
    bpy.context.scene.collection.objects.link(obj)
    bpy.context.view_layer.update()
    tree = geometry(method, 1 / resolution)
    baseline = peak()
    start = time.perf_counter()
    obj.modifiers.new("Surface", "NODES").node_group = tree
    deps = bpy.context.evaluated_depsgraph_get()
    surface = bpy.data.meshes.new_from_object(obj.evaluated_get(deps))
    seconds = time.perf_counter() - start
    stats = dict(method=method, case=case, resolution=resolution, probes=len(xyz),
                 seconds=seconds, baseline_mib=baseline, peak_mib=peak())
    stats.update(measure(surface, case, last, spacing))
    print("BL08", json.dumps(stats))


method, case, resolution = sys.argv[sys.argv.index("--") + 1:]
run(method, case, int(resolution))
