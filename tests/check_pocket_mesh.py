"""Blender 5.3.1 group surface regressions, run with factory settings."""

import json
from math import pi
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bmesh
import bpy
from mathutils import Vector

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "blender"))
from freevolume_preview import import_preview


def inventory():
    return tuple(len(items) for items in (bpy.data.objects, bpy.data.meshes, bpy.data.scenes,
                                         bpy.data.collections, bpy.data.node_groups))


def geometry(obj, volume, centers):
    assert obj.type == "MESH" and not obj.modifiers
    mesh = bmesh.new()
    try:
        mesh.from_mesh(obj.data)
        assert all(e.is_manifold for e in mesh.edges)
        assert all(f.smooth for f in mesh.faces)
        assert abs(mesh.calc_volume(signed=True) / volume - 1) < 0.03
        for v in mesh.verts:
            distance = min((v.co - center).length for center in centers)
            assert abs(distance - 0.5) < 0.02
    finally:
        mesh.free()


def check(path):
    original = bpy.context.scene
    sampling = {"converged": False, "samples": 17, "hits": 13}
    single = {"id": 42, "count": 1, "volume": 4.18879, "locations": [[8, 4, 2]]}
    pair = {"id": 2, "count": 2, "volume": 7.05, "locations": [[2, 2, 2], [3, 2, 2]],
            "sampling": sampling}
    empty = {"id": 9, "count": 0, "volume": 0, "locations": []}
    frame = {"freevolume": [single, pair, empty], "frame": 6, "probe": {"size": 1},
             "cell status": "capped", "pocket resolution": "unverified", "sampling": sampling,
             "PBC": {"xyz": [12, 10, 8], "angles": [90, 90, 90]}}
    path.write_text(json.dumps([dict(frame, frame=8, freevolume=[pair]), frame,
                                dict(frame, frame=3, freevolume=[])]))
    before = inventory()
    scene = import_preview(path, 6, 2, surface=True)
    assert len(bpy.data.node_groups) == before[-1]
    assert inventory()[:3] == (before[0] + 8, before[1] + 3, before[2] + 1)
    root, = scene.collection.children
    assert root["source_frame"] == 6 and root["group_count"] == 3 and root["probe_count"] == 3
    assert root["cell status"] == "capped" and root["pocket resolution"] == "unverified"
    assert root["sampling"].to_dict() == sampling
    objects = {obj["group_id"]: obj for obj in root.children["Groups"].objects}
    assert set(objects) == {2, 9, 42}
    assert objects[42].name == "Group042" and not objects[9].data.vertices
    assert objects[2]["volume"] == pair["volume"] and objects[2]["probe_count"] == 2
    assert objects[2]["probe_radius"] == 1 and objects[2]["voxels_per_radius"] == 8
    assert objects[2]["sampling"].to_dict() == sampling and "sampling" not in objects[42]
    geometry(objects[42], pi / 6, [Vector((4, 2, 1))])
    geometry(objects[2], 9 * pi / 32, [Vector((1, 1, 1)), Vector((1.5, 1, 1))])
    low = import_preview(path, 8, 2, surface=True, resolution=4)
    assert len(low.collection.children[0].children[0].objects[0].data.polygons) < len(objects[2].data.polygons)
    blank = import_preview(path, 3, surface=True)
    assert len(blank.objects) == 5 and not blank.collection.children[0].children[0].objects
    assert "Cube" in original.objects
    before = inventory()
    for options, message in [
            (dict(resolution=3), "Resolution"),
            (dict(max_voxels=14000), "Group 2"),
            (dict(max_faces=len(objects[42].data.polygons)), "Group002"),
            (dict(max_voxels=0), "voxel budget")]:
        try:
            import_preview(path, 6, 2, surface=True, **options)
        except ValueError as exc:
            assert message in str(exc), exc
        else:
            raise AssertionError(message)
        assert inventory() == before and bpy.context.scene == blank


with TemporaryDirectory() as directory:
    check(Path(directory) / "frames.json")
print("Pocket mesh checks passed")
