"""Run inside Blender with --factory-startup and --python-exit-code 1."""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bpy

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "blender"))
from hbond_scene import import_chains


def check(path):
    original = bpy.context.scene
    cube = original.objects["Cube"]
    material = bpy.data.materials.new("Keep")
    cube.data.materials.append(material)
    collision = bpy.data.collections.new("HBonds")
    original.collection.children.link(collision)

    box = {"PBC": {"xyz": [10, 20, 30], "angles": [90, 90, 90]}}
    chain = {"hbchain": [{"location": xyz} for xyz in
                         [[0, 0, 0], [2, 4, 6], [4, 6, 8]]]}
    path.write_text(json.dumps([chain, box]))
    first = import_chains(path, 2, 0.25)
    second = import_chains(path, 2, 0.25)
    assert first != second and first != original
    assert bpy.context.scene == second
    for scene in (first, second):
        collection, = scene.collection.children
        assert collection.name.startswith("HBonds") and collection != collision
        obj, = collection.objects
        assert obj.type == "CURVE" and obj.data.bevel_depth == 0.25
        spline, = obj.data.splines
        assert [tuple(p.co[:3]) for p in spline.points] == [
            (0, 0, 0), (1, 2, 3), (2, 3, 4)]

    path.write_text(json.dumps([box]))
    empty = import_chains(path, 2, 0.25)
    assert not empty.objects
    count = len(bpy.data.scenes)
    for records, scale, radius in [
            ([chain, {"hbchain": [{}, {}]}], 2, 1),
            ([{"PBC": {}, "probe": {"size": 1}}], 2, 1),
            ([chain], 0, 1), ([chain], 1, float("nan"))]:
        path.write_text(json.dumps(records))
        try:
            import_chains(path, scale, radius)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid input accepted")
        assert len(bpy.data.scenes) == count and bpy.context.scene == empty
    assert original.objects["Cube"] == cube
    assert cube.data.materials[-1] == material
    assert not collision.objects
    print("Blender import checks passed")


with TemporaryDirectory(dir=root / "build/work/bl01") as directory:
    check(Path(directory) / "chains.json")
