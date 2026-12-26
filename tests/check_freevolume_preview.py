"""Run in background Blender with factory settings and --python-exit-code 1."""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bpy
from mathutils import Vector

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "blender"))
from freevolume_preview import import_preview


def check(path):
    original = bpy.context.scene
    cube = original.objects["Cube"]
    box = {"PBC": {"xyz": [20, 12, 8], "angles": [90, 90, 90]},
           "probe": {"size": 0.75}, "cell status": "capped", "pocket resolution": "unverified"}
    groups = [{"locations": [[0, 1, 2], [19, 3, 4]], "count": 2, "id": 42},
              {"id": 5, "count": 0, "locations": []},
              {"id": 0, "count": 1, "locations": [[1, 1, 1]]}]
    single = dict(box, freevolume=groups)
    frames = [dict(box, frame=9, freevolume=[]), dict(single, frame=4)]
    path.write_text(json.dumps(frames))
    scene = import_preview(path, 4, 2)
    collection, = scene.collection.children
    assert collection["source_frame"] == 4 and collection["group_count"] == 3
    assert collection["probe_count"] == 3 and collection["probe_radius"] == 0.75
    assert collection["cell status"] == "capped" and collection["pocket resolution"] == "unverified"
    assert len(scene.objects) == 6
    obj, = collection.children["Groups"].objects
    assert obj.type == "POINTCLOUD"
    assert [i.value for i in obj.data.attributes["group_id"].data] == [42, 42, 0]
    for point, xyz in zip(obj.data.points, [[0, 1, 2], [19, 3, 4], [1, 1, 1]], strict=True):
        assert point.co == Vector(xyz) / 2 and point.radius == 0.375
    empty = import_preview(path, 9)
    assert len(empty.objects) == 5 and empty.collection.children[0]["probe_count"] == 0
    path.write_text(json.dumps([single]))
    assert "source_frame" not in import_preview(path).collection.children[0]
    assert original.objects["Cube"] == cube and len(scene.objects) == 6

    before = len(bpy.data.scenes)
    for data, frame, scale, reason in [
            (frames, None, 1, "--frame"), (frames, 1, 1, "matching"),
            (frames * 2, 4, 1, "Duplicate"), ([single], 1, 1, "matching"),
            ([box], None, 1, "--analyze-pockets"), ([single], None, 0, "Scale"),
            ([dict(single, freevolume=groups * 2)], None, 1, "group ID"),
            ([dict(single, freevolume=[dict(groups[0], count=1)])], None, 1, "count"),
            ([dict(single, freevolume=[dict(groups[0], locations=[[1, 2]])])], None, 1, "coordinates")]:
        path.write_text(json.dumps(data))
        try:
            import_preview(path, frame, scale)
        except ValueError as exc:
            assert reason in str(exc), exc
        else:
            raise AssertionError(reason)
        assert len(bpy.data.scenes) == before

    # Cross multiple input buffer boundaries without generating per-probe objects.
    n = 100000
    path.write_text(json.dumps([dict(box, freevolume=[
        {"id": 12, "count": n, "locations": [[1.25, 3, 4]] * n}])]))
    large = import_preview(path)
    assert len(large.objects) == 6
    cloud, = [obj.data for obj in large.objects if obj.type == "POINTCLOUD"]
    assert len(cloud.points) == n and cloud.points[-1].co.x == 0.25
    assert cloud.attributes["group_id"].data[-1].value == 12


with TemporaryDirectory() as directory:
    check(Path(directory) / "pockets.json")
print("FreeVolume preview checks passed")
