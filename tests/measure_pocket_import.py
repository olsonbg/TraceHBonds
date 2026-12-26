"""Measure one Blender import in a fresh Linux process, excluding startup."""

import json
from pathlib import Path
import resource
import sys
from time import perf_counter

import bpy

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "blender"))
from freevolume_preview import main

args = sys.argv[sys.argv.index("--") + 1:]
before = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
start = perf_counter()
main(args)
elapsed = perf_counter() - start
peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss

scene = bpy.context.scene
root, = scene.collection.children
objects = root.children["Groups"].objects
assert scene.camera and root["probe_count"] > 0
faces = 0
if "--surface" in args:
    assert len(objects) == root["group_count"]
    assert sum(obj["probe_count"] for obj in objects) == root["probe_count"]
    for obj in objects:
        assert obj.type == "MESH" and (not obj["probe_count"] or obj.data.polygons)
        faces += len(obj.data.polygons)
else:
    cloud, = objects
    assert cloud.type == "POINTCLOUD" and len(cloud.data.points) == root["probe_count"]

print("BL12", json.dumps(dict(blender=bpy.app.version_string, args=args,
                              seconds=elapsed, before_kib=before, peak_kib=peak,
                              groups=root["group_count"], probes=root["probe_count"],
                              objects=len(objects), faces=faces)))
