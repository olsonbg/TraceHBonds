"""Check source-based pocket colors, filters and sampling in background Blender."""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bpy
from bpy_extras.object_utils import world_to_camera_view
from mathutils import Vector

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "blender"))
from freevolume_preview import import_preview, PocketStyle
from hbond_presentation import length_materials
from pocket_style import Palette


def check(path):
    groups = [
        dict(locations=[[2, 2, 2], [3, 2, 2]], id=0, volume=2, count=2,
             sampling={"converged": False}),
        dict(id=4, volume=5, count=1, locations=[[6, 2, 2]]),
        dict(id=32, volume=1, count=1, locations=[[8, 2, 2]])]
    frame = {"probe": {"size": 1}, "PBC": {"xyz": [12, 10, 8], "angles": [90]*3},
             "cell status": "converged", "pocket resolution": "unverified", "freevolume": groups}
    path.write_text(json.dumps([frame]))

    def load(style, **options):
        scene = import_preview(path, style=style, **options)
        root, = scene.collection.children
        assert root["cell status"] == "converged" and root["pocket resolution"] == "unverified"
        assert root["source_group_count"] == 3 and root["source_probe_count"] == 4
        return root, list(root.children[0].objects)

    root, (points,) = load(PocketStyle("volume"))
    attrs = points.data.attributes
    assert [s.value for s in attrs["sampling_status"].data] == [0, 0, -1, -1]
    colors = [tuple(c.color) for c in attrs["color"].data]
    assert colors[0] == colors[1] and len(set(colors)) == 3
    assert root["capped_group_count"] == 1
    assert root["color_white"] == 3
    chain = length_materials([3, 5, 7], white=2)
    blue, white, red = [tuple(mat.diffuse_color) for mat in chain.values()]
    assert colors[2:] == [red, blue]
    root, (points,) = load(PocketStyle("volume", white=2))
    assert tuple(points.data.attributes["color"].data[0].color) == white
    for field, pivot in (("volume", 1.25), ("count", 2)):
        palette = Palette(field, pivot)
        for value in (1, pivot, 5):
            palette.include({field: value})
        assert all(abs(a - b) < 1e-6 for a, b in zip(palette.rgb(pivot), white[:3], strict=True))
    uniform = Palette("count")
    uniform.include({"count": 7})
    assert uniform.rgb(7) == palette.rgb(2)
    style = PocketStyle("volume", frozenset([0, 4]), min_volume=2, max_volume=2,
                        min_count=2, max_count=2)
    for resolution in (4, 8):
        root, (obj,) = load(style, surface=True, resolution=resolution)
        assert root["group_count"] == 1 and root["probe_count"] == 2
        assert root["color_min"] == root["color_white"] == root["color_max"] == 2
        assert obj["sampling_status"] == "capped" and obj["group_id"] == 0
        assert tuple(obj.active_material.diffuse_color) == white

    root, (points,) = load(PocketStyle("volume", min_volume=2, max_count=2))
    assert (root["color_min"], root["color_white"], root["color_max"]) == (2, 3.5, 5)
    assert [tuple(c.color) for c in points.data.attributes["color"].data] == [blue, blue, red]
    root, (points,) = load(PocketStyle("volume", max_volume=3, min_count=2))
    assert (root["color_min"], root["color_white"], root["color_max"]) == (1, 2, 3)
    assert tuple(points.data.attributes["color"].data[0].color) == white
    root, objects = load(PocketStyle("count", min_count=0, max_count=4, white=1,
                                     min_volume=4), surface=True)
    assert (root["color_min"], root["color_white"], root["color_max"]) == (0, 1, 4)
    assert len(objects) == 1 and tuple(objects[0].active_material.diffuse_color) == white
    root, objects = load(PocketStyle("count", min_count=3))
    assert not objects and "color_min" not in root

    root, (points,) = load(PocketStyle("count", frozenset([4, 32])))
    assert [v.value for v in points.data.attributes["group_id"].data] == [4, 32]
    assert root["capped_group_count"] == 0
    assert len({tuple(v.color) for v in points.data.attributes["color"].data}) == 1
    root, (points,) = load(PocketStyle("count", min_count=2))
    assert [v.value for v in points.data.attributes["group_id"].data] == [0, 0]
    root, objects = load(PocketStyle("id"), surface=True)
    mats = {obj["group_id"]: obj.active_material for obj in objects}
    assert mats[0] == mats[32] and mats[0] != mats[4]
    # Excluded group zero exceeds the probe buffer even with locations first.
    root, objects = load(PocketStyle(max_count=0), surface=True, max_voxels=1)
    assert not objects and root["group_count"] == 0
    groups[0]["locations"][0] = [40, 2, 2]
    path.write_text(json.dumps([frame]))
    for surface in (False, True):
        scene = import_preview(path, scale=1, surface=surface, numframes=16)
        camera = scene.camera
        assert scene.frame_end == 16 and scene.render.engine == "CYCLES"
        lights = [obj for obj in scene.objects if obj.type == "LIGHT"]
        assert all(obj.parent == camera.parent and obj.data.type == "SUN" for obj in lights)
        assert sorted(round(obj.data.energy, 1) for obj in lights) == [1.1, 3.2]
        for frame_id in range(1, 17):
            scene.frame_set(frame_id)
            for point in ((41, 2, 2), (0, 0, 0), (12, 10, 8)):
                x, y, z = world_to_camera_view(scene, camera, Vector(point))
                assert 0 < x < 1 and 0 < y < 1 and camera.data.clip_start < z < camera.data.clip_end
    before = len(bpy.data.scenes)
    for options in (dict(color_by="id", white=2), dict(color_by="count", white=-1),
                    dict(color_by="volume", white=float("inf")), dict(min_count=-1), dict(min_volume=float("nan")),
                    dict(min_volume=3, max_volume=2), dict(group_ids={-1})):
        try:
            load(PocketStyle(**options))
        except ValueError:
            pass
        else:
            raise AssertionError(options)
    assert len(bpy.data.scenes) == before


with TemporaryDirectory() as directory:
    check(Path(directory) / "groups.json")
print("Pocket style checks passed")
