"""Check Blender surfaces against the R09 replay and bounds JSON files."""

import json
from math import pi
from pathlib import Path
import sys

import bmesh
import bpy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "blender"))
from freevolume_preview import import_preview
from pocket_placement import place_centers


def check(path, mode, axes, images, exact):
    record, = json.loads(path.read_text())
    group, = record["freevolume"]
    sides = record["PBC"]["xyz"]
    before = len(bpy.data.meshes), len(bpy.data.objects), len(bpy.data.scenes)
    scene = import_preview(path, surface=True, placement=mode)
    assert len(bpy.data.meshes) == before[0] + 1
    assert len(bpy.data.objects) == before[1] + 6
    assert len(bpy.data.scenes) == before[2] + 1
    obj, = scene.collection.children[0].children[0].objects
    assert obj["group_id"] == group["id"] and obj["volume"] == group["volume"]
    assert obj["probe_count"] == group["count"] and obj["placement"] == mode
    assert obj["period_axes"] == axes and obj["periodic_images"] == images
    mesh = bmesh.new()
    try:
        mesh.from_mesh(obj.data)
        assert all(e.is_manifold for e in mesh.edges)
        volume = mesh.calc_volume(signed=True) * 5**3
        print(path.parent.name, mode, axes, images, volume)
        assert abs(volume / exact - 1) < 0.035
        xyz = np.array([tuple(v.co) for v in mesh.verts]) * 5
        for i, axis in enumerate("XYZ"):
            if axis in axes:
                assert xyz[:, i].min() >= -1e-5 and xyz[:, i].max() <= sides[i] + 1e-5
            else:
                assert np.ptp(xyz[:, i]) <= sides[i] + 1e-5
        if images:
            assert any(not f.smooth for f in mesh.faces)
        return volume
    finally:
        mesh.free()


def overlap(distance):
    # Intersection volume for spheres of radius 0.5.
    return pi / 12 * (2 + distance) * (1 - distance)**2


root = Path(sys.argv[sys.argv.index("--") + 1])
sphere = pi / 6
for case, axes, extra, cell_extra, expected in [
        ("branch", "", 0, 8, 4 * sphere - 3 * overlap(0.875)),
        ("seam", "", 0, 1, 16 * sphere),
        ("ring", "X", 1, 1, 16 * (sphere - overlap(0.75))),
        ("corner", "XY", 5, 5, 3 * sphere - 4 * overlap(0.75)),
        ("opposite-corner", "XY", 5, 5, 3 * sphere - 4 * overlap(0.75))]:
    path = root / "grid" / case / "fv-FreeVolume1.json"
    compact = check(path, "unwrap", axes, extra, expected)
    cell = check(path, "cell", "XYZ", cell_extra, expected)
    assert abs(compact - cell) < expected * 0.01

for case in ("uniform", "uniform-translated"):
    path = root / "bounds" / case / "fv-FreeVolume1.json"
    check(path, "unwrap", "", 0, 4.18412130)

# A winding x cycle and a finite y seam can occur in the same group.
sites = np.array([[i * 0.75, 0.1 if i % 2 else 7.9, 2.] for i in range(16)])
xyz, clip = place_centers(sites, [12, 8, 8], 0.5, "unwrap", 100, 3)
assert clip == [0] and len(xyz) == 17 and np.ptp(xyz[:, 1]) < 0.21

# Count all eight images for a site at the origin, even after a cell shift.
xyz, clip = place_centers(np.array([[10., -8., 0.]]), [10, 8, 9], 0.5, "cell", 8, 1)
assert len(np.unique(xyz, axis=0)) == 8
before = len(bpy.data.meshes), len(bpy.data.objects), len(bpy.data.scenes)
for limit, reason in [(4, "periodic images"), (60000, "budget")]:
    try:
        import_preview(root / "grid/branch/fv-FreeVolume1.json", surface=True,
                       placement="cell", max_voxels=limit)
    except ValueError as exc:
        assert reason in str(exc), exc
    else:
        raise AssertionError("Expected rejection of image expansion")
    assert before == (len(bpy.data.meshes), len(bpy.data.objects), len(bpy.data.scenes))
print("Periodic pocket checks passed")
