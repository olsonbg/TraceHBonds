"""Run inside Blender with --factory-startup and --python-exit-code 1."""

import json
from math import pi
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bmesh
import bpy
from mathutils import Vector

root = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(root / "blender"))
from hbond_scene import import_chains
from tubes import CAP_STEPS, SIDES


def check_tree(scene):
    root = scene.collection.children[0]
    assert root.name.split(".")[0] == "HBonds"
    groups = {g.name.split(".")[0]: g for g in root.children}
    assert set(groups) == {"Chains", "Loops"}
    objects = {}
    for kind, group in groups.items():
        seen = set()
        for bucket in group.children:
            length = bucket.name.split(".")[0]
            assert length not in seen and bucket.objects
            seen.add(length)
            for obj in bucket.objects:
                index = obj["source_index"]
                assert index not in objects and len(obj.users_collection) == 1
                assert obj.name.split(".")[0] == f"{kind[:-1]}{index:04d}"
                assert length == f'Length{obj["atom_count"]:03d}'
                assert not obj.hide_select
                objects[index] = obj
    assert len(objects) == len(root.all_objects)
    return objects


def check_mesh(obj, points, radius, closed=False):
    assert obj.type == "MESH"
    mesh = obj.data
    assert not mesh.validate()
    assert all(face.use_smooth for face in mesh.polygons)
    bm = bmesh.new()
    bm.from_mesh(mesh)
    assert all(edge.is_manifold and edge.is_contiguous for edge in bm.edges)
    assert all(v.is_manifold for v in bm.verts)
    assert all(face.calc_area() > 0 for face in bm.faces)
    assert len(bm.verts) - len(bm.edges) + len(bm.faces) == (0 if closed else 2)
    assert bm.calc_volume(signed=True) > 0
    bm.free()

    coords = [v.co for v in mesh.vertices]
    offset = 0 if closed else 1 + (CAP_STEPS - 1) * SIDES
    assert len(coords) == 2 * offset + len(points) * SIDES
    for i, point in enumerate(points):
        start = offset + i * SIDES
        ring = coords[start:start + SIDES]
        assert (sum(ring, Vector()) / SIDES - point).length < 1e-5
        assert all(abs((v - point).length - radius) < 1e-5 for v in ring)
    if closed:
        assert all(len(face.vertices) == 4 for face in mesh.polygons)
        return
    for vertices, end, neighbor in [(coords[:offset], points[0], points[1]),
                                    (coords[:-offset-1:-1], points[-1], points[-2])]:
        axis = (end - neighbor).normalized()
        assert (vertices[0] - end - radius * axis).length < 1e-5
        assert all((v - end).dot(axis) > 0 and
                   abs((v - end).length - radius) < 1e-5 for v in vertices)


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
        collection = scene.collection.children[0]
        assert collection.name.startswith("HBonds") and collection != collision
        obj = check_tree(scene)[1]
        check_mesh(obj, [Vector(p) for p in [(0, 0, 0), (1, 2, 3), (2, 3, 4)]], 0.25)

    cell, = [o for o in second.objects if o.type == "CURVE"]
    assert len(cell.data.splines) == 12
    corners = {tuple(p.co[:3]) for edge in cell.data.splines for p in edge.points}
    assert corners == {(x, y, z) for x in (0, 5) for y in (0, 10) for z in (0, 15)}
    assert second.world != original.world
    assert second.frame_end == 120 and second.render.film_transparent
    assert sum(o.type == "LIGHT" for o in second.objects) == 2
    pivot = second.camera.parent
    assert tuple(pivot.location) == (2.5, 5, 7.5)
    for frame in (1, 31, 61, 91, 121):
        second.frame_set(frame)
        assert abs(pivot.rotation_euler.y - (frame - 1) * pi / 60) < 1e-5
        direction = second.camera.matrix_world.to_quaternion() @ Vector((0, 0, -1))
        target = pivot.location - second.camera.matrix_world.translation
        assert direction.dot(target.normalized()) > 0.99999

    palette = [{"hbchain": [{"location": [x, 0, 0]} for x in range(n)]}
               for n in (3, 5, 7)]
    path.write_text(json.dumps(palette))
    colored = import_chains(path, 1, 0.1, numframes=24, white=2)
    assert colored.frame_end == 24
    blue, white, red = [obj.active_material.diffuse_color for obj in check_tree(colored).values()]
    assert blue[2] > blue[0] and red[0] > red[2]
    assert max(white[:3]) - min(white[:3]) < 0.01

    for points in [[(0, 0, 3), (0, 0, 0)],
                   [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)]]:
        atoms = [{"location": xyz} for xyz in points]
        path.write_text(json.dumps([{"hbchain": [atoms[0], *atoms]}]))
        scene = import_chains(path, 1, 0.1)
        check_mesh(check_tree(scene)[1], list(map(Vector, points)), 0.1)

    # Same length in both categories. The second path winds one box,
    # and the third returns to the same position with a different atom ID.
    loop = [(0, 0, 0), (2, 0, 0), (2, 2, 1), (0, 2, 0), (0, 0, 0)]
    winding = [(x, 0, 0) for x in (0, 2, 5, 7, 10)]
    records = [{"hbchain": [{"location": xyz} for xyz in points]}
               for points in (loop, winding, loop, loop)]
    records[2]["hbchain"][0]["ID"] = 1
    records[2]["hbchain"][-1]["ID"] = 2
    path.write_text(json.dumps(records + [box]))
    objects = check_tree(import_chains(path, 1, 0.1))
    assert objects[1].active_material == objects[2].active_material
    for index in (1, 4):
        assert objects[index].name.startswith("Loop")
        assert objects[index]["atom_count"] == 5
        check_mesh(objects[index], list(map(Vector, loop[:-1])), 0.1, True)
    for index in (2, 3):
        assert objects[index].name.startswith("Chain")
    check_mesh(objects[2], list(map(Vector, winding)), 0.1)

    path.write_text(json.dumps([box]))
    empty = import_chains(path, 2, 0.25)
    assert not check_tree(empty)
    count = len(bpy.data.scenes)
    for records, scale, radius in [
            ([chain, {"hbchain": [{}, {}]}], 2, 1),
            ([{"PBC": {}, "probe": {"size": 1}}], 2, 1),
            ([{"hbchain": [{"location": [0, 0, 0]}] * 2}], 1, 1),
            ([{"PBC": {"xyz": [10, 20, 0]}}], 1, 1),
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


with TemporaryDirectory(dir=root / "build/work/bl04") as directory:
    check(Path(directory) / "chains.json")

if "--" in sys.argv:
    filename = sys.argv[sys.argv.index("--") + 1]
    scene = import_chains(filename, 5, 0.1)
    chains = [d["hbchain"] for d in json.loads(Path(filename).read_text()) if "hbchain" in d]
    objects = check_tree(scene)
    assert len(objects) == len(chains)
    for index, chain in enumerate(chains, 1):
        obj = objects[index]
        closed = chain[0] == chain[-1]
        assert obj.name.startswith("Loop" if closed else "Chain")
        assert obj["atom_count"] == len(chain)
        points = [Vector(atom["location"]) / 5 for atom in chain]
        check_mesh(obj, points[:-1] if closed else points, 0.1, closed)
    print(f"Checked {len(chains)} reference meshes")
