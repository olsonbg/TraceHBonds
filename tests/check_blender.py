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
        previous = 0
        for bucket in group.children:
            length = bucket.name.split(".")[0]
            count = int(length.removeprefix("Length"))
            assert count > previous and bucket.objects
            previous = count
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


def check_structure(path, box, chain):
    source = path.with_name("structure.json")
    atoms = [{"ID": i, "name": f"C{i}", "element": "C", "location": xyz}
             for i, xyz in [(90, [2, 4, 6]), (0, [0, 0, 0]), (7, [4, 6, 8]),
                            (42, [4, 6, 10]), (12, [9, 0, 0])]]
    atoms[-1]["element"] = "O"
    bonds = [{"IDs": [0, 90], "order": 1}, {"IDs": [90, 7], "order": 2},
             {"IDs": [7, 42], "order": 3}, {"IDs": [0, 12], "order": 1}]
    molecules = [{"name": "A", "numAtoms": 2, "atoms": atoms[:2], "bonds": bonds},
                 {"name": "B", "numAtoms": 3, "atoms": atoms[2:], "bonds": []}]
    source.write_text(json.dumps([box, {"molecules": molecules}]))
    scene = import_chains(path, 2, 0.25, chemfile=source)
    structure = scene.collection.children["Structure"]
    assert len(structure.children) == 2
    spheres = {obj["atom_id"]: obj for obj in structure.all_objects if "atom_id" in obj}
    assert set(spheres) == {0, 7, 12, 42, 90}
    assert spheres[0].data == spheres[90].data != spheres[12].data
    points = [spheres[i].location for i in (0, 90, 7)]
    assert points == [Vector(a["location"]) / 2 for a in chain["hbchain"]]
    check_mesh(check_tree(scene)[1], points, 0.25)
    sticks = [obj for obj in structure.all_objects if "order" in obj]
    assert len(sticks) == 8 and len({obj.data for obj in sticks}) == 1
    for i, j, count in [(0, 90, 1), (90, 7, 2), (7, 42, 3)]:
        group = [obj for obj in sticks if obj.name.startswith(f"Bond-{i}-{j}")]
        assert len(group) == count and len({tuple(o.location) for o in group}) == count
        a, b = spheres[i].location, spheres[j].location
        assert (sum((o.location for o in group), Vector()) / count - (a + b) / 2).length < 1e-5
        for obj in group:
            axis = obj.rotation_quaternion @ Vector((0, 0, obj.scale.z))
            assert (axis - (b - a)).length < 1e-5
    assert sorted(o.location.x for o in sticks if o.name.startswith("Bond-0-12")) == [-0.125, 4.625]

    before = len(bpy.data.scenes)
    for obj, key, bad in [(atoms[0], "ID", 7), (bonds[0], "IDs", [0, 999]),
                          (bonds[1], "order", 4), (box["PBC"], "xyz", [11, 20, 30])]:
        old = obj[key]
        obj[key] = bad
        source.write_text(json.dumps([box, {"molecules": molecules}]))
        obj[key] = old
        try:
            import_chains(path, 2, 0.25, chemfile=source)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid structure accepted")
        assert len(bpy.data.scenes) == before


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

    check_structure(path, box, chain)
    palette = [{"hbchain": [{"location": [x, 0, 0]} for x in range(n)]}
               for n in (7, 3, 5)]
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
    longer = loop[:-1] + [(-1, 2, 0), (-1, 0, 0), loop[0]]
    records.insert(0, {"hbchain": [{"location": xyz} for xyz in longer]})
    path.write_text(json.dumps(records + [box]))
    objects = check_tree(import_chains(path, 1, 0.1))
    assert objects[2].active_material == objects[3].active_material
    for index in (2, 5):
        assert objects[index].name.startswith("Loop")
        assert objects[index]["atom_count"] == 5
        check_mesh(objects[index], list(map(Vector, loop[:-1])), 0.1, True)
    for index in (3, 4):
        assert objects[index].name.startswith("Chain")
    check_mesh(objects[3], list(map(Vector, winding)), 0.1)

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


with TemporaryDirectory(dir=root / "build/work/bl06") as directory:
    check(Path(directory) / "chains.json")

if "--" in sys.argv:
    filename = sys.argv[sys.argv.index("--") + 1]
    args = sys.argv[sys.argv.index("--") + 1:]
    chemfile = args[1] if len(args) > 1 else None
    scene = import_chains(filename, 5, 0.1, chemfile=chemfile)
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

    if chemfile:
        records = json.loads(Path(chemfile).read_text())
        molecules = records[1]["molecules"]
        atoms = {(m["name"], a["name"]): a for m in molecules for a in m["atoms"]}
        structure, = [c for c in scene.collection.children if c.name.startswith("Structure")]
        locations = {o["atom_id"]: o.location for o in structure.all_objects if "atom_id" in o}
        assert len(locations) == sum(len(m["atoms"]) for m in molecules)
        for chain in chains:
            for atom in chain:
                position = locations[atoms[atom["molecule"], atom["name"]]["ID"]]
                for x, y, length in zip(atom["location"], position, records[0]["PBC"]["xyz"]):
                    assert abs((x - y * 5 + length / 2) % length - length / 2) < 0.001
        print(f"Verified periodic alignment against {len(locations)} atoms")
