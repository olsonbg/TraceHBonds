"""Ball-and-stick overlay for TraceHBonds --jsonall structure files."""

import json
import math

import bmesh
import bpy
from mathutils import Vector

from hbond_presentation import add_object, material

# Legacy CPK colors and van der Waals radii in angstroms.
ELEMENTS = {
    "H": (1.20, "dddddd"), "C": (1.70, "222222"), "N": (1.55, "87ceeb"),
    "O": (1.52, "ff0d0d"), "F": (1.47, "1ff01f"), "Cl": (1.75, "1ff01f"),
    "Br": (1.70, "992200"), "I": (1.70, "6600bb"), "P": (1.80, "ff9900"),
    "S": (1.80, "dddd00"), "He": (1.40, "00ffff"), "Ne": (1.54, "00ffff"),
    "Ar": (1.70, "00ffff"), "Kr": (1.70, "00ffff"), "Xe": (1.70, "00ffff"),
    "Zn": (1.39, "dd77ff"), "Cu": (1.40, "dd77ff"), "Au": (1.66, "dd77ff"),
    "Ag": (1.72, "dd77ff"),
}


def read_structure(filename, scale, sides):
    with open(filename, encoding="utf-8") as source:
        records = json.load(source)
    if (not isinstance(records, list) or len(records) != 2
            or not all(isinstance(r, dict) for r in records)):
        raise ValueError("expected a --jsonall cell and molecule list")
    box = records[0].get("PBC")
    xyz = box.get("xyz") if isinstance(box, dict) else None
    if (not isinstance(xyz, list) or len(xyz) != 3
            or not all(type(x) in (int, float) and 0 < x / scale <= 3.4e38 for x in xyz)
            or box.get("angles", [90] * 3) != [90] * 3):
        raise ValueError("invalid orthorhombic structure cell")
    cell = tuple(x / scale for x in xyz)
    # The two writers use different output precisions.
    if sides and not all(math.isclose(a, b, rel_tol=1e-5, abs_tol=0.0001 / scale)
                         for a, b in zip(cell, sides)):
        raise ValueError("structure and chain cells differ")

    molecules = records[1].get("molecules")
    if not isinstance(molecules, list):
        raise ValueError("expected structure molecules")
    positions = {}
    for mol in molecules:
        if (not isinstance(mol, dict) or not isinstance(mol.get("name"), str)
                or not isinstance(mol.get("atoms"), list)
                or mol.get("numAtoms") != len(mol["atoms"])
                or not isinstance(mol.get("bonds"), list)):
            raise ValueError("invalid structure molecule or atom count")
        for atom in mol["atoms"]:
            number = atom.get("ID") if isinstance(atom, dict) else None
            if type(number) is not int or number < 0 or number in positions:
                raise ValueError(f"invalid or repeated atom ID {number}")
            point = atom.get("location")
            if (not isinstance(point, list) or len(point) != 3
                    or not all(type(x) in (int, float) and abs(x / scale) <= 3.4e38 for x in point)
                    or not isinstance(atom.get("element"), str)
                    or not isinstance(atom.get("name"), str)):
                raise ValueError(f"invalid structure atom {number}")
            positions[number] = Vector(tuple(x / scale for x in point))

    # Bonds can reference atoms in a later molecule. IDs need not be dense.
    for mol in molecules:
        for bond in mol["bonds"]:
            ids = bond.get("IDs") if isinstance(bond, dict) else None
            if (not isinstance(ids, list) or len(ids) != 2
                    or not all(type(i) is int and i in positions for i in ids)
                    or type(bond.get("order")) is not int or bond["order"] not in (1, 2, 3)):
                raise ValueError(f"invalid bond endpoints or order for {ids}")
            a, b = (positions[i] for i in ids)
            delta = b - a
            shift = Vector(tuple(round(d / length) * length for d, length in zip(delta, cell)))
            delta -= shift
            if not delta.length:
                raise ValueError(f"zero length bond {ids}")
            bond["delta"] = delta
            bond["wrapped"] = bool(shift.length)
    return molecules, positions, sides or cell


def template(element=None):
    bm = bmesh.new()
    if element is None:
        name, color = "Bond", (0.02, 0.02, 0.02)
        bmesh.ops.create_cone(bm, cap_ends=True, segments=12, radius1=1, radius2=1, depth=1)
    else:
        name = f"Element-{element}"
        color = tuple(c / 255 for c in bytes.fromhex(ELEMENTS.get(element, (1.70, "dd77ff"))[1]))
        bmesh.ops.create_uvsphere(bm, u_segments=16, v_segments=10, radius=1)
    for face in bm.faces:
        face.smooth = len(face.verts) <= 4
    mesh = bpy.data.meshes.new(name)
    bm.to_mesh(mesh)
    bm.free()
    mesh.materials.append(material(name, color))
    return mesh


def draw_structure(collection, molecules, positions, scale):
    spheres = {}
    cylinder = None
    radius = 0.06 / scale
    for mol in molecules:
        group = bpy.data.collections.new(mol["name"])
        collection.children.link(group)
        for atom in mol["atoms"]:
            element = atom["element"]
            if element not in spheres:
                spheres[element] = template(element)
            obj = add_object(group, atom["name"], spheres[element])
            obj["atom_id"] = atom["ID"]
            obj.location = positions[atom["ID"]]
            obj.scale = (ELEMENTS.get(element, (1.70, "dd77ff"))[0] / (5 * scale),) * 3

        for bond in mol["bonds"]:
            if cylinder is None:
                cylinder = template()
            i, j = bond["IDs"]
            a, b = positions[i], positions[j]
            delta = bond["delta"]
            centers = [a + delta / 2]
            if bond["wrapped"]:
                # Draw one half at each endpoint instead of crossing the cell.
                delta = delta / 2
                centers = [a + delta / 2, b - delta / 2]
            rotation = Vector((0, 0, 1)).rotation_difference(delta)
            step = delta.orthogonal().normalized() * (3 * radius)
            order = bond["order"]
            for center in centers:
                for k in range(order):
                    obj = add_object(group, f"Bond-{i}-{j}", cylinder)
                    obj.location = center + step * (k - (order - 1) / 2)
                    obj.rotation_mode = "QUATERNION"
                    obj.rotation_quaternion = rotation
                    obj.scale = (radius, radius, delta.length)
                    obj["order"] = order
