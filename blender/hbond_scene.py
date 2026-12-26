"""Import TraceHBonds coordinates into an isolated Blender scene."""

import json
import math

import bpy

from hbond_presentation import collapse_collections, draw_cell, length_materials, setup_view
from hbond_structure import draw_structure, read_structure
from tubes import path_frames, tube


def read_chains(filename, scale):
    """Validate the entire input before creating any Blender data."""
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError("scale must be finite and positive")
    with open(filename, encoding="utf-8") as source:
        records = json.load(source)
    if not isinstance(records, list):
        raise ValueError("expected a TraceHBonds JSON array")

    sides = None
    chains = []
    for index, record in enumerate(records, 1):
        if not isinstance(record, dict):
            raise ValueError(f"expected an object at record {index}")
        if "PBC" in record and "hbchain" not in record:
            if "freevolume" in record or "probe" in record:
                raise ValueError("expected TraceHBonds input, found FreeVolume data")
            box = record["PBC"]
            xyz = box.get("xyz") if isinstance(box, dict) else None
            if (sides is not None or not isinstance(xyz, list) or len(xyz) != 3
                    or not all(type(x) in (float, int) and 0 < x / scale <= 3.4e38 for x in xyz)
                    or box.get("angles", [90] * 3) != [90] * 3):
                raise ValueError("expected one orthorhombic cell with positive lengths")
            sides = tuple(x / scale for x in xyz)
            continue
        atoms = record.get("hbchain")
        if not isinstance(atoms, list) or len(atoms) < 2:
            raise ValueError(f"expected a chain of at least two atoms at record {index}")
        points = []
        for number, atom in enumerate(atoms, 1):
            xyz = atom.get("location") if isinstance(atom, dict) else None
            if (not isinstance(xyz, list) or len(xyz) != 3 or
                    not all(type(x) in (float, int) and math.isfinite(x)
                            and abs(x / scale) <= 3.4e38 for x in xyz)):
                raise ValueError(f"invalid location at record {index}, atom {number}")
            points.append(tuple(x / scale for x in xyz))
        # Older JSON has no topology flag. Require matching coordinates
        # and matching atom labels. Never join distant periodic images.
        keys = ("location", "name", "molecule", "element", "forcefield", "ID")
        closed = all(atoms[0].get(k) == atoms[-1].get(k) for k in keys)
        try:
            chains.append((closed, len(atoms), list(path_frames(points, closed))))
        except ValueError as error:
            raise ValueError(f"record {index}: {error}") from error
    return chains, sides


def child(parent, name):
    collection = bpy.data.collections.new(name)
    parent.children.link(collection)
    return collection


def import_chains(filename, scale, radius, numframes=120, white=3, chemfile=None):
    if not math.isfinite(radius) or radius <= 0:
        raise ValueError("radius must be finite and positive")
    if not 1 <= numframes <= 1048573 or white < 1:
        raise ValueError("expected 1..1048573 frames and a positive white index")
    chains, sides = read_chains(filename, scale)
    positions = {}
    if chemfile is not None:
        molecules, positions, sides = read_structure(chemfile, scale, sides)
    materials = length_materials({count for _, count, _ in chains}, white)
    scene = bpy.data.scenes.new("TraceHBonds")
    root = child(scene.collection, "HBonds")
    groups = {False: child(root, "Chains"), True: child(root, "Loops")}
    lengths = {}
    for closed, count in sorted({(closed, n) for closed, n, _ in chains}):
        lengths[closed, count] = child(groups[closed], f"Length{count:03d}")
    loops = 0
    for index, (closed, count, frames) in enumerate(chains, 1):
        loops += closed
        name = f"Loop{index:04d}" if closed else f"Chain{index:04d}"
        vertices, faces = tube(frames, radius, closed)
        mesh = bpy.data.meshes.new(name)
        mesh.from_pydata(vertices, [], faces, shade_flat=False)
        mesh.materials.append(materials[count])
        mesh.update()
        obj = bpy.data.objects.new(name, mesh)
        obj["source_index"] = index
        obj["atom_count"] = count
        lengths[closed, count].objects.link(obj)

    if chemfile is not None:
        draw_structure(child(scene.collection, "Structure"), molecules, positions, scale)
    if sides:
        draw_cell(child(scene.collection, "PBC"), sides)
    centers = (point for _, _, path in chains for point, *_ in path)
    setup_view(scene, child(scene.collection, "Presentation"), centers, sides, radius,
               numframes, positions.values(), scale)
    if bpy.context.window:
        bpy.context.window.scene = scene
        collapse_collections(scene)
    print(f"Imported {len(chains) - loops} chains and {loops} loops into {scene.name}")
    return scene
