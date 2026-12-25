"""Import TraceHBonds coordinates into an isolated Blender scene."""

import json
import math

import bpy

from tubes import capped_tube, path_frames


def read_chains(filename, scale):
    """Validate the entire input before creating any Blender data."""
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError("scale must be finite and positive")
    with open(filename, encoding="utf-8") as source:
        records = json.load(source)
    if not isinstance(records, list):
        raise ValueError("expected a TraceHBonds JSON array")

    chains = []
    for index, record in enumerate(records, 1):
        if not isinstance(record, dict):
            raise ValueError(f"expected an object at record {index}")
        if "PBC" in record and "hbchain" not in record:
            if "freevolume" in record or "probe" in record:
                raise ValueError("expected TraceHBonds input, found FreeVolume data")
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
        try:
            chains.append(list(path_frames(points)))
        except ValueError as error:
            raise ValueError(f"record {index}: {error}") from error
    return chains


def import_chains(filename, scale, radius):
    if not math.isfinite(radius) or radius <= 0:
        raise ValueError("radius must be finite and positive")
    chains = read_chains(filename, scale)
    scene = bpy.data.scenes.new("TraceHBonds")
    collection = bpy.data.collections.new("HBonds")
    scene.collection.children.link(collection)
    for index, frames in enumerate(chains, 1):
        name = f"Chain{index:04d}"
        vertices, faces = capped_tube(frames, radius)
        mesh = bpy.data.meshes.new(name)
        mesh.from_pydata(vertices, [], faces, shade_flat=False)
        mesh.update()
        collection.objects.link(bpy.data.objects.new(name, mesh))

    if bpy.context.window:
        bpy.context.window.scene = scene
    print(f"Imported {len(chains)} chains into {scene.name}")
    return scene
