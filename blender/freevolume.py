#!/usr/bin/env python

import numpy as np
import json
import bpy
import mathutils
import math
# Import from the same directory this script is run from
import os
import sys
sys.path.append(os.path.dirname(__file__))

from diverging_map import ColorMapCreator

import time
start_time = time.time()

NumFrames = 120
Scale = 5.0
Radius = 0.1
WhiteIndex = 3


def recurLayerCollection(layerColl, collName):
    found = None
    if (layerColl.name == collName):
        return layerColl
    for layer in layerColl.children:
        found = recurLayerCollection(layer, collName)
        if found:
            return found


# Add PBC box, camera, and light source
def draw_box(box, scale):
    PBC = [x/scale for x in box["xyz"]]
    PBC_2 = [x/2 for x in PBC]

    # Empty object used for rotation/animation, placed at center of PBC box,
    # and will also be the parent of the camera and lamps.
    bpy.ops.object.empty_add(type='CUBE', radius=0.1, location=(PBC_2))
    bpy.context.object.name = 'RotationBox'
    rotation_box = bpy.data.objects['RotationBox']

    bpy.ops.mesh.primitive_cube_add(size=PBC[0], location=(PBC_2))
    bpy.ops.object.modifier_add(type='WIREFRAME')
    bpy.context.object.modifiers["Wireframe"].use_relative_offset = True
    bpy.context.object.modifiers["Wireframe"].use_even_offset = False
    bpy.context.object.name = 'PBC'

    # Add camera, looking down the z axis. RotationBox will be the parent, so
    # location is relative to 'RotationBox'
    camera_co = (0.0, 2.0*PBC_2[1], 10.0*PBC_2[2])
    # Angle the camera to it looks at the center of the PBC box (RotationBox)
    angle = -1.0 * math.atan(camera_co[1]/camera_co[2])
    bpy.ops.object.camera_add(align='VIEW',
                              location=camera_co,
                              rotation=(angle, 0, 0))
    bpy.context.object.name = 'Camera'
    bpy.data.objects['Camera'].parent = rotation_box

    # Add light source

    # Create new lamp datablock
    #  lamp_data = bpy.data.lamps.new(name="lamp-center", type='SUN')

    # Create new object with our lamp datablock
    #  lamp_object = bpy.data.objects.new(name="lamp-center",
    #                                     object_data=lamp_data)
    #  lamp_data.use_nodes = True
    bpy.ops.object.light_add(type='SUN', location=(0, 0, 10.1*PBC_2[2]))
    lamp_object = bpy.context.object
    lamp_object.name = 'lamp-center'
    lamp_object.data.use_nodes = True

    #  Link lamp object to the scene so it'll appear in this scene
    #  bpy.context.scene.objects.link(lamp_object)

    lamp_object.parent = rotation_box
    #  bpy.data.objects['lamp-center'].parent = rotation_box

    #  nodes = bpy.data.lamps['lamp-center'].node_tree.nodes
    #  nodes = bpy.data.objects['lamp-center'].node_tree.nodes
    nodes = lamp_object.data.node_tree.nodes
    # clear all nodes to start clean
    for node in nodes:
        nodes.remove(node)

    # create emission node
    node_emission = nodes.new(type='ShaderNodeEmission')
    node_emission.inputs[0].default_value = (1, 1, 1, 1)  # While RGBA
    node_emission.inputs[1].default_value = 3.0  # Strength
    node_emission.location = 0, 0

    # create output node
    node_output = nodes.new(type='ShaderNodeOutputMaterial')
    node_output.location = 200, 0

    # Link nodes
    #  links = bpy.data.lamps['lamp-center'].node_tree.links
    links = lamp_object.data.node_tree.links
    links.new(node_emission.outputs[0], node_output.inputs[0])

    # Give the PBC box its material
    ob = bpy.data.objects["PBC"]
    mat = bpy.data.materials["PBCMaterial"]
    if len(ob.material_slots) < 1:
        ob.data.materials.append(mat)
    else:
        ob.material_slots[0].material = mat
    ob.modifiers["Wireframe"].material_offset = 0


def selectCollection(name):
    # Collection switching an recurLayeCollection from:
    # https://blenderartists.org/t/create-new-objects-directly-in-custom-collection/1289477/2
    master_coll = bpy.context.view_layer.layer_collection
    current_coll = recurLayerCollection(master_coll, bpy.context.collection.name)
    target_coll_name = name
    target_coll = recurLayerCollection(master_coll, target_coll_name)

    if target_coll:
        bpy.context.view_layer.active_layer_collection = target_coll
    else:
    #   create a new collection in the master scene collection
        target_coll = bpy.data.collections.new(target_coll_name)
        bpy.context.scene.collection.children.link(target_coll)
        target_coll = recurLayerCollection(master_coll, target_coll_name)
        bpy.context.view_layer.active_layer_collection = target_coll

    return current_coll


def generate_colormap(num_low, num_high):
    # ColorMap for chain lengths
    RGB1  = np.array([ 59,  76, 192])
    RGB2  = np.array([180,   4,  36])
    WHITE = np.array([221, 221, 221])

    colormap1 = ColorMapCreator(RGB1,  WHITE, numColors=num_low,    quiet=True)
    colormap2 = ColorMapCreator(WHITE, RGB2,  numColors=num_high+1, quiet=True)

    ColorMap = colormap1.colorMap.tolist()[:] + colormap2.colorMap.tolist()[1:]

    for i, c in enumerate(ColorMap):
        c.append(1)

    return ColorMap


def material_nodes(mat, color):
    mat.use_nodes = True
    nodes = mat.node_tree.nodes

    # clear all nodes to start clean
    for node in nodes:
        nodes.remove(node)

    node_rgba = nodes.new(type='ShaderNodeRGB')
    node_rgba.outputs[0].default_value = color
    node_rgba.location = (-200, 400)

    node_rgbaBack = nodes.new(type='ShaderNodeRGB')
    node_rgbaBack.outputs[0].default_value = (0, 0, 0, 1)
    node_rgbaBack.location = (-200, 200)

    node_mix = nodes.new(type='ShaderNodeMixRGB')
    node_mix.inputs[0].default_value = 0.7
    node_mix.location = (0, 200)

    node_layerweight = nodes.new(type='ShaderNodeLayerWeight')
    node_layerweight.inputs[0].default_value = 0.5
    node_layerweight.location = (200, 500)

    node_bsdf1 = nodes.new(type='ShaderNodeBsdfDiffuse')
    node_bsdf1.inputs[1].default_value = 0.0
    node_bsdf1.location = (200, 350)

    node_bsdf2 = nodes.new(type='ShaderNodeBsdfDiffuse')
    node_bsdf2.inputs[1].default_value = 0.0
    node_bsdf2.location = (200, 200)

    node_fresnel = nodes.new(type='ShaderNodeFresnel')
    node_fresnel.inputs[0].default_value = 1.450
    node_fresnel.location = (400, 500)

    node_mixshader1 = nodes.new(type='ShaderNodeMixShader')
    node_mixshader1.location = (400, 350)

    node_glossy = nodes.new(type='ShaderNodeBsdfGlossy')
    node_glossy.inputs[0].default_value = (1, 1, 1, 1)
    node_glossy.inputs[1].default_value = 0.050
    node_glossy.location = (400, 200)

    node_mixshader2 = nodes.new(type='ShaderNodeMixShader')
    node_mixshader2.location = (600, 350)

    node_output = nodes.new(type='ShaderNodeOutputMaterial')
    node_output.location = (800, 350)

    links = mat.node_tree.links
    links.new(node_rgba.outputs[0], node_mix.inputs[1])
    links.new(node_rgba.outputs[0], node_bsdf1.inputs[0])
    links.new(node_rgbaBack.outputs[0], node_mix.inputs[2])
    links.new(node_mix.outputs[0], node_bsdf2.inputs[0])
    links.new(node_layerweight.outputs[1], node_mixshader1.inputs[0])
    links.new(node_bsdf1.outputs[0], node_mixshader1.inputs[1])
    links.new(node_bsdf2.outputs[0], node_mixshader1.inputs[2])
    links.new(node_fresnel.outputs[0], node_mixshader2.inputs[0])
    links.new(node_mixshader1.outputs[0], node_mixshader2.inputs[1])
    links.new(node_glossy.outputs[0], node_mixshader2.inputs[2])
    links.new(node_mixshader2.outputs[0], node_output.inputs[0])


# Make materials for objects:
#   1 for PBC box
#
def generate_materials(white_index):
    # The number of materials to generate
    mat_count = 10

    if mat_count < white_index:
        colormap = generate_colormap(mat_count, 0)
    else:
        colormap = generate_colormap(white_index, mat_count-white_index)

    # Generate textures
    for i in range(mat_count):
        mat_name = "FVMaterial{0:02d}".format(i)
        mat = bpy.data.materials.new(mat_name)
        material_nodes(mat, colormap[i])

    # Also add a material for the PBC box
    mat = bpy.data.materials.new("PBCMaterial")
    mat.diffuse_color = 0.0, 0.0, 0.0, 0.0
    # Don't want the PBC box to shine much at all when directly in the light
    mat.specular_intensity = 0.02


def draw_freeVolume(data, rProbe, scale):
    current_coll = selectCollection("FreeVolume")

    matIDmax=10;    # Total number of defined materials
    matID=0;

    for d in data:
        collName = "ID-{}".format(d["id"])
        tempColl = selectCollection(collName)
        count=d["count"];
        print("ID: {}; Hits: {}".format(d["id"], count))
        for location in d["locations"]:
            loc = [x/scale for x in location]
            #  print("D: {} -> {} [scale: {}]".format(location, loc, scale))
            bpy.ops.mesh.primitive_uv_sphere_add(radius=rProbe/scale, align='VIEW', location=loc)
            #  bpy.ops.mesh.primitive_uv_sphere_add(segments=3, ring_count=3, radius=rProbe/scale, align='VIEW', location=loc)
            bpy.context.object.name = collName
            print("D: {}".format(bpy.context.object.users_collection[0].name))

        bpy.ops.object.select_all(action='DESELECT')

        if count > 1:
            # Select first object in this collection. A Boolean modifier will be
            # added to this object
            bpy.data.objects[collName].select_set(True)
            bpy.context.view_layer.objects.active = bpy.data.objects[collName]

            bpy.ops.object.modifier_add(type='BOOLEAN')
            bpy.context.object.modifiers["Boolean"].operation = 'UNION'
            bpy.context.object.modifiers["Boolean"].solver = 'FAST'
            bpy.context.object.modifiers["Boolean"].operand_type = 'COLLECTION'
            bpy.context.object.modifiers["Boolean"].collection = bpy.data.collections[collName]

            bpy.ops.object.modifier_apply(modifier="Boolean")

            # Delete the individual objects now that the first has been
            # modified to represent this group as one.
            bpy.ops.object.select_all(action='DESELECT')
            bpy.ops.object.select_pattern(pattern='{}.*'.format(collName),
                                          case_sensitive=True,
                                          extend=False)
            # delete all selected objects
            bpy.ops.object.delete()


        # change focus back to FreeVolume collection
        bpy.context.view_layer.active_layer_collection = tempColl


        fv_coll = selectCollection("FV-Hits-{:04d}".format(count))
        ob=bpy.data.objects[collName]

        # Assign material to this object.
        mat = bpy.data.materials["FVMaterial{:02d}".format(matID)]

        matID += 1
        if matID >= matIDmax:
            matID = 0

        if ob.data is not None:
            if len(ob.material_slots) < 1:
                ob.data.materials.append(mat)
            else:
                ob.material_slots[0].material = mat
        else:
            print("Can not add material to object, no '.data' element")

        #  tempColl.collection.unlink(ob)
        #  fv_coll.collection.objects.link(ob)
        hitColl = bpy.data.collections.get("FV-Hits-{:04d}".format(count))
        hitColl.objects.link(ob)

        # Remove the temporary collection
        collection = bpy.data.collections.get(collName)
        bpy.data.collections.remove(collection)

    # change focus back to original collection
    bpy.context.view_layer.active_layer_collection = current_coll

    # Sort Collections
    collections = bpy.data.collections[:]
    collections.extend(scene.collection for scene in bpy.data.scenes)
    for col in collections:
        for c in sorted(col.children, key=lambda c: c.name):
            col.children.unlink(c)
            col.children.link(c)


def main():
    import sys       # to get command line args
    import argparse  # to parse options for us and print a nice help message

    # get the args passed to blender after "--", all of which are ignored by
    # blender so scripts may receive their own arguments
    argv = sys.argv

    if "--" not in argv:
        argv = []  # as if no args are passed
    else:
        argv = argv[argv.index("--") + 1:]  # get all args after "--"

    if bpy.app.version >= (5, 0, 0):
        from freevolume_preview import main as preview
        return preview(argv)

    # When --help or no args are given, print this help
    usage_text = "  blender --python " + __file__ + " -- [options]"

    parser = argparse.ArgumentParser(description="Render output from TraceHBonds",
                                     prog=usage_text)

    # Possible types are: string, int, long, choice, float and complex.
    parser.add_argument("-f", "--file", dest="filename", type=str,
                        metavar='FILE', required=True,
                        help="This file will be loaded")

    parser.add_argument("-c", "--chemfile", dest="chemfile", type=str,
                        metavar='FILE', required=False, default=None,
                        help="This file describes the full chemical structure")

    parser.add_argument("-r", "--radius", dest="radius", type=float,
                        required=False, default=Radius,
                        help="Radius of the tubes. (default: %(default)f)")

    parser.add_argument("-n", "--numframes", dest="frames", type=int,
                        required=False, default=NumFrames,
                        help="Number of frames rendered for animation. (default: %(default)d)")

    parser.add_argument("-s", "--scale", dest="scale", type=float,
                        required=False, default=Scale,
                        help="Scale coordinates down by this factor. (default: %(default)f)")

    parser.add_argument("-w", "--white", dest="white_index", type=int,
                        required=False, default=WhiteIndex,
                        help="Location of 'white' in the divergent colormap. From the shortest chain to WHITE_INDEX the color will go blue to white. From WHITE_INDEX to the longest chain the color will go white to red. (default: %(default)d)")

    if not argv:
        parser.print_help()
        bpy.ops.wm.quit_blender()
        return

    args = parser.parse_args(argv)

    # Load data
    print("Loading data.")
    json_data = open(args.filename).read()
    hb_data = json.loads(json_data)

    scene = bpy.context.scene

    # Use Cycles render engine
    scene.render.engine = 'CYCLES'
    scene.cycles.samples = 200
    scene.cycles.preview_samples = 20
    scene.cycles.blur_glossy = 0.50
    #  scene.world.horizon_color = (101/255.0, 123/255.0, 131/255.0)

    # Start with an empty scene
    bpy.ops.object.select_all(action='DESELECT')
    bpy.ops.object.select_all(action='TOGGLE')
    bpy.ops.object.delete(use_global=False)

    # Remove any materials which may be left
    for material in bpy.data.materials:
        bpy.data.materials.remove(material, do_unlink=True)

    generate_materials(args.white_index)

    rProbe=20;
    for data in hb_data:
        if "probe" in data:
            rProbe=data["probe"]["size"]
            print("rProbe: {}".format(rProbe))
        if "PBC" in data:
            #  print("L: {}".format(data["PBC"]))
            draw_box(data["PBC"], args.scale)
        if "freevolume" in data:
            draw_freeVolume(data["freevolume"],rProbe, args.scale)


if __name__ == "__main__":
    main()
    print("--- %s seconds ---" % (time.time() - start_time))
