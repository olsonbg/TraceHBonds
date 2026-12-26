#!/usr/bin/env python
"""Import TraceHBonds chains and optional chemical structure into Blender."""
# Copyright (c) 2015 Brian G. Olson

import argparse
import os
import sys
import time

import bpy


def main(argv):
    if bpy.app.version < (5, 0, 0):
        raise RuntimeError("TraceHBonds requires Blender 5.0 or newer")

    parser = argparse.ArgumentParser(prog="blender -P hbchain.py --",
                                     description="Render output from TraceHBonds")
    parser.add_argument("-f", "--file", required=True, help="TraceHBonds JSON file")
    parser.add_argument("-c", "--chemfile", help="Optional chemical structure JSON file")
    parser.add_argument("-r", "--radius", type=float, default=0.1,
                        help="Tube radius in Blender units (default %(default)s)")
    parser.add_argument("-n", "--numframes", type=int, default=120,
                        help="Camera orbit frames (default %(default)s)")
    parser.add_argument("-s", "--scale", type=float, default=5.0,
                        help="Divide coordinates by this value (default %(default)s)")
    parser.add_argument("-w", "--white", type=int, default=3,
                        help="Bond count at the white point of the palette (default %(default)s)")
    if not argv:
        parser.print_help()
        bpy.ops.wm.quit_blender()
        return

    args = parser.parse_args(argv)
    sys.path.insert(0, os.path.dirname(__file__))
    from hbond_scene import import_chains

    import_chains(args.file, args.scale, args.radius, args.numframes, args.white, args.chemfile)


if __name__ == "__main__":
    start = time.perf_counter()
    main(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])
    print("--- %s seconds ---" % (time.perf_counter() - start))
