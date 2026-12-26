#!/usr/bin/env python
"""Import a FreeVolume snapshot into Blender."""

import os
import sys
import time

import bpy


def main(argv):
    if bpy.app.version < (5, 0, 0):
        raise RuntimeError("FreeVolume requires Blender 5.0 or newer")

    sys.path.insert(0, os.path.dirname(__file__))
    from freevolume_preview import main as preview

    preview(argv)


if __name__ == "__main__":
    start = time.perf_counter()
    main(sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else [])
    print("--- %s seconds ---" % (time.perf_counter() - start))
