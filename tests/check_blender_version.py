"""Check both launchers reject old Blender before loading the importers."""

from pathlib import Path
import runpy
import sys
from types import SimpleNamespace
from unittest.mock import patch


scripts = Path(__file__).resolve().parents[1] / "blender"
for script in ("hbchain.py", "freevolume.py"):
    for version in ((2, 79, 0), (4, 5, 0)):
        bpy = SimpleNamespace(app=SimpleNamespace(version=version))
        with patch.dict(sys.modules, bpy=bpy), patch.object(sys, "argv", [script, "--", "-f", "unused"]):
            try:
                runpy.run_path(str(scripts / script), run_name="__main__")
            except RuntimeError as exc:
                assert "requires Blender 5.0 or newer" in str(exc), exc
            else:
                raise AssertionError((script, version))
print("Blender version guard checks passed")
