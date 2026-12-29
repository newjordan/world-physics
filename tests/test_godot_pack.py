"""Check the distributable project layout without requiring Godot or Rust."""

import json
import subprocess
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]


class ProjectTests(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.folder = Path(scratch.name)
        self.site = self.folder / "samples" / "Coastal Outcrop"
        self.site.mkdir(parents=True)
        info = {
            "format": "world-physics-voxel-1",
            "seed": 8,
            "side": 16,
            "step_m": 2,
            "requested_cell": [1, 3],
        }
        (self.site / "tile.json").write_text(json.dumps(info))
        (self.site / "blocks.bin").write_bytes(bytes(16**3))
        (self.site / "terrain.glb").write_bytes(b"test mesh")
        (self.site / "LICENSE").write_bytes(b"sample notice")
        (self.site / "local.log").write_bytes(b"ignore")
        (self.site / "terrain.glb.import").write_bytes(b"ignore")

    def pack(self, source, target, ok=True):
        result = subprocess.run(
            [
                sys.executable,
                ROOT / "tools/godot_pack.py",
                source,
                self.folder / target,
            ],
            check=False,
            capture_output=True,
        )
        self.assertEqual(result.returncode == 0, ok, result.stderr)
        return self.folder / (target + ".zip")

    def test_reproducible_and_only_distributable_files(self):
        a = self.pack(self.site, "first")
        b = self.pack(self.site.parent, "second")
        self.assertEqual(a.read_bytes(), b.read_bytes())
        with ZipFile(a) as archive:
            self.assertEqual(archive.read("LICENSE"), (ROOT / "LICENSE").read_bytes())
            self.assertEqual(
                archive.read("tiles/coastal_outcrop/LICENSE"), b"sample notice"
            )
            self.assertIn("project.godot", archive.namelist())
            self.assertEqual(
                sorted(n for n in archive.namelist() if n.startswith("tiles/")),
                [
                    "tiles/coastal_outcrop/" + n
                    for n in ("LICENSE", "blocks.bin", "terrain.glb", "tile.json")
                ],
            )
        self.pack(self.site, "first", ok=False)
        self.assertEqual(a.read_bytes(), b.read_bytes())

    def test_incomplete_input_does_not_create_project(self):
        (self.site / "blocks.bin").write_bytes(bytes(2))
        archive = self.pack(self.site, "partial", ok=False)
        self.assertFalse(archive.exists())
        self.assertFalse((self.folder / "partial").exists())

    def test_surface_requires_paired_raster(self):
        path = self.site / "tile.json"
        info = json.loads(path.read_text())
        info["surface"] = {"side": 33}
        path.write_text(json.dumps(info))
        (self.site / "surface.glb").write_bytes(b"test smooth mesh")
        self.pack(self.site, "partial", ok=False)
        (self.site / "height.r16").write_bytes(bytes(2 * 33**2))
        with ZipFile(self.pack(self.site, "smooth")) as archive:
            self.assertIn("tiles/coastal_outcrop/height.r16", archive.namelist())


if __name__ == "__main__":
    unittest.main()
