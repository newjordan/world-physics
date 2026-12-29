"""Exercise world assembly with minimal exports, without Godot or Rust."""

import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import world_pack as pack


class WorldTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.planet = self.root / "planet"
        self.tile = self.root / "input"
        self.planet.mkdir()
        self.tile.mkdir()
        for folder, names in [
            (self.planet, pack.PLANET_FILES),
            (self.tile, pack.TILE_FILES + pack.SURFACE_FILES),
        ]:
            for name in names:
                (folder / name).write_bytes(name.encode())
            (folder / "local.log").write_text("exclude this")
            (folder / "editor.import").touch()
        self.settings = {"seed": 22, "seal": "sample"}
        globe = {
            "format": "world-physics-planet-1",
            "seed": 22,
            "face": 32,
            "realm": self.settings,
        }
        region = dict(self.settings, format="world-physics-region-1")
        (self.planet / "planet.json").write_text(json.dumps(globe))
        (self.planet / "region.json").write_text(json.dumps(region))
        self.info = dict(
            self.settings,
            format="world-physics-voxel-1",
            side=16,
            step_m=4,
            surface={"model": "regional"},
            glb_origin_m=[100, 200, -50],
            requested_cell=[0, 0],
        )
        (self.tile / "tile.json").write_text(json.dumps(self.info))
        (self.tile / "height.r16").write_bytes(bytes(2 * 33**2))
        (self.tile / "blocks.bin").write_bytes(bytes(16**3))

    def generate(self, command, check):
        self.assertTrue(check)
        cmd = command[1]
        if cmd == "props":
            model_folder = Path(command[3])
            (model_folder / "models").mkdir(parents=True)
            (model_folder / "models.json").write_text('{"models":[{"id":"fir"}]}')
            (model_folder / "LICENSE").touch()
            for ext in ["glb", "vox", "png"]:
                (model_folder / "models" / ("fir." + ext)).touch()
        else:
            self.assertEqual(cmd, "habitat")
            layer = Path(command[3])
            layer.mkdir()
            (layer / "placements.json").write_text('{"instances":[]}')

    def build(self, name, *args):
        opts = pack.parser().parse_args(
            [
                str(self.root / name),
                "--planet",
                str(self.planet),
                "--tile",
                "Test Bay",
                str(self.tile),
                "--models",
                *args,
            ]
        )
        with patch.object(pack.subprocess, "run", self.generate):
            return pack.build(opts)

    def test_model_archive_and_project_agree(self):
        archive = self.build("world")
        again = self.build("again")
        self.assertEqual(archive.read_bytes(), again.read_bytes())
        models = self.root / "world-models.zip"
        self.assertEqual(
            models.read_bytes(), (self.root / "again-models.zip").read_bytes()
        )
        with ZipFile(archive) as full, ZipFile(models) as small:
            self.assertIn(b"journey.tscn", full.read("project.godot"))
            self.assertIn("scenes/.gdignore", full.namelist())
            self.assertIn("tiles/test_bay/height.r16", full.namelist())
            self.assertNotIn("project.godot", small.namelist())
            self.assertNotIn("tiles/test_bay/blocks.bin", small.namelist())
            self.assertFalse(
                any(n.endswith((".log", ".import")) for n in full.namelist())
            )
            self.assertEqual(small.read("LICENSE"), (ROOT / "LICENSE").read_bytes())
            for name in small.namelist():
                self.assertEqual(small.read(name), full.read(name))
            catalog = json.loads(small.read("catalog.json"))
            self.assertEqual(catalog["face"], 32)
            site = catalog["sites"][0]
            self.assertEqual(site["origin_east_up_south_m"], [100, -50, 200])
            self.assertEqual(site["instance_count"], 0)
            self.assertEqual(small.read(site["smooth"]), b"surface.glb")
            self.assertEqual(small.read(site["stepped"]), b"terrain.glb")
            for field in ["terrain_vox", "preview", "placements"]:
                self.assertIn(site[field], small.namelist())

    def test_invalid_input_and_name_collision_leave_no_output(self):
        with self.assertRaises(ValueError):
            self.build("duplicate", "--site", "test-bay", "2", "1", "8", "32")
        for key, value in [("seal", "other"), ("seed", 41), ("side", 17)]:
            bad = dict(self.info)
            bad[key] = value
            (self.tile / "tile.json").write_text(json.dumps(bad))
            with self.assertRaises(ValueError):
                self.build(key)
        self.assertEqual(set(self.root.iterdir()), {self.planet, self.tile})

    def test_protect_existing_models(self):
        existing = self.root / "world-models.zip"
        existing.write_bytes(b"keep")
        with self.assertRaises(ValueError):
            self.build("world")
        self.assertEqual(existing.read_bytes(), b"keep")
        self.assertFalse((self.root / "world").exists())


if __name__ == "__main__":
    unittest.main()
