"""Check planet publishing with small stub exports and no planet bake."""

import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import planet_pack as pack


class PlanetTests(unittest.TestCase):
    def setUp(self):
        workspace = TemporaryDirectory()
        self.addCleanup(workspace.cleanup)
        self.root = Path(workspace.name)
        self.overrides = {}

    def generate(self, args, check):
        self.assertTrue(check)
        _, command, seed, *rest = args
        settings = {"seed": int(seed), "seal": "sample"}
        if command == "planet":
            folder, face = rest
            folder.mkdir()
            for name in pack.FILES:
                (folder / name).write_bytes(b"planet")
            world = {
                "format": "world-physics-planet-1",
                "seed": int(seed),
                "face": int(face),
                "realm": settings,
            }
            (folder / "planet.json").write_text(json.dumps(world))
            (folder / "region.json").write_text(json.dumps(settings))
        else:
            self.assertEqual(command, "voxels")
            x, y, folder, step, side, flag = rest
            self.assertEqual(flag, "--surface")
            folder.mkdir()
            for name in pack.TILE_FILES + pack.SURFACE_FILES:
                (folder / name).write_bytes(b"landing")
            tile = dict(
                settings,
                requested_cell=[int(x), int(y)],
                step_m=int(step),
                side=int(side),
                surface={"model": "regional"},
            )
            tile.update(self.overrides)
            (folder / "tile.json").write_text(json.dumps(tile))
        (folder / "local.log").write_bytes(b"exclude this")

    def build(self, name):
        with patch.object(pack.subprocess, "run", self.generate):
            pack.main([str(self.root / name), "--seeds", "22", "41", "--face", "16"])
        return self.root / (name + ".zip")

    def test_portable_repeatable_kit(self):
        first = self.build("first")
        self.assertEqual(first.read_bytes(), self.build("second").read_bytes())
        with ZipFile(first) as kit:
            self.assertEqual(kit.read("LICENSE"), (ROOT / "LICENSE").read_bytes())
            self.assertFalse(any(n.endswith(".log") for n in kit.namelist()))
            self.assertNotIn(b"__PLANETS__", kit.read("index.html"))
            for seed, cell in [(22, [169, 27]), (41, [120, 88])]:
                self.assertEqual(kit.read(f"{seed}/planet.vox"), b"planet")
                self.assertEqual(kit.read(f"{seed}/landing/surface.glb"), b"landing")
                tile = json.loads(kit.read(f"{seed}/landing/tile.json"))
                self.assertEqual(tile["requested_cell"], cell)

    def test_reject_mismatched_landing(self):
        for key, value in [
            ("seal", "different"),
            ("requested_cell", [0, 0]),
            ("step_m", 1),
        ]:
            self.overrides = {key: value}
            with self.assertRaises(ValueError):
                self.build(key)
            self.assertFalse((self.root / (key + ".zip")).exists())


if __name__ == "__main__":
    unittest.main()
