"""Exercise the compiled simulator, including opening a world in a new process."""

import json
from pathlib import Path
import subprocess
import tempfile
import unittest

CLI = Path(__file__).resolve().parents[1] / "target/release/world-physics"


def session(folder, requests):
    inputs = [json.dumps(dict(req, id=i)) for i, req in enumerate(requests)]
    result = subprocess.run(
        [CLI, "agent", folder], input="\n".join(inputs) + "\n",
        capture_output=True, check=True, text=True,
    )
    replies = list(map(json.loads, result.stdout.splitlines()))
    assert [r["id"] for r in replies] == list(range(len(requests)))
    return replies


class AgentTest(unittest.TestCase):
    def test_region(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch) / "world"
            first = session(root, [
                {"op": "create", "seed": 22},
                {"op": "find", "biome": "forest", "feature": "river", "limit": 1},
                {"op": "slice", "biome": "forest", "out": "first", "surface": True},
                {"op": "slice", "feature": "cave", "out": "cave"},
                {"op": "catchment", "cell": [111, 89]},
                {"op": "irrigate", "source": [111, 89], "field": [120, 88], "mm_year": 100},
            ])
            for reply in first:
                self.assertTrue(reply["ok"], reply.get("error"))
            world, river, forest, cave, flow, scenario = [r["result"] for r in first]
            atlas = json.loads((root / "world.json").read_bytes())
            self.assertEqual(sum(world["biome_cells"].values()), 240 * 176)
            self.assertEqual(world["world"]["seal"], atlas["seal"])
            self.assertEqual(river["matches"][0]["biome"], "forest")
            self.assertGreaterEqual(river["matches"][0]["outflow_thousand_m3_year"], 30000)
            self.assertEqual(flow["rain_m3_year"], flow["outflow_m3_year"] + flow["to_air_m3_year"])
            consumed = scenario["scenario"]["applied_m3_year"]
            self.assertEqual(consumed, 100000)
            for row in scenario["downstream"]:
                self.assertGreaterEqual(row["remaining_m3_year"], 0)
                self.assertEqual(row["baseline_m3_year"] - row["remaining_m3_year"], consumed)
            ctx = json.loads((root / "cave/context.json").read_bytes())
            self.assertEqual(ctx["anchor"]["cell"], cave["cell"])
            self.assertTrue(ctx["anchor"]["column"]["cave_intervals"])
            self.assertTrue((root / "first/surface.glb").exists())
            self.assertEqual(forest["biome"], "forest")
            # Every available biome must resolve to a real cell in this atlas.
            biomes = list(world["biome_cells"])
            samples = session(root, [
                {"op": "slice", "biome": name, "out": f"sample-{i}"}
                for i, name in enumerate(biomes)
            ])
            for name, reply in zip(biomes, samples, strict=True):
                with self.subTest(biome=name):
                    self.assertTrue(reply["ok"], reply.get("error"))
                    sample = reply["result"]
                    x, y = sample["cell"]
                    center = atlas["cells"][y * atlas["width"] + x]
                    self.assertEqual(atlas["cover"][center[7]], name)
                    folder = root / sample["out"]
                    ctx = json.loads((folder / sample["context"]).read_bytes())
                    self.assertEqual(ctx["world"]["seal"], atlas["seal"])
                    self.assertEqual(ctx["anchor"]["cell"], [x, y])
                    self.assertIn([x, y, name], [r[:3] for r in ctx["neighborhood"]])
                    self.assertTrue((folder / sample["locator"]).exists())
                    self.assertEqual((folder / sample["blocks"]).stat().st_size, sample["side"] ** 3)
                    for pos, lo, hi in zip([x, y], ctx["min_m"], ctx["max_exclusive_m"]):
                        self.assertLessEqual(lo, pos * 1000 + 500)
                        self.assertLess(pos * 1000 + 500, hi)
            invalid = [
                {"op": "create", "seed": 9},
                {"op": "slice", "biome": "not present", "out": "bad"},
                {"op": "slice", "cell": [3, 4], "out": "../escape"},
                {"op": "slice", "cell": [3, 4], "out": "first"},
                {"op": "slice", "cell": [3, 4], "out": "bad", "side": 15},
                {"op": "slice", "cell": [3, 4], "out": "bad", "biome": "lake"},
                {"op": "inspect", "cell": [-1, 0]},
                {"op": "inspect", "cell": [3, 4], "depth": 10},
                {"op": "planet", "face": 100},
                {"op": "chemistry", "spacing_km": 3},
            ]
            reopened = session(root, invalid + [
                {"op": "slice", "cell": forest["cell"], "out": "again"},
                {"op": "slice", "cell": [0, 0], "out": "edge"},
                {"op": "inspect", "cell": forest["cell"], "depth_m": 200},
            ])
            self.assertTrue(all(not r["ok"] for r in reopened[:len(invalid)]))
            self.assertTrue(all(r["ok"] for r in reopened[-3:]))
            self.assertFalse((root.parent / "escape").exists())
            self.assertFalse((root / "bad").exists())
            for filename in ["blocks.bin", "locator.png", "terrain.vox", "context.json"]:
                self.assertEqual((root / "first" / filename).read_bytes(),
                                 (root / "again" / filename).read_bytes())
            edge = json.loads((root / "edge/context.json").read_bytes())
            self.assertEqual(edge["min_m"][:2], [0, 0])
            self.assertEqual(edge["world"]["seal"], atlas["seal"])
            self.assertEqual(edge["neighborhood"][0][:2], [0, 0])
            x, y = forest["cell"]
            cell = atlas["cells"][x + y * atlas["width"]]
            self.assertEqual(atlas["cover"][cell[7]], "forest")
            rock = reopened[-1]["result"]["anchor"]["regional_rock"]
            self.assertEqual(rock["rock"], atlas["rocks"][cell[10][2]]["name"])
            self.assertTrue(rock["recipe_parts_per_thousand"])


if __name__ == "__main__":
    unittest.main()
