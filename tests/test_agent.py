"""Exercise the compiled simulator, including opening a world in a new process."""

import json
from pathlib import Path
import subprocess
import sys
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


def sample_cores():
    def bed(m, cu, glass):
        solid = {} if glass is None or glass == 1 else {"albite": 1 - glass}
        return dict(name="test bed", thickness_m=m, phase_fraction=solid,
                    glass_fraction=glass, trace_ppm={} if cu is None else {"Cu": cu})

    def column(x, beds):
        return dict(x=x, y=4, elev_m=3, crust="test", stack=beds)

    return dict(
        format="world-physics-cores-1", version="test", seed=22,
        column_km2=1, grid_n=8, epochs=2,
        columns=[
            column(4, [bed(3, 0, 1), bed(0, 90, 0), bed(1, 5, .25)]),
            column(12, [bed(4, 5, 0)]),
            column(20, [bed(8, None, None)]),
            column(28, []),
        ],
    )


class AgentTest(unittest.TestCase):
    def test_python_client(self):
        script = CLI.parents[2] / "examples" / "agent.py"
        with tempfile.TemporaryDirectory() as scratch:
            def run(*args, ok=True):
                proc = subprocess.run(
                    [sys.executable, script, *args], cwd=scratch, capture_output=True, text=True,
                )
                if ok:
                    self.assertEqual(proc.returncode, 0, proc.stderr)
                    return json.loads(proc.stdout)
                self.assertNotEqual(proc.returncode, 0)
                self.assertNotIn("Traceback", proc.stderr)
                self.assertEqual(proc.stdout, "")

            run("new", "--seed", "22", "--near", "120", "88", ok=False)
            self.assertFalse((Path(scratch) / "new").exists())
            tile = run("new", "--seed", "22", "--feature", "flooded_cave",
                       "--near", "120", "88", "--out", "passage")
            self.assertEqual(tile["cell"], [120, 88])
            self.assertEqual(tile["world"], run("new", "--binary", CLI)["world"])
            self.assertTrue(tile["anchor"]["cave_networks"])
            self.assertIn([120, 88, tile["biome"]], [r[:3] for r in tile["neighborhood"]])
            run("new", "--biome", "forest", "--out", "passage", ok=False)
            cores = Path(scratch) / "cores.json"
            cores.write_text(json.dumps(sample_cores()))
            result = run("cores.json", "--metric", "Cu", "--depth-m", "3")
            self.assertEqual(result["core"]["layers"][0]["bed"], 3)

    def test_chemical_file(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "cores.json"
            path.write_text(json.dumps(sample_cores()))
            raw = path.read_bytes()
            invalid = [
                {"op": "survey", "spacing_km": 24},
                {"op": "biomes"},
                {"op": "chemistry"},
                {"op": "assay", "metric": "unknown"},
                {"op": "assay", "metric": "Cu", "map": True},
                {"op": "assay", "metric": "Cu", "depth_m": -1},
                {"op": "assay", "metric": "Cu", "limit": 0},
                {"op": "core", "at_km": [4, 5]},
                {"op": "core", "at_km": [4, 4], "bed": 0},
                {"op": "core", "at_km": [4, 4], "bed": 1, "depth_m": 3},
                {"op": "core", "at_km": [4, 4], "depth_m": -1},
                {"op": "survey", "spacing_km": 24},
            ]
            replies = session(path, invalid + [
                {"op": "survey"},
                {"op": "assay", "metric": "Cu", "limit": 1},
                {"op": "assay", "metric": "Cu", "depth_m": 0, "map": True},
                {"op": "assay", "metric": "albite", "depth_m": 3, "map": True},
                {"op": "core", "at_km": [4, 4], "depth_m": 3},
                {"op": "core", "at_km": [4, 4], "bed": 2},
                {"op": "core", "at_km": [4, 4], "depth_m": 4},
            ])
            self.assertEqual(raw, path.read_bytes())
            self.assertTrue(all(not r["ok"] for r in replies[:len(invalid)]))
            info, peak, surface, solid, contact, thin, deep = [
                r["result"] for r in replies[len(invalid):]
            ]
            self.assertEqual(info["survey"]["spacing_km"], 8)
            self.assertEqual(info["beds"], 5)
            self.assertEqual(info["solid_percent"], ["albite", "glass"])
            self.assertEqual(peak["unit"], "ppm")
            self.assertEqual(peak["positive"], 2)
            self.assertEqual(len(peak["matches"]), 1)
            self.assertEqual(peak["matches"][0]["at_km"], [4, 4])
            self.assertEqual(peak["matches"][0]["bed"], 3)
            self.assertEqual(surface["map"]["rows"], [
                [4, 4, 1, 0], [12, 4, 1, 5], [20, 4, 1, None], [28, 4, None, None],
            ])
            for counter in ["zero", "positive", "missing", "below_stack"]:
                self.assertEqual(surface[counter], 1)
            self.assertEqual(solid["unit"], "%")
            self.assertEqual(solid["map"]["rows"][0][-1], 75)
            self.assertEqual(contact["layers"][0]["bed"], 3)
            self.assertEqual(thin["layers"][0]["thickness_m"], 0)
            self.assertEqual(deep["layers"], [])
            self.assertTrue(deep["below_stack"])
            data = sample_cores()
            data["columns"][0]["stack"][0]["glass_fraction"] = .5
            path.write_text(json.dumps(data))
            self.assertFalse(session(path, [{"op": "survey"}])[0]["ok"])

    def test_adjacent_volumes_and_probes(self):
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch) / "world"
            base = {"op": "slice", "side": 32, "step_m": 1, "surface": True}
            west = dict(base, cell=[120, 88], bottom_m=53, out="west")
            east = dict(base, origin_m=[120516, 88484, 53], out="east")
            whole = dict(base, origin_m=[120484, 88484, 53], side=64, out="whole")
            # Cross the join through a flooded passage, at exact voxel centres.
            transect = [[120484.5 + x, 88500.5, 68.5] for x in range(64)]
            points = [[120500, 88500], [120500, 88500, 68.5], [111500, 89500],
                      [0, 0], [239999.9, 175999.9], [120500.5, 88500.5, 87.5]]
            invalid = [
                dict(east, origin_m=corner, out="bad")
                for corner in [[-1, 0, 0], [239969, 0, 0], [0, 175969, 0],
                               [2147483647, 0, 0], [1, 1, -6001], [1, 1, 12001]]
            ] + [
                dict(east, out="bad", **extra)
                for extra in [dict(cell=[0, 0]), dict(biome="forest"), dict(near=[5, 4]),
                              dict(feature="river"), dict(bottom_m=53)]
            ] + [
                {"op": "probe", "points_m": batch}
                for batch in [[], [[0]], [[0, 0, 0, 0]], [[0, 0], [240000, 0]],
                              [[-0.01, 0]], [[0, 176000]], [[1, 1, -1e20]], [[0, 0]] * 1025]
            ]
            replies = session(root, [
                {"op": "create", "seed": 22}, west, east, whole,
            ] + invalid + [{"op": "probe", "points_m": points + transect}])
            self.assertTrue(all(not r["ok"] for r in replies[4:-1]))
            self.assertFalse((root / "bad").exists())
            info, left, right, full, readings = [
                r["result"] for r in replies[:4] + replies[-1:]
            ]
            self.assertEqual(readings["world"], info["world"])
            self.assertEqual(left["max_exclusive_m"][0], right["min_m"][0])
            self.assertEqual(right["min_m"], east["origin_m"])
            self.assertEqual(right["glb_origin_m"], [120532, 88500, 53])
            self.assertEqual(right["anchor_m"], [120532, 88500])
            ctx = json.loads((root / "east/context.json").read_bytes())
            self.assertEqual(ctx["anchor_m"], right["anchor_m"])
            self.assertEqual(ctx["anchor"]["column"]["east_m"], 120532)
            self.assertEqual(ctx["anchor"]["cell"], [120, 88])
            self.assertEqual(full["min_m"], left["min_m"])
            # The joined pair must match the same subvolume of a larger export.
            a, b, large = [(root / name / "blocks.bin").read_bytes()
                           for name in ("west", "east", "whole")]
            for z in range(32):
                for y in range(32):
                    start = 32 * (y + 32 * z)
                    big = 64 * (y + 64 * z)
                    self.assertEqual(a[start:start+32] + b[start:start+32], large[big:big+64])
            samples = readings["samples"]
            mouth, water, river, nw, se, rock = samples[:len(points)]
            self.assertEqual(mouth["point_m"][2], mouth["ground_m"])
            self.assertFalse(mouth["solid"])
            self.assertTrue(mouth["in_cave"])
            self.assertEqual(water["material_id"], 2)
            self.assertTrue(water["in_cave"])
            self.assertIsNone(water["recipe_parts_per_thousand"])
            self.assertEqual(water["water_depth_m"], 0)
            self.assertGreater(river["water_depth_m"], 0)
            self.assertEqual(nw["cell"], [0, 0])
            self.assertEqual(se["cell"], [239, 175])
            self.assertEqual(rock["material"], "chalk")
            self.assertEqual(sum(rock["recipe_parts_per_thousand"].values()), 1000)
            for sample in samples:
                self.assertAlmostEqual(sum(v*v for v in sample["ground_normal"]), 1)
                self.assertGreater(sample["ground_normal"][2], 0)
            k = 64 * (16 + 64 * 15)
            self.assertEqual([p["material_id"] for p in samples[len(points):]],
                             list(large[k:k+64]))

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
            self.assertEqual(world["feature_cells"]["forest"]["river"], river["total"])
            self.assertEqual(world["feature_cells"].keys(), world["biome_cells"].keys())
            for name, features in world["feature_cells"].items():
                self.assertLessEqual(features["cave"], world["biome_cells"][name])
                self.assertLessEqual(max(features["dry_cave"], features["flooded_cave"]),
                                     features["cave"])
                self.assertGreaterEqual(features["dry_cave"] + features["flooded_cave"],
                                        features["cave"])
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
            # Two passages at the same map coordinate require different vertical windows.
            passages = session(root, [
                {"op": "find", "feature": "dry_cave", "limit": 1},
                {"op": "find", "feature": "flooded_cave", "limit": 1},
                {"op": "slice", "feature": "dry_cave", "out": "dry", "side": 32},
                {"op": "slice", "feature": "flooded_cave", "out": "wet", "side": 32},
            ])
            for i, wet in enumerate([False, True]):
                info = passages[i]["result"]["matches"][0]
                section = passages[i + 2]["result"]
                self.assertEqual(info["cell"], [120, 88])
                self.assertEqual(info["cell"], section["cell"])
                self.assertEqual(info["passage"]["flooded"], wet)
                x, y, z = info["passage"]["point_m"]
                self.assertEqual([x, y], section["anchor_m"])
                self.assertLessEqual(section["min_m"][2], z)
                self.assertGreater(section["max_exclusive_m"][2], z)
                raw = (root / section["out"] / "blocks.bin").read_bytes()
                self.assertIn(2 if wet else 0, raw)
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
            # A session must check the grid against the directory and world,
            # and retain the previous grid if a switch fails validation.
            for km, seed in [(8, 22), (10, 22), (12, 23)]:
                directory = root / f"chemistry-{km}"
                directory.mkdir()
                data = sample_cores()
                data["seed"] = seed
                if km == 12:
                    data["grid_n"] = km
                    for i, column in enumerate(data["columns"]):
                        column["x"] = 6 + km * i
                (directory / "cores.json").write_text(json.dumps(data))
            surveys = session(root, [
                {"op": "survey", "spacing_km": km} for km in (8, 10, 12, 24, 8)
            ])
            self.assertEqual([r["ok"] for r in surveys], [True, False, False, False, True])
            self.assertIn("spacing", surveys[1]["error"])
            self.assertIn("seed", surveys[2]["error"])
            self.assertEqual(surveys[0]["result"], surveys[-1]["result"])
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
