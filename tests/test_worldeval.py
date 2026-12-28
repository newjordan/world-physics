"""Fast, offline protocol checks. No model server or Rust build needed."""

import copy
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from worldeval.__main__ import execute
from worldeval.game import DEFAULT, ELEMENTS, TASKS, Expedition, load_world
from worldeval.runner import contract, decode, play, reference, replay


class Protocol(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.world = load_world()
        cls.survey = load_world("survey")

    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "test.jsonl"
        self.spec = contract(self.world, "prospect", 0, "Cu", "local", 0, 64)

    def test_model_evidence(self):
        from tools.study import ARTIFACT, verify

        with redirect_stdout(io.StringIO()):
            verify(json.loads(ARTIFACT.read_text()))

    def test_all_cases_from_player_view(self):
        for w in (self.world, self.survey):
            for trial in (0, 1, 42):
                for task in TASKS:
                    if w is self.survey and task == "iron":
                        continue
                    for element in ELEMENTS if task == "prospect" else ["Cu"]:
                        with self.subTest(
                            columns=w["columns"],
                            trial=trial,
                            task=task,
                            element=element,
                        ):
                            e = Expedition(w, task, trial, element)
                            while not e.done:
                                self.assertTrue(e.step(reference(e.observe())))
                            self.assertTrue(e.grade()["passed"])
                            self.assertGreaterEqual(e.fuel, 0)

    def test_measures_one_site_and_rejects_repeats(self):
        e = Expedition(self.world)
        info = e.observe()
        self.assertEqual(info["Cu_ppm"], {})
        self.assertNotIn("trace_ppm", json.dumps(info))
        self.assertNotIn("required", info)
        self.assertTrue(e.step("scan A"))
        self.assertEqual(e.readings, {"A": e.sites["A"]["trace_ppm"]["Cu"]})
        info = e.observe()
        info["Cu_ppm"]["A"] = -1
        info["samples"].append("C")
        self.assertNotEqual(e.observe(), info)
        self.assertFalse(e.step("scan A"))
        self.assertEqual(e.turn, 2)
        self.assertFalse(e.step("go B\nsample"))
        self.assertEqual(e.where, "base")
        self.assertEqual(e.fuel, e.initial_fuel)

    def test_one_sample_and_final_turn(self):
        e = Expedition(self.world)
        other = next(x for x in "ABC" if x not in e.required)
        for a in ("go " + other, "sample", "go base", "wait", "sample", "wait"):
            e.step(a)
        self.assertTrue(e.done)
        self.assertFalse(e.grade()["passed"])
        self.assertEqual(e.samples, [other])
        with self.assertRaises(ValueError):
            e.step("wait")

    def test_iron_mass_and_reserve_boundaries(self):
        for n, target, reserve in [
            (805, False, True),
            (806, True, True),
            (850, True, True),
            (851, True, False),
        ]:
            e = Expedition(self.world, "iron")
            for a in (
                "scan A",
                "scan B",
                "scan C",
                "go " + e.required[0],
                "sample",
                "go base",
                f"split {n}",
                f"reduce {n}",
            ):
                self.assertTrue(e.step(a))
            self.assertEqual(e.stock["water"], 2000 - 2 * n)
            self.assertEqual(e.stock["steam"], 2 * n)
            self.assertEqual(e.grade()["checks"]["iron_target"], target)
            self.assertEqual(e.grade()["checks"]["reserve"], reserve)
            self.assertEqual(e.grade()["passed"], target and reserve)

    def test_invalid_processing_is_atomic(self):
        e = Expedition(self.world, "iron")
        for action in (
            "split -1",
            "split 9.5",
            "reduce 1",
            "split 1001",
            "split 0",
            "go X",
            "split 100000",
            None,
        ):
            stock = e.stock.copy()
            self.assertFalse(e.step(action))
            self.assertEqual(stock, e.stock)
        self.assertTrue(e.done)

    def test_label_rotation_preserves_sites_but_defeats_always_a(self):
        winners = []
        coordinates = []
        for rotation in range(3):
            game = Expedition(self.world, "prospect", rotation=rotation)
            winners.append(game.required[0])
            coordinates.append(game.observe()["sites"][game.required[0]]["km"])
            while not game.done:
                game.step(reference(game.observe()))
            self.assertTrue(game.grade()["passed"])
        self.assertCountEqual(winners, list("ABC"))
        self.assertEqual(coordinates, [coordinates[0]] * 3)

    def test_bad_fixture_or_unavailable_task(self):
        for key in ("book_ok", "thermostat_book_ok"):
            obj = json.loads(DEFAULT.read_bytes())
            obj["epoch_rows"][0][key] = False
            self.path.write_text(json.dumps(obj))
            with self.assertRaises(ValueError):
                load_world(self.path)
        with self.assertRaises(ValueError):
            Expedition(self.survey, "iron")
        with self.assertRaises(ValueError):
            Expedition(self.world, element="Xx")

    def test_replay_detects_corruption(self):
        grade = play(self.world, self.spec, self.path, reference, verbose=False)
        self.assertEqual(replay(self.world, self.path), grade)
        with self.assertRaises(ValueError):
            replay(self.survey, self.path)
        original = list(map(json.loads, self.path.read_text().splitlines()))
        for change in (
            lambda rows: rows[0]["header"].update(world_sha256="wrong"),
            lambda rows: rows[1]["request"]["messages"][0].update(content="secret"),
            lambda rows: rows[2].update(action="wait"),
            lambda rows: rows[2].update(accepted=False),
            lambda rows: rows[2]["after"].update(fuel=999),
            lambda rows: rows[-1]["grade"].update(passed=False),
            lambda rows: rows.pop(),
            lambda rows: rows.append({}),
        ):
            rows = copy.deepcopy(original)
            change(rows)
            self.path.write_text("\n".join(map(json.dumps, rows)))
            with self.assertRaises(ValueError):
                replay(self.world, self.path)

    def test_api_contract(self):
        class Server:
            def open(self, req, timeout):
                self_test.assertEqual(
                    req.full_url, "http://localhost:8080/v1/chat/completions"
                )
                self_test.assertEqual(
                    req.get_header("Authorization"), "Bearer dummy-key"
                )
                body = json.loads(req.data)
                obs = json.loads(body["messages"][-1]["content"])
                action = reference(obs)
                if "response_format" in body:
                    schema = body["response_format"]["json_schema"]["schema"]
                    self_test.assertIn(action, schema["properties"]["action"]["enum"])
                    action = json.dumps({"action": action})
                payload = {
                    "choices": [
                        {
                            "message": {
                                "content": action,
                                "reasoning_content": "private-note",
                            }
                        }
                    ]
                }
                return io.BytesIO(json.dumps(payload).encode())

        self_test = self
        with patch("urllib.request.build_opener", return_value=Server()):
            for structured in [True, False]:
                dest = self.path.with_name(str(structured))
                play(
                    self.world,
                    dict(self.spec, structured=structured),
                    dest,
                    url="http://localhost:8080/v1/",
                    key="dummy-key",
                    verbose=False,
                )
                self.assertTrue(replay(self.world, dest)["passed"])
                for value in ("dummy-key", "private-note"):
                    self.assertNotIn(value, dest.read_text())

    def test_structured_batches(self):
        obs = Expedition(self.world, "iron").observe()
        spec = dict(self.spec, structured=True)
        self.assertEqual(
            decode(spec, '{"action":"split","batches":815}', obs), "split 815"
        )
        for text in (
            '{"action":"split","batches":true}',
            '{"action":"wait","batches":1}',
            '{"action":"sample","batches":0}',
            "null",
            "wait",
        ):
            self.assertEqual(decode(spec, text, obs), "")

    def test_interruption_is_not_a_loss_or_retried(self):
        args = [
            "worldeval",
            "run",
            "--model",
            "dummy",
            "--task",
            "all",
            "--out",
            str(self.path),
        ]
        with (
            patch("sys.argv", args),
            patch("worldeval.runner.ask", side_effect=TimeoutError) as ask,
            redirect_stdout(io.StringIO()),
        ):
            with self.assertRaises(TimeoutError):
                execute()
            ask.assert_called_once()
            with self.assertRaises(FileExistsError):
                execute()
        statuses = json.loads((self.path / "summary.json").read_text())
        self.assertEqual(
            [s["status"] for s in statuses], ["interrupted"] + ["not_run"] * 3
        )
        with self.assertRaises(ValueError):
            replay(self.world, self.path / "prospect-Cu.jsonl")


if __name__ == "__main__":
    unittest.main()
