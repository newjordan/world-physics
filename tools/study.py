"""Verify the published action sequences or export a completed local study.

Run with python3 -m tools.study from the repository root.
"""

import argparse
import json
from pathlib import Path

from worldeval.game import DEFAULT, ELEMENTS, PROTOCOL, TASKS, Expedition, load_world
from worldeval.runner import decode, replay

ARTIFACT = Path(__file__).resolve().parents[1] / "evidence" / "pilot.json"
SOURCES = {
    "survey": ("survey", False),
    "field": (DEFAULT, False),
    "rotated": (DEFAULT, True),
}
MODELS = {"gemma": "gemma-4-12b", "phi": "phi-mini"}


def cases(world, rotated):
    for task in TASKS:
        if task == "iron" and not any(
            "phase_fraction" in site for site in world["column_list"]
        ):
            continue
        for el in ELEMENTS if task == "prospect" else ["Cu"]:
            for rotation in range(3 if rotated else 1):
                yield task, el, rotation


def export(root):
    result = []
    for group, (path, rotated) in SOURCES.items():
        world = load_world(path)
        for prefix, model in MODELS.items():
            folder = root / (
                prefix + {"survey": "", "field": "-n24", "rotated": "-rotated"}[group]
            )
            summary = json.loads((folder / "summary.json").read_text())
            if len(summary) != len(list(cases(world, rotated))):
                raise ValueError("expected a complete study")
            for slot, (task, element, rotation) in zip(summary, cases(world, rotated)):
                log = folder / slot.get(
                    "log",
                    (task + ("-" + element if task == "prospect" else "")) + ".jsonl",
                )
                grade = replay(world, log)
                rows = list(map(json.loads, log.read_text().splitlines()))
                h = rows[0]["header"]
                if (
                    h["task"],
                    h["element"],
                    h.get("rotation", 0),
                    h["model"],
                    h["trial"],
                    h["temperature"],
                    h["max_tokens"],
                    h["structured"],
                ) != (task, element, rotation, model, 0, 0, 64, True):
                    raise ValueError(f"unexpected configuration in {log}")
                if grade != slot["grade"] or slot["status"] != (
                    "passed" if grade["passed"] else "failed"
                ):
                    raise ValueError(f"summary mismatch in {log}")
                turns = [r for r in rows if "action" in r]
                if not all(r["accepted"] for r in turns):
                    raise ValueError(
                        f"this compact format requires accepted commands in {log}"
                    )
                game = Expedition(world, task, 0, element, rotation)
                actions = []
                for row in turns:
                    action = decode(h, row["action"], game.observe())
                    if not game.step(action):
                        raise ValueError("could not reconstruct command")
                    actions.append(action)
                result.append(
                    {
                        "group": group,
                        "model": model,
                        "task": task,
                        "element": element if task == "prospect" else None,
                        "rotation": rotation,
                        "actions": actions,
                        "grade": grade,
                    }
                )
    return {
        "protocol": PROTOCOL,
        "trial": 0,
        "worlds": {g: load_world(p)["digest"] for g, (p, _) in SOURCES.items()},
        "episodes": result,
    }


def verify(data):
    if data["protocol"] != PROTOCOL or data["trial"] != 0:
        raise ValueError("unexpected protocol or layout")
    rows = iter(data["episodes"])
    for group, (path, rotated) in SOURCES.items():
        w = load_world(path)
        if w["digest"] != data["worlds"][group]:
            raise ValueError("map mismatch")
        for model in MODELS.values():
            scores = []
            samples = 0
            turns = 0
            for task, el, rotation in cases(w, rotated):
                row = next(rows)
                if (
                    row["group"],
                    row["model"],
                    row["task"],
                    row["element"],
                    row["rotation"],
                ) != (group, model, task, el if task == "prospect" else None, rotation):
                    raise ValueError("unexpected episode")
                game = Expedition(w, task, 0, el, rotation)
                for action in row["actions"]:
                    if not game.step(action):
                        raise ValueError("unexpected rejected command")
                if not game.done or row["grade"] != game.grade():
                    raise ValueError("grade mismatch")
                scores.append(game.grade()["passed"])
                samples += bool(game.samples)
                turns += game.turn
            line = f"{group:<8} {model:<13} {sum(scores):2d}/{len(scores)} passed · {samples} sampled · {turns} turns"
            if rotated:
                triples = sum(all(scores[i : i + 3]) for i in range(0, len(scores), 3))
                line += f" · {triples}/{len(scores) // 3} passed all labelings"
            print(line)
    if next(rows, None) is not None:
        raise ValueError("extra episode")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--export",
        type=Path,
        help="Read all six local runs and write compact evidence to stdout",
    )
    args = parser.parse_args()
    if args.export:
        print(json.dumps(export(args.export), indent=2))
    else:
        verify(json.loads(ARTIFACT.read_text()))
