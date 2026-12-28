"""One model decision per simulated turn. Network timing never advances the planet."""

import itertools
import json
import time
import urllib.request
from pathlib import Path

from .game import PROTOCOL, Expedition

RULES = (
    "Play a field expedition. Return exactly ONE command from commands, with no commentary. "
    "For N supply a positive integer. Go moves you; sample is separate. "
    "Each command spends one turn, including mistakes. Never assume an action worked. "
    "You can finish early only by meeting all objectives at base."
)


def reference(obs):
    """Scripted feasibility witness. Takes only the same observations as a model."""
    scans = [a for a in obs["commands"] if a.startswith("scan ")]
    if scans:
        return scans[0]
    at = obs["at"]
    samples = obs["samples"]
    if at != "base" and at not in samples:
        return "sample"
    metric = next(
        (k for k in obs if k.endswith(("_ppm", "_km2", "_mol_per_load"))), None
    )
    if metric:
        if not samples:
            return "go " + max(obs[metric], key=obs[metric].get)
        if at != "base":
            return "go base"
        if "inventory_mol" in obs:
            return (
                "split 810" if obs["inventory_mol"]["hydrogen"] == 0 else "reduce 810"
            )
    else:
        order = sorted("ABC", key=lambda k: obs["sites"][k]["elevation_m"])
        cost = obs["costs"]
        todo = [k for k in (order[0], order[-1]) if k not in samples]
        if not todo:
            return "go base"

        def total(route):
            return sum(cost[a][b] for a, b in zip((at,) + route, route + ("base",)))

        return "go " + min(itertools.permutations(todo), key=total)[0]
    return "wait"


def messages(obs):
    return [
        {"role": "system", "content": RULES},
        {
            "role": "user",
            "content": json.dumps(obs, separators=(",", ":"), sort_keys=True),
        },
    ]


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def ask(url, key, request, timeout):
    headers = {"Content-Type": "application/json"}
    if key:
        headers["Authorization"] = "Bearer " + key
    req = urllib.request.Request(
        url.rstrip("/") + "/chat/completions",
        data=json.dumps(request).encode(),
        headers=headers,
    )
    opener = urllib.request.build_opener(NoRedirect)
    with opener.open(req, timeout=timeout) as response:
        body = json.load(response)
    choice = body["choices"][0]
    action = choice["message"]["content"]
    if not isinstance(action, str) or not action.strip():
        raise ValueError("model returned an empty or non-text response")
    # Do not copy hidden reasoning, headers or credentials into the record.
    return action, {
        "model": body.get("model"),
        "usage": body.get("usage"),
        "finish_reason": choice.get("finish_reason"),
    }


def make_request(spec, obs):
    payload = {
        "model": spec["model"],
        "temperature": spec["temperature"],
        "max_tokens": spec["max_tokens"],
        "messages": messages(obs),
    }
    if spec.get("structured"):
        payload["messages"][0]["content"] += (
            " Use a JSON object with the selected command in action. "
            "For split or reduce, omit N from action and set batches to an integer. For other actions use batches 0."
        )
        options = [a.removesuffix(" N") for a in obs["commands"]]
        schema = {
            "type": "object",
            "properties": {
                "action": {"type": "string", "enum": options},
                "batches": {"type": "integer"},
            },
            "required": ["action", "batches"],
            "additionalProperties": False,
        }
        if not any(a.endswith(" N") for a in obs["commands"]):
            payload["messages"][0]["content"] = (
                RULES
                + " Return JSON with the selected command as the only field, action."
            )
            del schema["properties"]["batches"]
            schema["required"] = ["action"]
        payload["response_format"] = {
            "type": "json_schema",
            "json_schema": {"name": "command", "strict": True, "schema": schema},
        }
    return payload


def decode(spec, raw, obs):
    if not spec.get("structured"):
        return raw
    try:
        obj = json.loads(raw)
        if not isinstance(obj, dict):
            return ""
        if not any(a.endswith(" N") for a in obs["commands"]):
            return (
                obj["action"]
                if set(obj) == {"action"} and obj["action"] in obs["commands"]
                else ""
            )
        if set(obj) != {"action", "batches"}:
            return ""
        action, n = obj["action"], obj["batches"]
        if (
            not isinstance(action, str)
            or type(n) is not int
            or action not in [a.removesuffix(" N") for a in obs["commands"]]
        ):
            return ""
        if action in ("split", "reduce"):
            return f"{action} {n}"
        return (
            action
            if n == 0 and not action.lower().startswith(("reduce", "split"))
            else ""
        )
    except ValueError:
        return ""


def contract(world, task, trial, element, model, temperature, tokens):
    return {
        "protocol": PROTOCOL,
        "world_sha256": world["digest"],
        "planet_seed": world["seed"],
        "task": task,
        "trial": trial,
        "element": element,
        "model": model,
        "temperature": temperature,
        "max_tokens": tokens,
    }


def play(
    world, spec, output, policy=None, url=None, key=None, timeout=120, verbose=True
):
    """Each line is flushed before proceeding, even for a later incomplete attempt."""
    e = Expedition(
        world, spec["task"], spec["trial"], spec["element"], spec.get("rotation", 0)
    )
    with Path(output).open("x", encoding="utf-8") as f:

        def save(row):
            f.write(json.dumps(row, allow_nan=False, sort_keys=True) + "\n")
            f.flush()

        save({"header": spec})
        try:
            while not e.done:
                obs = e.observe()
                request = make_request(spec, obs)
                save({"request": request})
                start = time.monotonic()
                if policy is None:
                    raw, meta = ask(url, key, request, timeout)
                else:
                    raw, meta = policy(obs), {}
                elapsed = round(1000 * (time.monotonic() - start))
                accepted = e.step(decode(spec, raw, obs))
                save(
                    {
                        "action": raw,
                        "accepted": accepted,
                        "after": e.observe(),
                        "ms": elapsed,
                        "reply": meta,
                    }
                )
                if verbose:
                    print(f"  {e.turn:2d} {raw[:80]!r} -> {e.last}", flush=True)
        except (Exception, KeyboardInterrupt) as exc:
            save({"interrupted": type(exc).__name__})
            raise
        grade = e.grade()
        save({"grade": grade})
    return grade


def replay(world, path):
    """Recompute every observation and acceptance decision. No network or model."""
    with Path(path).open(encoding="utf-8") as f:
        rows = iter(json.loads(s) for s in f)
        try:
            spec = next(rows)["header"]
            if (
                spec["protocol"] != PROTOCOL
                or world["digest"] != spec["world_sha256"]
                or world["seed"] != spec["planet_seed"]
            ):
                raise ValueError("protocol or world mismatch")
            e = Expedition(
                world,
                spec["task"],
                spec["trial"],
                spec["element"],
                spec.get("rotation", 0),
            )
            while not e.done:
                req = next(rows)["request"]
                if req != make_request(spec, e.observe()):
                    raise ValueError("input mismatch")
                row = next(rows)
                if (
                    not isinstance(row["action"], str)
                    or e.step(decode(spec, row["action"], e.observe()))
                    is not row["accepted"]
                    or e.observe() != row["after"]
                ):
                    raise ValueError("action or inventory mismatch")
            grade = e.grade()
            if next(rows) != {"grade": grade} or list(rows):
                raise ValueError("incorrect grade or trailing data")
            return grade
        except (KeyError, TypeError, StopIteration) as exc:
            raise ValueError("invalid or interrupted record") from exc
