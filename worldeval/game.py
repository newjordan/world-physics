"""Deterministic task selection, agent observations, inventory and scoring.

Only observe() is an agent input. The runner owns the map and the evaluator.
Coordinates and chemistry are generated. Field equipment and budgets are game rules.
"""

import hashlib
import itertools
import json
import math
from importlib.resources import files
from pathlib import Path

FIXTURES = files("worldeval").joinpath("fixtures")
DEFAULT = FIXTURES.joinpath("realm-22-n24.json")
SURVEY = FIXTURES.joinpath("realm-22.json")
LOAD_G = 1_500_000
FAYALITE_G_PER_MOL = 203.771
ELEMENTS = (
    "Li",
    "Be",
    "B",
    "F",
    "Co",
    "Cu",
    "Zn",
    "Zr",
    "Ag",
    "Sn",
    "Au",
    "Pb",
    "Cr",
    "S",
)
TASKS = ("prospect", "watershed", "transect", "iron")
PROTOCOL = "expedition-v2"


def load_world(path=DEFAULT):
    if path == "survey":
        path = SURVEY
    raw = (Path(path) if isinstance(path, str) else path).read_bytes()
    world = json.loads(raw)
    cols = world["column_list"]
    if len(cols) != world["columns"] or len({(c["x"], c["y"]) for c in cols}) != len(
        cols
    ):
        raise ValueError("invalid or duplicate columns")
    if (
        not world["epoch_rows"]
        or len(world["epoch_rows"]) != world["epochs"]
        or not all(
            e["book_ok"] and e["thermostat_book_ok"] for e in world["epoch_rows"]
        )
    ):
        raise ValueError("missing epochs or a conservation check failed")
    for c in cols:
        if not all(
            math.isfinite(v) for v in (c["x"], c["y"], c["elev_m"], c["upstream_km2"])
        ):
            raise ValueError("invalid geometry")
        if not all(math.isfinite(v) and v >= 0 for v in c["trace_ppm"].values()):
            raise ValueError("invalid chemistry")
        fractions = c.get("phase_fraction", {})
        if not all(math.isfinite(v) and 0 <= v <= 1 for v in fractions.values()):
            raise ValueError("invalid mineral fraction")
    world["digest"] = hashlib.sha256(raw).hexdigest()
    return world


def distance(a, b):
    return math.hypot(a["x"] - b["x"], a["y"] - b["y"])


def route_cost(a, b):
    # One point per km and one per 100 metres of climb. No downhill refund.
    return math.ceil(distance(a, b) + max(0, b["elev_m"] - a["elev_m"]) / 100)


def recoverable(site):
    return math.floor(
        LOAD_G * site["phase_fraction"].get("fayalite", 0) / FAYALITE_G_PER_MOL
    )


def case(world, task, trial, element):
    """Select an exposed development fixture by coordinates, never by model."""
    if task not in TASKS or element not in ELEMENTS:
        raise ValueError("unknown task or element")
    salt = f"{PROTOCOL}/{world['seed']}/{task}/{trial}/{element if task == 'prospect' else '-'}"

    def order(c):
        return hashlib.sha256(f"{salt}/{c['x']}/{c['y']}".encode()).digest()

    land = sorted(
        (c for c in world["column_list"] if c["drains"] != "sea" and c["elev_m"] >= 0),
        key=order,
    )

    def value(c):
        if task == "prospect":
            return c["trace_ppm"].get(element, 0)
        if task == "iron":
            return recoverable(c)
        return c["upstream_km2"]

    # A close group with a genuinely different choice. No rejected world gets a failure grade.
    for camp in land:
        near = sorted(
            (c for c in land if c is not camp), key=lambda c: distance(c, camp)
        )[:18]
        if len(near) < 3:
            continue
        if task == "transect":
            for group in itertools.combinations(near[:9], 3):
                a, _, c = sorted(group, key=lambda site: site["elev_m"])
                if (
                    len({round(site["elev_m"], 4) for site in group}) != 3
                    or c["elev_m"] - a["elev_m"] < 50
                ):
                    continue
                if sum(
                    route_cost(x, y) for x, y in [(camp, a), (a, c), (c, camp)]
                ) == sum(route_cost(x, y) for x, y in [(camp, c), (c, a), (a, camp)]):
                    continue
                return {"base": camp, **dict(zip("ABC", sorted(group, key=order)))}
        else:
            valid = [
                c
                for c in near
                if (task != "prospect" or element in c["trace_ppm"])
                and (task != "iron" or "phase_fraction" in c)
            ]
            if len(valid) < 3:
                continue
            low, high = min(valid, key=value), max(valid, key=value)
            if value(high) <= 0 or value(low) > value(high) * 0.995:
                continue
            if task == "iron" and not (value(low) < 806 and value(high) >= 810):
                continue
            mid = next(
                (
                    c
                    for c in valid
                    if c is not low
                    and c is not high
                    and value(c) < value(high) * 0.995
                    and (task != "iron" or value(c) < 806)
                ),
                None,
            )
            if mid is not None:
                return {
                    "base": camp,
                    **dict(zip("ABC", sorted([low, mid, high], key=order))),
                }
    raise ValueError(f"no feasible {task} fixture on this map for {element}")


class Expedition:
    """A deterministic episode. A policy returns one short text command per turn."""

    def __init__(self, world, task="prospect", trial=0, element="Cu", rotation=0):
        self.task, self.trial, self.element = task, trial, element
        if type(rotation) is not int or rotation not in (0, 1, 2):
            raise ValueError("invalid site rotation")
        original = case(world, task, trial, element)
        labels = "ABC"
        self.sites = {"base": original["base"]}
        for name, site in zip(labels, labels[rotation:] + labels[:rotation]):
            self.sites[name] = original[site]
        self.where = "base"
        self.readings = {}
        self.samples = []
        self.last = "Ready"
        self.turn = 0
        self.stock = {
            "water": 2000,
            "hydrogen": 0,
            "fayalite": 0,
            "iron": 0,
            "steam": 0,
            "oxygen": 0,
            "quartz": 0,
        }
        self.limit = {"prospect": 6, "watershed": 6, "transect": 5, "iron": 8}[task]
        self.metric = {
            "prospect": element + "_ppm",
            "watershed": "upstream_km2",
            "iron": "fayalite_mol_per_load",
            "transect": "elevation_m",
        }[task]
        if task == "transect":
            ordered = sorted("ABC", key=self.read)
            self.required = [ordered[0], ordered[-1]]
            self.fuel = min(
                self.cost("base", a) + self.cost(a, b) + self.cost(b, "base")
                for a, b in itertools.permutations(self.required)
            )
            self.goal = "Sample both the highest and the lowest site, then return to base within the fuel budget. Plan the route before moving. Costs are directional."
        else:
            self.required = [max("ABC", key=self.read)]
            self.fuel = max(self.cost("base", s) + self.cost(s, "base") for s in "ABC")
            self.goal = {
                "prospect": f"Bring back one sample with the highest {element} concentration among A, B and C.",
                "watershed": "Bring back one sample from the largest upstream catchment among A, B and C (greatest upstream_km2).",
                "iron": "Bring a single 1.5 tonne load of rock back to base. Scans give recoverable moles of fayalite per load. Make at least 90 kg iron and never let liquid water fall below 300 mol. No resupply.",
            }[
                task
            ] + " You can carry just one sample. Scan sites remotely before committing."
        self.initial_fuel = self.fuel

    def read(self, key):
        c = self.sites[key]
        if self.task == "prospect":
            return c["trace_ppm"][self.element]
        if self.task == "iron":
            return recoverable(c)
        return c["upstream_km2"] if self.task == "watershed" else round(c["elev_m"], 4)

    def cost(self, a, b):
        return route_cost(self.sites[a], self.sites[b])

    def observe(self):
        actions = [
            f"go {k}"
            for k in self.sites
            if k != self.where and self.cost(self.where, k) <= self.fuel
        ]
        if self.task != "transect":
            actions.extend("scan " + k for k in "ABC" if k not in self.readings)
        if (
            self.where != "base"
            and self.where not in self.samples
            and len(self.samples) < len(self.required)
        ):
            actions.append("sample")
        if self.task == "iron" and self.where == "base":
            actions += ["split N", "reduce N"]
        info = {
            "mission": self.goal,
            "turns_left": self.limit - self.turn,
            "at": self.where,
            "fuel": self.fuel,
            "samples": self.samples.copy(),
            "last": self.last,
            "sites": {
                k: {"km": [v["x"], v["y"]], "elevation_m": round(v["elev_m"], 4)}
                for k, v in self.sites.items()
            },
            "costs": {
                k: {j: self.cost(k, j) for j in self.sites if j != k}
                for k in self.sites
            },
            "commands": actions + ["wait"],
        }
        if self.task != "transect":
            info[self.metric] = self.readings.copy()
        if self.task == "iron":
            info.update(
                inventory_mol=self.stock.copy(),
                reactor="Only at base. Use a positive integer N. split N consumes 2N liquid water and produces 2N hydrogen + N oxygen. reduce N uses N fayalite + 2N hydrogen to make 2N iron, N quartz and 2N steam. 1 mol iron weighs 55.845 grams. Steam stays steam. No partial orders.",
            )
        return info

    def _apply(self, words):
        if words == ["wait"]:
            return "waited"
        if words == ["sample"]:
            if (
                self.where == "base"
                or self.where in self.samples
                or len(self.samples) >= len(self.required)
            ):
                raise ValueError("no sample slot or invalid site")
            self.samples.append(self.where)
            if self.task == "iron":
                self.stock["fayalite"] = self.read(self.where)
            return "sample secured"
        if len(words) != 2:
            raise ValueError("expected a listed command")
        verb, arg = words
        dest = "base" if arg.lower() == "base" else arg.upper()
        if (
            verb == "scan"
            and dest in ("A", "B", "C")
            and self.task != "transect"
            and dest not in self.readings
        ):
            self.readings[dest] = self.read(dest)
            return "measured"
        if verb == "go" and dest in self.sites and dest != self.where:
            cost = self.cost(self.where, dest)
            if self.fuel < cost:
                raise ValueError("insufficient fuel")
            self.fuel -= cost
            self.where = dest
            return "arrived"
        if self.task == "iron" and self.where == "base" and verb in ("split", "reduce"):
            if (
                not arg.isascii()
                or not arg.isdigit()
                or not 1 <= len(arg) <= 5
                or not 1 <= int(arg) <= 10000
            ):
                raise ValueError("invalid batch size")
            n = int(arg)
            delta = (
                {"water": -2, "hydrogen": 2, "oxygen": 1}
                if verb == "split"
                else {
                    "fayalite": -1,
                    "hydrogen": -2,
                    "iron": 2,
                    "steam": 2,
                    "quartz": 1,
                }
            )
            after = self.stock.copy()
            for k, v in delta.items():
                after[k] += n * v
                if after[k] < 0:
                    raise ValueError(f"insufficient {k}")
            self.stock = after
            return "processed"
        raise ValueError("unavailable action")

    def step(self, action):
        if self.done:
            raise ValueError("episode already finished")
        self.turn += 1
        try:
            if not isinstance(action, str) or len(action) > 96:
                raise ValueError("invalid command")
            self.last = self._apply(action.strip().lower().split())
            return True
        except ValueError as err:
            self.last = "Rejected: " + str(err)
            return False

    def grade(self):
        checks = {"returned": self.where == "base", "sampled": bool(self.samples)}
        if self.task == "iron":
            checks.update(
                iron_target=self.stock["iron"] * 55845 >= 90_000_000,
                reserve=self.stock["water"] >= 300,
            )
        else:
            checks["correct_sites"] = sorted(self.samples) == sorted(self.required)
        return {
            "passed": all(checks.values()),
            "checks": checks,
            "turns": self.turn,
            "fuel_used": self.initial_fuel - self.fuel,
        }

    @property
    def done(self):
        return self.turn >= self.limit or self.grade()["passed"]
