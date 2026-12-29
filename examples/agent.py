"""Create or query a voxel world, or read a saved chemical survey."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import threading


class World:
    """One local simulator process pinned to a world directory or cores file."""

    def __init__(self, folder, *, binary=None):
        self.folder = Path(folder).absolute()
        if binary is None:
            name = "world-physics.exe" if os.name == "nt" else "world-physics"
            binary = Path(__file__).resolve().parents[1] / "target" / "release" / name
        try:
            self.process = subprocess.Popen(
                [binary, "agent", self.folder],
                stdin=subprocess.PIPE, stdout=subprocess.PIPE, encoding="utf-8",
            )
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f"Cannot find {binary}. Run cargo build --release --locked in the "
                "repository or specify the path to the simulator binary."
            ) from exc
        self._lock = threading.Lock()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def request(self, op, **fields):
        line = json.dumps({"op": op, **fields}, allow_nan=False)
        # Keep each write/read pair together when agents make concurrent calls.
        with self._lock:
            if self.process.stdin.closed:
                raise RuntimeError("World session is closed")
            self.process.stdin.write(line + "\n")
            self.process.stdin.flush()
            line = self.process.stdout.readline()
        if not line:
            raise RuntimeError("Simulator closed the connection")
        reply = json.loads(line)
        if not reply["ok"]:
            raise ValueError(reply["error"])
        return reply["result"]

    def slice(self, biome=None, out=None, **options):
        """Export a cube and include the anchor and surrounding cells in the reply."""
        if out is None:
            raise ValueError("Specify a new slice folder with out")
        result = self.request("slice", biome=biome, out=out, **options)
        path = self.folder / result["out"] / result["context"]
        context = json.loads(path.read_bytes())
        for key in ("anchor", "fields", "neighborhood"):
            result[key] = context[key]
        return result

    def probe(self, points_m):
        """Read ground or altitude samples in east, south, up order."""
        return self.request("probe", points_m=points_m)["samples"]

    def adjacent(self, tile, out, *, east=0, south=0, up=0, surface=False):
        """Move by whole cube widths, preserving the original grid and scale."""
        if tile["world"] != self.request("biomes")["world"]:
            raise ValueError("The source slice belongs to another world")
        width = tile["side"] * tile["step_m"]
        origin = [start + shift * width for start, shift in
                  zip(tile["min_m"], (east, south, up))]
        return self.slice(
            origin_m=origin, out=out, surface=surface,
            side=tile["side"], step_m=tile["step_m"],
        )

    def peak(self, metric, **options):
        """Follow the strongest positive reading to its exact bed and climate."""
        result = self.request("assay", metric=metric, limit=1, **options)
        if result["matches"]:
            hit = result["matches"][0]
            result["core"] = self.request(
                "core", at_km=hit["at_km"], bed=hit["bed"],
                spacing_km=result["survey"]["spacing_km"],
            )
        return result

    def close(self):
        with self._lock:
            if not self.process.stdin.closed:
                with self.process:
                    self.process.stdin.close()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("world", type=Path, help="World directory or chemical cores file")
    cli.add_argument("--binary", help="Path to a prebuilt world-physics executable")
    cli.add_argument("--seed", type=int, help="Generate a new region before querying it")
    cli.add_argument("--planet", action="store_true", help="Add the surrounding globe")
    cli.add_argument("--biome", help="Slice a biome listed by the simulator")
    cli.add_argument("--feature", choices=["river", "cave", "dry_cave", "flooded_cave"])
    cli.add_argument("--near", type=int, nargs=2, metavar=("EAST", "SOUTH"),
                     help="Find the closest match to this kilometre cell")
    cli.add_argument("--metric", help="Read the peak bed for an element or phase, e.g. Cu")
    cli.add_argument("--depth-m", type=float, help="Restrict --metric to one depth below ground")
    cli.add_argument("--out", default="survey", help="New slice folder inside the world")
    args = cli.parse_args()
    if args.depth_m is not None and not args.metric:
        cli.error("--depth-m requires --metric")
    if args.near and not (args.biome or args.feature):
        cli.error("--near requires --biome or --feature")
    if args.metric and (args.biome or args.feature or args.seed is not None or args.planet):
        cli.error("use --metric with an existing chemical survey")
    try:
        with World(args.world, binary=args.binary) as world:
            if args.seed is not None:
                result = world.request("create", seed=args.seed)
            if args.planet:
                result = world.request("planet")
            if args.biome or args.feature:
                result = world.slice(args.biome, args.out, feature=args.feature, near=args.near)
            elif args.metric:
                result = world.peak(args.metric, depth_m=args.depth_m)
            elif args.seed is None and not args.planet:
                result = world.request("survey" if args.world.is_file() else "biomes")
            print(json.dumps(result, indent=2))
    except (OSError, ValueError, RuntimeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
