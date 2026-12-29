"""Query a saved world or chemical survey. Run from the repository root."""

import argparse
import json
from pathlib import Path
import subprocess


class World:
    def __init__(self, folder):
        self.process = subprocess.Popen(
            ["target/release/world-physics", "agent", str(folder)],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
        )

    def request(self, op, **fields):
        self.process.stdin.write(json.dumps({"op": op, **fields}) + "\n")
        self.process.stdin.flush()
        line = self.process.stdout.readline()
        if not line:
            raise RuntimeError("Simulator closed the connection")
        reply = json.loads(line)
        if not reply["ok"]:
            raise ValueError(reply["error"])
        return reply["result"]

    def slice(self, biome, out, **options):
        return self.request("slice", biome=biome, out=out, **options)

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
        self.process.stdin.close()
        self.process.wait()
        self.process.stdout.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("world", type=Path, help="World directory or chemical cores file")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--biome", help="Slice a biome listed by the simulator")
    mode.add_argument("--metric", help="Read the peak bed for an element or phase, e.g. Cu")
    cli.add_argument("--depth-m", type=float, help="Restrict --metric to one depth below ground")
    cli.add_argument("--out", default="survey", help="New folder inside the world")
    args = cli.parse_args()
    if args.depth_m is not None and not args.metric:
        cli.error("--depth-m requires --metric")
    world = World(args.world)
    try:
        if args.biome:
            result = world.slice(args.biome, args.out)
        elif args.metric:
            result = world.peak(args.metric, depth_m=args.depth_m)
        else:
            result = world.request("survey" if args.world.is_file() else "biomes")
        print(json.dumps(result, indent=2))
    finally:
        world.close()
