"""Query a saved world with JSON Lines. Run from the repository root."""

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

    def close(self):
        self.process.stdin.close()
        self.process.wait()
        self.process.stdout.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("world", type=Path)
    cli.add_argument("--biome", help="Choose a biome listed by the simulator")
    cli.add_argument("--out", default="survey", help="New folder inside the world")
    args = cli.parse_args()
    world = World(args.world)
    try:
        if args.biome:
            result = world.slice(args.biome, args.out)
        else:
            result = world.request("biomes")
        print(json.dumps(result, indent=2))
    finally:
        world.close()
