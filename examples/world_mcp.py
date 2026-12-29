# /// script
# requires-python = ">=3.10"
# dependencies = ["mcp==1.30.0"]
# ///
"""Connect an MCP client to one local World Physics session over stdio."""

import argparse
import asyncio
import json
import os
from pathlib import Path
import sys

from mcp import types
from mcp.server import Server
from mcp.server.stdio import stdio_server

if __package__:
    from .agent import World
else:
    from agent import World


WRITES = ("create", "planet", "chemistry", "slice")


def tools_for(protocol, cores_file, allow):
    """Describe the available operations using bounds reported by the simulator."""
    tools = {}

    def tool(op, description, properties, *required):
        if op in WRITES and op not in allow:
            return
        name = f"world_{op}"
        tools[name] = types.Tool(
            name=name, description=description,
            inputSchema={
                "type": "object", "properties": properties,
                "required": list(required), "additionalProperties": False,
            },
            annotations=types.ToolAnnotations(
                readOnlyHint=op not in WRITES, destructiveHint=False,
                idempotentHint=op not in WRITES, openWorldHint=False,
            ),
        )

    def integer(limit, **extra):
        low, high = protocol["limits"][limit]
        return {"type": "integer", "minimum": low, "maximum": high, **extra}

    def vector(length, description):
        return {"type": "array", "items": {"type": "integer"},
                "minItems": length, "maxItems": length, "description": description}

    limit = integer("limit", default=5)
    spacing = {} if cores_file else {"spacing_km": integer("spacing_km", default=24)}
    depth = {"type": "number", "minimum": 0, "description": "Metres below the local surface"}
    tool("survey", "List sampled coordinates and metrics on the independent chemical grid.",
         spacing)
    tool("assay", "Rank positive concentrations by element or solid from world_survey. "
         "For a map, supply depth_m and map=true.",
         {**spacing, "metric": {"type": "string"}, "depth_m": depth,
          "map": {"type": "boolean"}, "limit": limit}, "metric")
    tool("core", "Read an exact chemical core, optionally by depth_m or one-based bed. "
         "Use at_km from world_assay or world_survey.",
         {**spacing, "at_km": vector(2, "Chemical grid coordinates in km"),
          "depth_m": depth, "bed": {"type": "integer", "minimum": 1}}, "at_km")
    if cores_file:
        return tools

    cell = vector(2, "Kilometre cell [east, south] from the northwest, 0–239 by 0–175")
    search = {
        "biome": {"type": "string"},
        "feature": {"type": "string", "enum": protocol["features"]},
        "near": cell,
    }
    unsigned = {"type": "integer", "minimum": 0, "maximum": 4294967295}
    tool("biomes", "List this region's biomes, feature counts, dimensions, seed and seal.", {})
    tool("find", "Find the nearest cells by biome, feature or both. Defaults to the map centre. "
         "Cave hits include passage.point_m for world_probe.",
         {**search, "limit": limit})
    tool("inspect", "Read a cell's climate, rock, water, cave intervals and globe location. "
         "Optional depth_m is measured below ground.",
         {"cell": cell, "depth_m": integer("depth_m")}, "cell")
    tool("probe", "Sample ground, normals, water and materials at exact positions. "
         "Use metres [east, south] at ground or [east, south, up] relative to sea level.",
         {"points_m": {"type": "array", "minItems": 1, "maxItems": 1024,
                       "items": {"type": "array", "minItems": 2, "maxItems": 3,
                                 "items": {"type": "number"}}}}, "points_m")
    tool("catchment", "Trace rainfall and annual river flow upstream and downstream of an inland cell.",
         {"cell": cell}, "cell")
    tool("irrigate", "Estimate a hypothetical annual diversion from source to one land cell. "
         "mm_year is the requested depth. No canals or changes to the world.",
         {"source": cell, "field": cell, "mm_year": unsigned}, "source", "field", "mm_year")
    tool("create", "Generate the detailed region from a seed in the new directory chosen by the host.",
         {"seed": unsigned}, "seed")
    tool("planet", "Simulate and save the surrounding globe and interior. Can take several minutes.",
         {"face": integer("face", default=32)})
    tool("chemistry", "Run 24 epochs on a separate chemical grid and save a survey. "
         "Smaller spacing increases runtime.", spacing)
    tool("slice", "Export a voxel cube and locator. Return anchor and surrounding cells. "
         "Select cell, or biome/feature "
         "with optional near, or origin_m alone. Cave searches target the passage at 1 m resolution. "
         "Use a fresh out name each time. surface adds height maps and a smooth mesh.",
         {**search, "cell": cell, "origin_m": vector(3, "Lower corner [east, south, up] in metres"),
          "out": {"type": "string", "pattern": "^[A-Za-z0-9_-]{1,64}$",
                  "description": "New child folder, excluding planet"},
          "side": integer("even_side", multipleOf=2, default=96), "step_m": integer("step_m"),
          "bottom_m": integer("bottom_m", description="Floor altitude, incompatible with origin_m"),
          "surface": {"type": "boolean"}}, "out")
    return tools


async def serve(world, tools, cores_file):
    server = Server("world-physics", instructions=(
        "Start with world_survey to discover chemical coordinates and units." if cores_file else
        "Start with world_biomes for a saved region or world_create for a new one. "
        "Regional cells use kilometres. Probes use metres. Chemical surveys have a separate grid."
    ))

    @server.list_tools()
    async def list_tools():
        return list(tools.values())

    @server.call_tool()
    async def call_tool(name, arguments):
        # A client can call an unlisted name directly. Enforce the same list here.
        if name not in tools:
            raise ValueError(f"Tool unavailable in this session: {name}")
        if name == "world_slice":
            return await asyncio.to_thread(world.slice, **arguments)
        return await asyncio.to_thread(world.request, name.removeprefix("world_"), **arguments)

    async with stdio_server() as (reader, writer):
        await server.run(reader, writer, server.create_initialization_options())


def print_config(path, binary, allow):
    command = [str(Path(__file__).resolve()), str(path)]
    if binary:
        command.extend(["--binary", str(binary)])
    for op in allow:
        command.extend(["--allow", op])
    config = {"command": sys.executable, "args": command}
    if os.environ.get("UV") and os.environ.get("UV_RUN_RECURSION_DEPTH"):
        # A uv script interpreter lives in a disposable cache. Relaunch via uv.
        version = f"{sys.version_info.major}.{sys.version_info.minor}"
        config = {"command": os.environ["UV"], "args": [
            "run", "--offline", "--python", version, "--script", *command,
        ]}
    print(json.dumps({"mcpServers": {"world-physics": config}}, indent=2))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("world", type=Path, help="World directory or a chemical cores file")
    cli.add_argument("--allow", action="append", choices=WRITES, default=[],
                     help="Enable one write operation. Repeat for each additional operation.")
    cli.add_argument("--binary", type=Path, help="Path to a prebuilt world-physics executable")
    cli.add_argument("--print-config", action="store_true",
                     help="Print client settings with absolute paths and exit")
    args = cli.parse_args()
    path = args.world.resolve()
    cores = path.is_file()
    if cores and args.allow:
        cli.error("a cores file is read-only")
    if path.is_dir() and not (path / "world.bin").is_file():
        cli.error("choose a directory with world.bin or a new path for --allow create")
    if not path.parent.is_dir():
        cli.error("the parent directory must exist")
    if not path.exists() and "create" not in args.allow:
        cli.error("world missing. Use --allow create to enable generation at a new path")
    binary = args.binary.resolve() if args.binary else None
    allow = set(args.allow)
    if path.exists():
        allow.discard("create")
    try:
        with World(path, binary=binary) as world:
            protocol = world.request("help")
            if "probe" not in protocol:
                cli.error("build world-physics v0.13.0 or later for this adapter")
            if path.exists():
                # Catch invalid cores or incompatible world files during setup.
                world.request("survey" if cores else "biomes")
            if args.print_config:
                print_config(path, binary, args.allow)
                return
            asyncio.run(serve(world, tools_for(protocol, cores, allow), cores))
    except (OSError, ValueError, RuntimeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
