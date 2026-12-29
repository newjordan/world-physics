# /// script
# requires-python = ">=3.10"
# dependencies = ["mcp==1.30.0"]
# ///
"""Run with uv run --script tests/test_world_mcp.py after a release build."""

import asyncio
from contextlib import asynccontextmanager
from importlib.util import find_spec
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

if find_spec("mcp"):
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client

if __package__:
    from .test_agent import sample_cores
else:
    from test_agent import sample_cores


SERVER = Path(__file__).resolve().parents[1] / "examples/world_mcp.py"


@asynccontextmanager
async def connect(path, *allow):
    # Exercise the actual printed client configuration from another working directory.
    args = [sys.executable, str(SERVER), str(path), "--print-config"]
    for op in allow:
        args.extend(["--allow", op])
    config = await asyncio.to_thread(subprocess.check_output, args, cwd=path.parent)
    entry = json.loads(config)["mcpServers"]["world-physics"]
    params = StdioServerParameters(**entry, cwd=path.parent)
    async with stdio_client(params) as streams:
        async with ClientSession(*streams) as session:
            await session.initialize()
            yield session


@unittest.skipUnless(find_spec("mcp"), "optional MCP SDK")
class WorldMCPTest(unittest.IsolatedAsyncioTestCase):
    async def call(self, session, tool, **arguments):
        result = await session.call_tool(f"world_{tool}", arguments)
        self.assertFalse(result.isError, result.content)
        self.assertEqual(json.loads(result.content[0].text), result.structuredContent)
        return result.structuredContent

    async def test_region(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "my region"
            async with connect(path, "create", "slice") as session:
                tools = {t.name: t for t in (await session.list_tools()).tools}
                self.assertFalse(tools["world_slice"].annotations.readOnlyHint)
                self.assertNotIn("world_planet", tools)
                self.assertNotIn("world_chemistry", tools)
                self.assertTrue((await session.call_tool("world_create", {"seed": -1})).isError)
                self.assertFalse(path.exists())
                region = await self.call(session, "create", seed=22)
                self.assertEqual(region["world"]["seed"], 22)
                self.assertTrue((await session.call_tool("world_create", {"seed": 41})).isError)
                hit = await self.call(session, "find", feature="flooded_cave", limit=1)
                site = hit["matches"][0]
                point = site["passage"]["point_m"]
                readings = await self.call(session, "probe", points_m=[point])
                self.assertTrue(readings["samples"][0]["in_cave"])
                export = dict(out="water", biome=site["biome"], feature="flooded_cave",
                              near=site["cell"], side=32)
                for invalid in [dict(op="planet"), dict(out="../outside"), dict(side=17)]:
                    error = await session.call_tool("world_slice", {**export, **invalid})
                    self.assertTrue(error.isError)
                self.assertFalse((path / "water").exists())
                tile = await self.call(session, "slice", **export)
                self.assertEqual(tile["world"], region["world"])
                self.assertEqual(tile["cell"], site["cell"])
                context = json.loads((path / "water" / tile["context"]).read_text())
                self.assertEqual(context["world"], region["world"])
                for key in ("anchor", "fields", "neighborhood"):
                    self.assertEqual(tile[key], context[key])
                self.assertTrue(tile["anchor"]["cave_networks"])
                self.assertTrue((await session.call_tool("world_slice", export)).isError)

            async with connect(path) as session:
                tools = (await session.list_tools()).tools
                self.assertTrue(all(t.annotations.readOnlyHint for t in tools))
                attempt = await session.call_tool("world_slice", dict(export, out="denied"))
                self.assertTrue(attempt.isError)
                self.assertFalse((path / "denied").exists())
                summary, site, inland, diverted = await asyncio.gather(
                    self.call(session, "biomes"),
                    self.call(session, "inspect", cell=[120, 88], depth_m=20),
                    self.call(session, "catchment", cell=[111, 89]),
                    self.call(session, "irrigate", source=[111, 89], field=[120, 88], mm_year=100),
                )
                self.assertEqual(summary, region)
                self.assertIn("anchor", site)
                self.assertEqual(inland["source"], [111, 89])
                self.assertFalse(diverted["scenario"]["persisted"])

    async def test_standalone_survey(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "cores.json"
            path.write_text(json.dumps(sample_cores()))
            async with connect(path) as session:
                names = {t.name for t in (await session.list_tools()).tools}
                self.assertEqual(names, {"world_survey", "world_assay", "world_core"})
                info = await self.call(session, "survey")
                self.assertEqual(info["survey"]["spacing_km"], 8)
                peak = await self.call(session, "assay", metric="Cu", limit=1)
                hit = peak["matches"][0]
                core = await self.call(session, "core", at_km=hit["at_km"], bed=hit["bed"])
                self.assertEqual(core["layers"][0]["trace_ppm"]["Cu"], hit["value"])


if __name__ == "__main__":
    unittest.main()
