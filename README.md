[![World Physics · A voxel planet simulator. A cross-section through the simulated crust, mantle and core of World 22.](docs/world-22.jpg)](https://newjordan.github.io/world-physics/)

<p align="center">
  <strong><a href="https://newjordan.github.io/world-physics/">Explore a planet</a> &nbsp; · &nbsp; <a href="#build-your-own-planet">Build your own</a> &nbsp; · &nbsp; <a href="docs/AGENT.md">Control it with an agent</a></strong>
</p>

**World Physics is an open-source procedural voxel planet simulator.** Give it a seed to generate a globe, a planetary interior and a detailed region. Trace the path of rain to the sea, look for flooded passages or sample the rock beneath a biome. Bring your own art, game objects and rules.

[Try World 22 in your browser](https://newjordan.github.io/world-physics/). Turn the globe, switch to **Cutaway**, or press **Region** to locate the detailed map. Choose a biome and jump to the nearest river, dry cave or flooded passage. Copy the request for the simulator. The browser can also read your own `world.json` locally.

## Build your own planet

Use Rust 1.95 or newer. Run this in Bash with a new output directory. The first planetary simulation can take several minutes.

```sh
git clone https://github.com/newjordan/world-physics.git
cd world-physics
cargo build --release --locked
target/release/world-physics agent world-22 <<'JSON'
{"op":"create","seed":22}
{"op":"planet","face":32}
{"op":"biomes"}
JSON
```

Open **`world-22/atlas.html`** in your browser. The region covers 240 × 176 km at one kilometre per cell. The globe is coarser. `planet/planet.json` records where the region sits on the sphere. Change the seed and directory to build another world.

For a quick start, `cargo run --release --locked -- build 41 world-41` generates only the region and its offline atlas. You can add the globe later.

## Ask the world for a slice

An agent can discover which biomes exist, find a river in a forest and request a voxel volume there. Reuse the directory to query the same saved world.

```sh
target/release/world-physics agent world-22 <<'JSON'
{"op":"find","biome":"forest","feature":"river","limit":1}
{"op":"slice","biome":"forest","feature":"river","out":"bank","surface":true}
JSON
```

Open `world-22/bank/locator.png` to see the site on the map. **`context.json`** connects the slice to the world seal, globe coordinates, adjacent biomes, water flow, cave passages and local rock composition. The raw blocks and terrain meshes have no placed scenery. [Join neighbouring slices](docs/AGENT.md#join-adjacent-slices) to extend the same grid.

## Connect an agent

The [Python client](examples/agent.py) can build a region and return a slice with its surrounding cells in one command. Use a new folder for each seed.

```sh
python3 examples/agent.py world-caves --seed 22 --feature flooded_cave --near 120 88 --out tunnel
```

For a tool-calling assistant, [connect over MCP](docs/AGENT.md#connect-an-mcp-client). The local adapter opens one world read-only by default. You choose whether the assistant can export slices, create a region, build a globe or run chemistry. The [JSON Lines API](docs/AGENT.md) and Python client work without an MCP installation, model provider or API key.

## Explore the systems

| Question | Where to start |
| --- | --- |
| Where does this river get its water? | [Open the atlas](https://newjordan.github.io/world-physics/world-22.html#cell=111,89), select **Rivers** and follow the catchment upstream. |
| How much water could be diverted? | [Compare annual irrigation scenarios](docs/AGENT.md#water-and-irrigation) against the available flow and local water demand. |
| What lies below the surface? | [Find a cave](docs/AGENT.md#caves-and-rock) and inspect the wet and dry intervals in a column. |
| How does the chemistry change with depth? | [Explore a chemical survey](https://newjordan.github.io/world-physics/chemistry-22-24.html), [read a core with an agent](docs/AGENT.md#query-a-chemical-survey) or [run a survey](docs/CHEMISTRY.md). The survey has its own grid and history. |
| Where could I place my own objects? | [Probe the ground](docs/AGENT.md#sample-terrain-for-your-own-objects) for solid support, surface direction, open water and cave mouths. |
| Can I use my own renderer or engine? | Read the [voxel format](docs/VOXELS.md), [height fields](docs/SURFACES.md), [planet coordinates](docs/PLANETS.md) or [Godot loader](integrations/godot/README.md). |

The models use different scales and approximations. [Simulation notes](docs/SIMULATOR.md) explain what the results mean, cite the research and describe validation limits.

[Field guide](docs/EXPLORE.md) · [Contributing](CONTRIBUTING.md) · [Releases](https://github.com/newjordan/world-physics/releases) · [MIT license](LICENSE)
