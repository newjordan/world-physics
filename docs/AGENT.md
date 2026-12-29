# Control a simulated world

`world-physics agent DIRECTORY` reads one JSON request per line and flushes one JSON response per line. Standard error carries progress. A session holds the saved region in memory. Closing stdin ends the session. The [Python client](../examples/agent.py) uses only the standard library.

Build with `cargo build --release --locked`. The examples use the local executable. Change the directory to open another world.

```sh
target/release/world-physics agent world-22 '{"op":"help"}'
```

With a single request on the command line, failure returns a nonzero exit status. In a stream, an invalid request returns an error and the session remains usable. Send an optional `id` to match the reply.

```json
{"id":"probe","op":"inspect","cell":[-1,0]}
```
```json
{"id":"probe","ok":false,"error":"cell must be [x,y] in 0..239 east, 0..175 south"}
```

Successful replies carry `ok: true` and a `result` object. Read `result.world.seal` alongside the seed when joining regional data. Generated folders must be new. A failed request does not permit overwriting an existing directory.

## Connect an MCP client

The optional [Model Context Protocol adapter](../examples/world_mcp.py) runs as a local child process over standard input and output. It exposes the same simulator operations as named tools. Use the scripts from `main` with a v0.13.0 or compatible release build.

With [uv](https://github.com/astral-sh/uv) and the release executable, start with a saved region. Skip the first line if you already have `world-22/world.bin`.

```sh
python3 examples/agent.py world-22 --seed 22
uv run --python 3.13 --script examples/world_mcp.py world-22 --print-config
```

The second command prepares the Python SDK and prints a client configuration with absolute paths. Merge the `world-physics` entry into your client's `mcpServers`, or copy its command and arguments into the client's stdio settings. Restart the connection. The generated uv command runs offline using the cached dependencies. Run the setup command again if you move the checkout or clear that cache. You can also install `mcp==1.30.0` in a Python 3.10+ virtual environment and run the script with that environment's Python. Use `--binary /path/to/world-physics` for a custom executable.

Try this request in your assistant.

> Find a flooded cave near cell [120, 88]. Probe the passage midpoint and the ground directly above it. Give me the seed, cell, biome, rock and material at each point.

The assistant can use `world_biomes`, `world_find`, `world_probe` and `world_inspect` to answer. `world_catchment` traces runoff. `world_irrigate` computes a hypothetical annual water budget without altering the region. Chemical tools use a separate grid. Point the same script at a downloaded `cores.json` to offer only `world_survey`, `world_assay` and `world_core`.

### Let an assistant export a slice

The host chooses the world path and enables each write operation separately. To add just the slice tool, regenerate the configuration and replace the previous entry.

```sh
uv run --python 3.13 --script examples/world_mcp.py world-22 --allow slice --print-config
```

> Export a 32-voxel cube at the nearest flooded cave in scrub. Name the folder tunnel. Explain what occupies the same cell above the passage, then compare the surface rock with the neighbouring cells.

`world_slice` returns the anchor, neighbourhood rows and their field names inline. The saved folder contains the raw voxels, terrain mesh, location map and full context. A repeated output name fails. Choose a new name or reuse the files.

### Build a planet from an assistant

Choose a new directory with an existing parent. This example enables all four write operations. Drop any `--allow` pair you do not want.

```sh
uv run --python 3.13 --script examples/world_mcp.py world-new \
  --allow create --allow planet --allow chemistry --allow slice --print-config
```

> Use world_create with seed 22. Run world_planet at face 32. Find a river in a forest and export a slice called bank with the smooth surface. Report its latitude, longitude and world seal.

Ask for `world_chemistry` with `spacing_km` 24 to generate a survey, then `world_assay` with metric `Cu` and limit 1 to locate the strongest copper reading. Run these operations in order. Globe and chemistry generation can take minutes. Set the client's tool timeout accordingly. A timeout can leave an operation running, so check the output directory before retrying. The globe can use its usual [local cache](PLANETS.md). Reconnect without write permissions for read-only exploration.

## Use Python directly

The [standard-library client](../examples/agent.py) finds the release binary relative to the script. The world path is relative to your current directory. For example, create a new region, add its globe, then export a river site in one process.

```sh
python3 examples/agent.py world-rivers --seed 22 --planet --biome forest --feature river --out bank
```

Omit `--seed` to reopen the region. Omit `--planet` if the globe already exists or you only need the region. With no options, the script lists available biomes and features. You can filter by biome, feature or both and pass `--near EAST SOUTH` in kilometre cells. Each successful step saves its own output. If your query has no match, reopen the same directory and try another filter.

## World lifecycle

| Operation | Input | Effect |
| --- | --- | --- |
| `help` | None | List examples, units, features and limits. Works before creation. |
| `create` | `seed` from 0 to 4294967295 | Generate the regional geology, ecology, drainage and history in a new directory. Write `world.bin`, `world.json`, `history.json`, `atlas.html` and `atlas.png`. |
| `planet` | Optional `face` from 16 to 96, default 32 | Simulate the surrounding globe and interior with this exact region. Save `planet/`, including `planet.json`, `crust.json` and `materials.bin`. Changing face resolution can change the planet. |
| `biomes` | None | Return biome and feature counts, map dimensions, seal and number of cave networks. |
| `chemistry` | Optional `spacing_km` from 4 to 48, default 24 | Run 24 epochs on a separate grid and save `chemistry-N/chemistry.html`, `cores.json`, `realm.json` and `surface.png`. Smaller spacing increases cost. |

A directory made with `build` or `planet` can also be opened by the agent when it contains `world.bin`. The globe is optional. Generate it before slicing to include the anchor's latitude, longitude and GLB direction in the slice. Without a globe, `planet` in the slice context is null. A later `inspect` can resolve an earlier anchor after the globe exists.

## Find and sample a biome

Coordinates are `[x,y]` in kilometres from the northwest corner, east then south, starting at zero. Valid cells are 0–239 by 0–175. Use `biomes` to discover the available names on this seed. Some worlds have no cells of a given type. The `feature_cells` table counts river, cave, dry cave and flooded cave cells for each biome. A single cell can have both dry and flooded passages.

```jsonl
{"op":"biomes"}
{"op":"find","biome":"forest","feature":"river","near":[120,88],"limit":3}
{"op":"inspect","cell":[111,89],"depth_m":200}
{"op":"slice","biome":"forest","feature":"river","near":[120,88],"out":"riverbank","surface":true}
```

`find` returns a total and up to `limit` matches (1–100, default 5). Use a biome, a feature (`river`, `cave`, `dry_cave` or `flooded_cave`) or both. The river filter uses the simulator's stream threshold of 30 million m³/year, excluding sea cells. The cave filter looks for a generated network rooted in the cell. Results sort by squared distance from `near` (default `[120,88]`), then row and column. A missing biome or empty intersection returns an error.

`slice` accepts the same search fields except `limit` and uses the first match. Pass `cell` alone for a specific map cell or [use an exact origin](#join-adjacent-slices) for a metre-aligned volume. A biome constrains the anchor. A large slice can legitimately cross a boundary. Use the atlas's **Query this cell with an agent** panel to save requests for the current selection.

| Slice parameter | Meaning |
| --- | --- |
| `out` | Required new child directory name, 1–64 ASCII letters, digits, hyphens or underscores. `planet` is reserved. |
| `side` | Even number of voxels per axis from 16 to 192, default 96. |
| `step_m` | Integer voxel edge from 1 to 100 m. Defaults to 20 m, increasing in 20 m steps if the vertical relief requires it. Cave searches default to 1 m. Explicit sizes stay fixed. |
| `bottom_m` | Optional integer floor altitude from −6,000 to 12,000 m relative to sea level. An explicit window can truncate the surface. A completely empty volume is rejected. |
| `surface` | Optional boolean, default false. Add a smooth surface and height maps for the same footprint. |

For a biome, feature or cell request, the volume shifts inward near a map edge. Its `anchor_m` remains at the selected cell centre. Use `context.json` for the actual lower corner, exclusive upper corner and a one-cell border around the sampled footprint. In `locator.png`, white marks the requested cell and orange outlines the footprint. At very small scales the cross can obscure the outline. The region and raw grid use east, south and up. The GLB uses east, up and south from the centre of the cube floor. See the [format reference](VOXELS.md) for indexing.

## Sample terrain for your own objects

Use `probe` when your agent or engine needs values without writing a slice to disk. For example, check several ground points before placing an object or ask what occupies a point inside a cave.

```jsonl
{"op":"probe","points_m":[[111500,89500],[120500,88500],[120500,88500,68.5],[120500.5,88500.5,87.5]]}
```

Each of the 1–1,024 points is either `[east,south]` for the interpolated ground or `[east,south,up]` for an exact altitude. All values are **metres**. East runs from 0 up to 240,000 and south from 0 up to 176,000, excluding the upper endpoints. Altitudes range from −20,000 to 32,000 relative to sea level. Fractional metres are valid. The response preserves the input order in `samples`. An invalid point rejects the entire batch.

- `point_m` gives the exact sampled position. `solid`, `material_id` and `material` describe what occupies it. For rock, `recipe_parts_per_thousand` gives the material's reference composition. It is null for air, water and loose surface material.
- `ground_normal` is a unit vector in east, south, up order, estimated from ground heights one metre either side of the point. At a boundary the baseline shortens. To orient an object in a Y-up GLB scene use `[normal[0], normal[2], normal[1]]`.
- `ground_m` is the ground elevation, including channel cuts. A cave mouth can open through this surface. Check `solid` at the ground before using it as support.
- `water_surface_m` and `water_depth_m` refer to open water over the ground. A dry surface has a null water level and zero depth. `in_cave` and `cave_intervals` describe the underground column separately.

In World 22 the first point lies on a river bed. The second is air at a cave mouth, the third is fresh water inside limestone and the fourth samples chalk. To reproduce a raw block, probe its centre at `min_m + (index + 0.5) × step_m` on each axis.

## Join adjacent slices

Start with any biome, cell or feature. Use its returned `min_m`, `max_exclusive_m`, `step_m` and `side` to extend the same grid. For an eastern neighbour, take the original upper east coordinate and keep the original south coordinate and floor. The [Python client](../examples/agent.py) does this calculation and checks the source world.

```python
from examples.agent import World

with World("world-22") as world:
    west = world.slice("forest", "west", feature="river", surface=True)
    east = world.adjacent(west, "east", east=1, surface=True)
    assert west["max_exclusive_m"][0] == east["min_m"][0]
    print(west["fields"], west["neighborhood"])
    print(world.probe([west["anchor_m"], east["anchor_m"]]))
```

For a precise volume, provide `origin_m` as the integer west, north and bottom boundaries, measured east, south and up. Use a matching voxel size and side length on every tile. These two 64 m cubes meet at 120,532 m east.

```jsonl
{"op":"slice","origin_m":[120468,88468,37],"step_m":1,"side":64,"out":"passage-west"}
{"op":"slice","origin_m":[120532,88468,37],"step_m":1,"side":64,"out":"passage-east"}
```

`origin_m` replaces all other location fields, including `bottom_m`. Its altitude uses the same −6,000 to 12,000 m limits. The agent rejects a footprint crossing the map edge and a volume made entirely of air. The slice metadata uses the exact horizontal midpoint as `anchor_m` and reports the kilometre cell containing it. The [voxel guide](VOXELS.md) explains how to place the meshes together and remove interior faces.

## Caves and rock

```jsonl
{"op":"find","feature":"cave","limit":3}
{"op":"inspect","cell":[120,88],"depth_m":20}
{"op":"slice","feature":"dry_cave","near":[120,88],"side":32,"out":"dry-shaft"}
{"op":"slice","feature":"flooded_cave","near":[120,88],"side":32,"out":"flooded-tunnel"}
```

`inspect` reports regional climate, soil and flow, networks rooted in the cell, and void intervals intersecting its centre column. The intervals give floor and ceiling elevations relative to sea level. The column sample measures `depth_m` below interpolated ground (0–10,000 m, default 0). It may be water or air. The regional rock uses the cell's own surface and its prescribed elemental recipe in parts per thousand by mass. The independent [chemical survey](CHEMISTRY.md) cannot be joined to individual voxels by seed.

Cave matches include a `passage.point_m` you can pass directly to `probe`. This targets the largest matching centre-column interval below the ground. A null passage means the network has no matching interval at the centre. In that case pick another cell or set an explicit floor.

A cave slice without a floor centres its vertical window on that passage. On World 22, the two requests above stay in the same scrub cell but select different elevations. Coarse samples can miss narrow passages. For an exact window around the flooded limestone passage in World 22, try `{"op":"slice","cell":[120,88],"step_m":1,"side":64,"bottom_m":37,"out":"wet"}`.

## Water and irrigation

```jsonl
{"op":"catchment","cell":[111,89]}
{"op":"irrigate","source":[111,89],"field":[120,88],"mm_year":100}
```

`catchment` follows the saved drainage links upstream, totals rain over the contributing area and follows flow downstream to the final inland cell. The annual balance is rain = outflow + water returned to air. All volume fields ending in `m3_year` use cubic metres per year. The raw atlas and `inspect` field `outflow_thousand_m3_year` uses thousands.

`irrigate` is a **read-only annual scenario** with one inland source and one 1 km² land cell. Supply a nonnegative integer depth in millimetres. One millimetre over this cell is 1,000 m³. The model caps net consumption by the unmet evaporative demand of the field and the smallest baseline flow along the downstream route. It subtracts the same consumed volume from each downstream reading. Repeated calls are independent.

This calculation assumes conveyance is possible and all applied water is consumed. It does not route canals, simulate pumping or return flows, change crops or update the saved world. The annual estimates do not resolve seasonal supply.

## Query a chemical survey

You can start with the [World 22 core file](https://github.com/newjordan/world-physics/releases/download/v0.5.0/cores-22-24.json). Save it in the project directory. This read-only session uses the downloaded measurements directly and skips world generation.

```sh
target/release/world-physics agent cores-22-24.json <<'JSON'
{"op":"survey"}
{"op":"assay","metric":"Cu","limit":1}
{"op":"core","at_km":[180,12],"depth_m":137}
{"op":"assay","metric":"Li","depth_m":137,"map":true}
JSON
```

On World 22 at 24 km spacing, the copper peak is in bed 5 of the core at **180, 12 km**. At 137 m depth this volcanic sandstone contains 508.9427 ppm copper and 56.9991 ppm lithium. The final request returns a lithium reading for each sampled column at that depth.

The Python example can follow a peak straight to its core, bed and climate record. Omit `--depth-m` to search all depths.

```sh
python3 examples/agent.py cores-22-24.json --metric Cu --depth-m 137
```

You can also open the [chemical atlas](https://newjordan.github.io/world-physics/chemistry-22-24.html), select an element, location and depth, and expand **Query this depth with an agent**. Save both the requests and core data. The command in the panel replays that selection offline.

### Survey operations

| Operation | Input | Result |
| --- | --- | --- |
| `survey` | No required fields | Get coordinate axes, column and bed counts, deepest sample and the available metrics grouped by unit. |
| `assay` | A case-sensitive `metric` from `trace_ppm` or `solid_percent`. Optional `depth_m`, `map` and `limit` | Return the largest positive readings, with bed numbers and intervals. Omit the depth to search all beds of positive thickness. At a specified depth use `map: true` to include every column. |
| `core` | Exact `at_km: [x,y]`. Optionally select either `depth_m` or a one-based `bed` | Read the whole core log or a single layer. The log includes trace concentrations, solid mass fractions and the end-of-epoch climate record when available. |

In a world directory, first run `{"op":"chemistry","spacing_km":24}` once. These three queries accept `spacing_km` to select a saved survey, defaulting to 24. The agent checks the seed and spacing before opening it. A session opened directly on a file uses the file's own spacing. It accepts `help` and the three operations above.

- Pick an exact pair from `x_km` and `y_km`. The chemical grid is independent of the terrain. A core's coordinates do not identify the chemistry of a voxel.
- Depth is a nonnegative number of metres below each local surface. A contact belongs to the lower bed. Zero-thickness entries remain accessible by bed number. A core query beyond the log returns `below_stack: true` and empty `layers`.
- Trace elements are in ppm by total bed mass. In `assay`, solid phase readings use percentages of solid mass. In a `core` log, `phase_fraction` and `glass_fraction` are fractions from 0 to 1. [Reading a core](CHEMISTRY.md) explains the measurements and climate history.
- An assay returns up to `limit` matches (1–100, default 5). Ties follow row order, then surface-first bed order. Counts for `positive`, `zero`, `missing` and `below_stack` cover the whole search.
- `map.rows` follows row order. Each row is `[x_km,y_km,bed,value]`. A zero is a measured zero. A null value with a bed number means no assay. Two nulls mean the core ends above this depth.
