# Voxel planets

Generate the globe from a saved region, then ask the [agent](AGENT.md) for a slice. This keeps both coordinate systems in the slice manifest.

```sh
cargo build --release --locked
target/release/world-physics agent world-22 <<'JSON'
{"op":"create","seed":22}
{"op":"planet","face":32}
{"op":"slice","biome":"forest","out":"survey","surface":true}
JSON
```

The globe lives in `world-22/planet/`. For just the planet, `target/release/world-physics planet 22 globe-22 32` also saves `globe-22/world.bin`. Use that directory with the agent to query the region. Each cube face has 16 to 96 cells along an edge. This resolution affects the simulation itself, including water coverage and where the detailed region sits.

The first simulation can take several minutes per world. The generator caches the globe in `target/planet-cache/planet-bake`. Set `GLOBE_CACHE_DIR` to relocate it or `GLOBE_CACHE=0` to disable it. Record the generator version, seed **and face size** to reproduce the world. Both the CLI and the agent default to 32 cells per face edge. The output raster dimensions stay fixed.

## Work at orbital scale

Both GLBs put the centre at the origin and sea level at a radius of one scene unit. Scale uniformly by your desired radius. North is +Y, longitude 0° on the equator is +Z and 90° east is +X. For latitude `a` and east longitude `b` in radians, the unit direction is `(cos(a) sin(b), sin(a), cos(a) cos(b))`.

- `planet.glb` has 65,024 triangles, UVs, an embedded sRGB base colour and a metallic-roughness texture. It follows the top of water and the dry land. For legibility the mesh multiplies relief by 24 and limits the radial offset to ±0.08. Use the height field for true ground elevations.
- `cutaway.glb` is a stepped mesh with the positive X, Y, Z octant removed. Keep vertex colours enabled. The voxel edges can project slightly outside the smooth surface.
- `planet.json` gives the physical radius, gravity, rotation, tilt and scale. Core radii measure out from the centre. The mantle boundary depths measure down from sea level. `preview.png` is a transparent 512 px view centred over the detailed region.

### Texture and data maps

The 1024 × 512 maps share equirectangular coordinates. The top left is northwest. The centre of pixel (x, y) has longitude `360 × (x + 0.5) / 1024 − 180` and latitude `90 − 180 × (y + 0.5) / 512` in degrees. Wrap horizontally and clamp vertically. Use nearest-neighbour reads for IDs and masks. Disable colour conversion and lossy compression for data maps.

| File | Meaning |
|---|---|
| `albedo.png` | Unlit sRGB colour. The palette uses warmth, latitude, elevation, water and seeded noise to suggest terrain, snow and ice. It does not predict vegetation or ice extent globally. |
| `metallic-roughness.png` | Linear data. Red is 255, green is roughness (72 over water, 224 over dry land), blue is metallic (0). |
| `height.png`, `height.r16` | Identical 16-bit ground samples, including the seafloor. For sample q, height in metres is `maps.height_base_m + q × maps.height_range_m / 65535` from `planet.json`. |
| `water.png` | Dry 0, fresh water 128, sea 255. `maps.water_area_fraction` weights submerged pixels by latitude, including those painted as ice. |
| `cells.r16` | Zero-based index into `crust.json` rows for each map pixel. Both R16 files contain unsigned little-endian words with no header, x increasing fastest. |

### Trace a pixel to its crust

From the repository root, use this Python example to find the height and crust type at a pixel. Pick another pixel from a saved site to compare it.

```python
import json
import struct
from pathlib import Path

folder = Path("world-22/planet")
maps = json.loads((folder / "planet.json").read_bytes())["maps"]
crust = json.loads((folder / "crust.json").read_bytes())
x, y = 256, 256
offset = 2 * (y * maps["width"] + x)

def word(name):
    return struct.unpack_from("<H", (folder / name).read_bytes(), offset)[0]

height = maps["height_base_m"] + word("height.r16") * maps["height_range_m"] / 65535
column = dict(zip(crust["fields"], crust["rows"][word("cells.r16")]))
print(round(height), "m", column["kind"], "plate", column["plate"])
if column["kind"] == "ocean":
    melt = crust["melts_wt_pct"][column["floor_epoch"]]["ridge"]
    print("Ridge source, wt%", dict(zip(crust["oxide_order"], melt)))
```

At face size 64 each globe has 24,576 crust cells. Their centres and areas in steradians describe the coarser plate grid. A cell's `ground_m` can differ from the interpolated map height. Continental crust can lie under water. The `margin` field uses the cell’s final height. Land starts at 0 m and shelf extends down to −140 m. A deeper cell adjoining land or shelf is slope. The rest is deep floor. Use `water.png` for the finer shoreline. `beta` measures stretching. The crust thickness excluding sediment is `crust_m + floor_m`. Arc shares refer to the corresponding crust or sediment component.

The 24 melt records describe sources in weight percent. Oceanic floors use the ridge melt at `floor_epoch`, with water reported alongside the dry analysis. For the arc contribution to continental crust the model uses the latest arc melt. A zero `crust_arc_share` means that melt is shown only for comparison. A local rock can contain several sources. See the [chemical atlas](CHEMISTRY.md) for sampled regional columns.

## Edit the interior

`planet.vox` contains a filled 112³ volume. `cutaway.vox` opens the same octant as the GLB. Sea level is 55 blocks from the centre. One block spans `voxels.step_m` metres, usually much thicker than an ocean or the crust. The exposed surface uses palette entries 128–239 to keep coastlines visible. Cutting through it reveals the original material colours inside.

For physical queries, read `materials.bin` from the uncut planet. Each unsigned byte is a material ID sampled at the block centre, including 0 for air. Look up names, counts and display colours in `planet.json` under `voxels.materials`. At byte offset `x + 112 × (y + 112 × z)`, the three grid directions are GLB +X, +Z, +Y. The corresponding VOX coordinate is `(x, 111 − y, z)`. A thin layer can fall between sample centres, so use the crust columns for thicknesses.

## Locate a slice on the planet

Read `world-22/survey/context.json`. Its anchor identifies the requested cell. The actual bounds of the exported cube can shift near the map edge. The local GLB uses metres east, up and south from the centre of the floor. See the [voxel guide](VOXELS.md) for axes and materials.

`region.png` shows the 240 × 176 km region. In `region.json`, read `cells[y × width + x]` using `fields`, starting in the northwest. The region and the slice must have matching settings seals.

Use `planet.glb_direction` in the slice context to position a marker. To compute the direction yourself, take C, E and N from `planet.json` under `realm.glb_centre`, `glb_east` and `glb_north`. For the centre of a regional cell, use the following azimuthal equidistant projection.

```text
east  = (x + 0.5) × 1000 − width_m / 2
north = height_m / 2 − (y + 0.5) × 1000
d = hypot(east, north)
angle = d / radius_m
direction = C × cos(angle) + (E × east + N × north) × sin(angle) / d
```

At zero distance use C directly. Only this rectangle has the detailed regional simulation. The globe and region have separate formation and climate models, so even their planetary statistics can differ. The generator blends heights over a 30 km strip outside the rectangle. For model assumptions and scientific limitations see the [simulator notes](SIMULATOR.md).

The simulator uses the MIT license. Keep the included copyright and permission notices when sharing assets or substantial portions of the software.
