# World Physics planet kit

[Download all three planets](https://github.com/newjordan/world-physics/releases/download/v0.10.1/world-physics-planets.zip) · [Download the offline explorer](https://github.com/newjordan/world-physics/releases/download/v0.10.1/planet-explorer.html) · [Get the generator](https://github.com/newjordan/world-physics/tree/v0.10.1)

Import `22/planet.glb` into a scene with a directional light. Rotate the model around its Y axis to watch the light catch the oceans. Swap in `22/cutaway.glb` at the same transform to see the mantle and core. Open `22/planet.vox` in a voxel editor to make your own cut. For a scene at human scale, start with `22/landing/surface.glb` or `22/landing/terrain.vox`.

The ZIP includes the explorer as `index.html`. Open it directly from disk. No server, account or generator is needed. The viewer uses WebGL 2 and browser gzip support. Without 3D acceleration it shows still previews.

| Folder | Radius | Gravity | Water area | Day | Included regional cell (x, y) |
|---|---:|---:|---:|---:|---|
| 22 | 7,581 km | 1.282 g | 63.5% | 54 h | 169, 27 · rocky coast |
| 4 | 4,931 km | 0.600 g | 55.3% | 25 h | 122, 11 · woodland |
| 6 | 6,441 km | 0.983 g | 56.4% | 50 h | 98, 102 · cliff and beach |

## Explore and save a site

Drag the globe or focus it and use the arrows. Scroll or press + and − to zoom. Home resets the view. Click a place to bring it to the centre. Switch to **Plates** to trace a boundary and compare the rocks on either side. **Save site JSON** records the map pixel, its elevation, the underlying crust column and the selected source melt.

**Save GLB** and **Save VOX** follow the selected shape. The plate colours are a viewer overlay on the surface. **More files** gives you the separate maps, metadata and material grid. The ZIP also contains the complete landing directories.

**Choose terrain** returns to the planet's detailed region. Click its map or use the arrow keys to select a 1 km cell. **Save location** includes a direction vector for placing a marker on the globe. The command below the map generates terrain around your selection. The three landscape download buttons always give you the included sample.

## Make another planet

From a [source checkout](https://github.com/newjordan/world-physics/tree/v0.10.1), build the CLI with Rust. Use new output directories for each command.

```sh
cargo build --release --locked
target/release/world-physics planet 22 target/my-planet 64
target/release/world-physics voxels 22 169 27 target/my-coast 32 64 --surface
```

`planet SEED NEW_DIRECTORY [FACE]` writes one planet, its maps and region. The second command exports a separate landscape. If the explorer shows a command starting with `world-physics`, substitute the path to your binary. The [terrain guide](https://github.com/newjordan/world-physics/blob/v0.10.1/docs/SURFACES.md) explains how to add the slower erosion pass with `--fine`.

To build a ZIP and an offline explorer with one landing per planet, use Python 3.10 or newer. The packager uses only the standard library.

```sh
python3 tools/planet_pack.py target/my-planets --seeds 22 4 6 --face 64
```

This writes `target/my-planets/index.html` and `target/my-planets.zip`. Substitute your own unsigned 32-bit seeds. Other seeds start at regional cell (120, 88). Change `SAMPLES` in the packager to choose other landings.

The first simulation can take several minutes per world. The generator caches the globe in `target/planet-cache/planet-bake`. Set `GLOBE_CACHE_DIR` to relocate it or `GLOBE_CACHE=0` to disable it. Record the generator version, seed **and face size** to reproduce the world. The CLI defaults to 32, the packager to 64. The accepted range is 16 through 96. Each cube face has FACE × FACE simulation cells. Changing this resolution can change tectonic history and the location of the detailed region. The output raster dimensions stay fixed.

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

From the unpacked ZIP, use this Python example to find the height and crust type at a pixel. Pick another pixel from a saved site to compare it.

```python
import json
import struct
from pathlib import Path

folder = Path("22")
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

The 24 melt records describe sources in weight percent. Oceanic floors use the ridge melt at `floor_epoch`, with water reported alongside the dry analysis. For the arc contribution to continental crust the model uses the latest arc melt. A zero `crust_arc_share` means that melt is shown only for comparison. A local rock can contain several sources. See the [chemical atlas](https://github.com/newjordan/world-physics/blob/v0.10.1/docs/CHEMISTRY.md) for sampled regional columns.

## Edit the interior

`planet.vox` contains a filled 112³ volume. `cutaway.vox` opens the same octant as the GLB. Sea level is 55 blocks from the centre. One block spans `voxels.step_m` metres, usually much thicker than an ocean or the crust. The exposed surface uses palette entries 128–239 to keep coastlines visible. Cutting through it reveals the original material colours inside.

For physical queries, read `materials.bin` from the uncut planet. Each unsigned byte is a material ID sampled at the block centre, including 0 for air. Look up names, counts and display colours in `planet.json` under `voxels.materials`. At byte offset `x + 112 × (y + 112 × z)`, the three grid directions are GLB +X, +Z, +Y. The corresponding VOX coordinate is `(x, 111 − y, z)`. A thin layer can fall between sample centres, so use the crust columns for thicknesses.

## Place a landing

Each `landing/` spans 2,048 m. `surface.glb` and `terrain.glb` share a local origin with axes east, up and south. One unit is one metre. Keep vertex colours on. The 129 × 129 height field samples every 16 m and the filled 64³ grid uses 32 m blocks. Read `tile.json` for actual bounds, height decoding and materials. The included landscapes use the regional surface sampler. See the [voxel guide](https://github.com/newjordan/world-physics/blob/v0.10.1/docs/VOXELS.md) for placement and clipping.

`region.png` shows the 240 × 176 km map. In `region.json`, read `cells[y × width + x]` using `fields`, starting in the northwest. Look up cover and surface rock in `covers` and `rocks`. Rain is annual in millimetres and temperature is in tenths of a degree Celsius. The region and landing share the same settings seal as the seed's [regional atlas](https://github.com/newjordan/world-physics/tree/v0.10.1).

Use the saved location's `glb_direction` to position a marker. To compute the direction yourself, take C, E and N from `planet.json` under `realm.glb_centre`, `glb_east` and `glb_north`. For the centre of a regional cell, use the following azimuthal equidistant projection.

```text
east  = (x + 0.5) × 1000 − width_m / 2
north = height_m / 2 − (y + 0.5) × 1000
d = hypot(east, north)
angle = d / radius_m
direction = C × cos(angle) + (E × east + N × north) × sin(angle) / d
```

At zero distance use C directly. Only this rectangle has the detailed regional simulation. The globe and region have separate formation and climate models, so even their planetary statistics can differ. The generator blends heights over a 30 km strip outside the rectangle. The landing works best as a separate scene. For model assumptions and scientific limitations see the [simulator notes](https://github.com/newjordan/world-physics/blob/v0.10.1/docs/SIMULATOR.md).

The kit uses the MIT license. Keep the included copyright and permission notices when sharing assets or substantial portions of the software.
