# Voxel landscapes

Open the [offline gallery](https://github.com/newjordan/world-physics/releases/download/v0.6.0/voxel-gallery.html) in a browser or unpack the [eight landscapes as a ZIP](https://github.com/newjordan/world-physics/releases/download/v0.6.0/world-physics-voxels.zip). The gallery is also in the ZIP as `index.html`.

- For a scene, import `terrain.glb`. The mesh has named materials, flat normals and metre units. Hide the Water node to inspect the shoreline. Water is opaque. On a dry tile only Terrain is present.
- For a voxel editor, open `terrain.vox`. The palette includes rock, land cover and water colours. The file contains one model with its interior filled.
- For a game or simulation, read `blocks.bin` with `tile.json`. It contains the original material at every position, including rock below the visible surface. The PNG is a transparent isometric preview.

The gallery works from disk. Drag or use the arrow keys with the terrain focused. Use the wheel or + and − to zoom and Home to reset. Try **Hide water** on Emerald Inlet. Under **Materials, raw data and generation** you can see the source materials and copy the command for that tile. The 3D view uses WebGL 2. Gallery downloads use the browser's gzip decompressor. If either feature is unavailable, the ZIP includes the previews and all original files.

For a matching smooth mesh, colour map, water mask and 16-bit heights, use [the fine terrain guide](https://github.com/newjordan/world-physics/blob/v0.7.0/docs/SURFACES.md). From v0.7.0, append `--surface` to keep the regional ground or `--fine` to run the 16 m erosion model.

## Make a tile

Use Rust 1.95 or newer. To reproduce the published samples, use [World Physics v0.6.0](https://github.com/newjordan/world-physics/tree/v0.6.0). From the source checkout, try

```sh
cargo run --release --locked -- voxels 22 88 32 my-inlet 40
```

This builds a 5.12 km square at 40 metres per voxel. It produces 483,768 filled voxels and 5,939 rectangular mesh faces. Each sample in the pack is 128 voxels on a side. The names below are labels for the samples.

| Folder | Landscape | Seed | Cell x, y | Metres per voxel |
|---|---|---:|---|---:|
| inlet | Emerald Inlet | 22 | 88, 32 | 40 |
| peaks | Cloud Ridge | 22 | 179, 131 | 40 |
| coast | Copper Coast | 22 | 119, 117 | 40 |
| mesa | Mesa Country | 41 | 138, 130 | 25 |
| lake | Highland Lakes | 22 | 78, 104 | 40 |
| valley | Ice-cut Valley | 22 | 54, 171 | 20 |
| cliff | Western Bluffs | 41 | 134, 134 | 40 |
| basin | Stone Basin | 41 | 181, 134 | 40 |

```text
world-physics voxels SEED X Y NEW_DIRECTORY [METRES [SIDE [BOTTOM_M]]]
```

- Pick a cell in the [regional atlas](https://github.com/newjordan/world-physics#world-physics). X ranges from 0 to 239 eastward, Y from 0 to 175 southward. Near the map edge the square shifts inward so every sample remains inside the region. Each export needs its own new directory.
- The voxel edge defaults to 20 metres. Choose an integer from 1 through 100. The side defaults to 128. Choose an even number from 16 through 192. Storage for the raw grid scales with the cube of the side.
- Automatic placement leaves room under the lowest ground for exposed strata and fits the highest ground or water. Very steep terrain or deep ocean may exceed the cube. Increase the side or explicitly choose the bottom elevation in metres relative to sea level, from −6,000 through 12,000. An explicit bottom cuts the volume at both ends. A completely empty volume is rejected.

To inspect the rock beneath the ice-cut valley, try a 640 m cube between elevations −1,500 m and −860 m.

```sh
cargo run --release --locked -- voxels 22 54 171 deep-rock 5 128 -1500
```

## Read a material in Python

Run this from the unpacked ZIP. The initial point is the lowest voxel near the centre of Emerald Inlet.

```python
import json
from pathlib import Path

folder = Path("inlet")
meta = json.loads((folder / "tile.json").read_text())
blocks = (folder / "blocks.bin").read_bytes()
materials = {p["id"]: p["name"] for p in meta["palette"]}
n = meta["side"]
assert len(blocks) == n ** 3

def sample(x, y, z):
    if not all(0 <= i < n for i in (x, y, z)):
        raise IndexError("outside the tile")
    material = blocks[x + n * (y + n * z)]
    centre = tuple(
        origin + (i + 0.5) * meta["step_m"]
        for origin, i in zip(meta["origin_m"], (x, y, z))
    )
    return materials[material], centre

print(sample(n // 2, n // 2, 0))
```

The `world-physics-voxel-1` manifest records a seed and world seal. Match both to `world.json` before using regional climate or soil data with a tile. `origin_m` gives the lower north-west corner as east, south and elevation. Horizontal metres start at the north-west map edge. The elevation datum is today's sea level. The requested cell may be offset from the tile centre at the map edge.

| File | Coordinate mapping from grid indices x, y, z |
|---|---|
| `blocks.bin` | Unsigned bytes, x fastest, then y, then z. Zero is air, 1 is sea water, 2 is fresh water. Look up the remaining IDs in the palette. |
| `terrain.vox` | Voxel at (x, side − 1 − y, z). Z points up. Palette zero is empty. Scale the editor units by `step_m` for metres. |
| `terrain.glb` | Mesh corners at ((x − side/2) × step, z × step, (y − side/2) × step). Y points up and positive Z points south. |

To position multiple GLBs in a scene, subtract a common reference point from each `glb_origin_m` and use the differences in east, elevation, south order. The origin is at the centre of the floor. Adjacent exports each have their own exterior faces. For seamless meshing, combine aligned raw grids before culling hidden faces at the join.

## Simulation and appearance

The [voxel engine](https://github.com/newjordan/world-physics/blob/v0.6.0/src/world/voxel.rs) samples the regional geology at voxel centres. Regional heights are interpolated from a 1 km grid. Finer steps sample the same simulated terrain more densely. Narrow rivers, caves and thin beds can fall between samples. Cave passages include a procedural layout. The regional geology and the [chemical survey](https://github.com/newjordan/world-physics/blob/v0.6.0/docs/CHEMISTRY.md) have separate histories.

`blocks.bin` keeps the simulated material, including interiors. The two visual exports share an occupancy grid and display palette. Exposed surfaces can be tinted by nearby land cover with procedural variations near transitions. Water colours vary with depth. These effects leave geometry and raw material IDs intact. In `tile.json`, `blocks` counts raw voxels and `display_blocks` counts coloured voxels. `srgb` gives three colour bytes. GLB materials include `extras.palette_id`. Adjacent faces of the same material are merged. Hidden faces are omitted, except that the solid faces behind water remain when the Water node is hidden.

The exporter follows the [MagicaVoxel VOX layout](https://github.com/ephtracy/voxel-model/blob/master/MagicaVoxel-file-format-vox.txt) and [binary glTF 2.0 layout](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html#glb-file-format-specification). All eight examples were checked with Three.js loaders and the Khronos glTF validator. See the [contributor checks](https://github.com/newjordan/world-physics/blob/v0.6.0/CONTRIBUTING.md) to rerun them.

The sample pack includes the project’s MIT license and copyright notices in `LICENSE`. Keep the notices with redistributed copies. See the [source and simulation notes](https://github.com/newjordan/world-physics/blob/v0.6.0/docs/SIMULATOR.md) for the underlying model.
