# Sampling the voxel world

A slice is a window into a saved region. Use the [agent](AGENT.md) to find an actual biome, river or cave. A specific cell is also valid. For example, after generating World 22, request

```sh
target/release/world-physics agent world-22 '{"op":"slice","biome":"forest","out":"survey","surface":true}'
```

Start with `context.json` and `locator.png`. They locate the sample on the parent map. `tile.json` describes the actual voxel grid. Use `blocks.bin` for simulation data, `terrain.vox` for a filled volume and `terrain.glb` for its visible faces. The optional [continuous surface](SURFACES.md) supplies height and water maps.

## Low-level export

The positional command rebuilds the region from the seed. Use the agent to read a saved world.

```text
world-physics voxels SEED X Y NEW_DIRECTORY [METRES [SIDE [BOTTOM_M]]]
```

- Pick a cell in the [regional atlas](https://newjordan.github.io/world-physics/world-22.html). X ranges from 0 to 239 eastward, Y from 0 to 175 southward. Near the map edge the square shifts inward so every sample remains inside the region. Each export needs its own new directory.
- The voxel edge defaults to 20 metres. Choose an integer from 1 through 100. The side defaults to 128. Choose an even number from 16 through 192. Storage for the raw grid scales with the cube of the side.
- Automatic placement leaves room under the lowest ground for exposed strata and fits the highest ground or water. Very steep terrain or deep ocean may exceed the cube. Increase the side or explicitly choose the bottom elevation in metres relative to sea level, from −6,000 through 12,000. An explicit bottom cuts the volume at both ends. A completely empty volume is rejected.

To inspect the rock beneath the ice-cut valley, try a 640 m cube between elevations −1,500 m and −860 m.

```sh
cargo run --release --locked -- voxels 22 54 171 deep-rock 5 128 -1500
```

## Read a material in Python

Run this from the repository root. The initial point is the lowest voxel near the centre of the slice.

```python
import json
from pathlib import Path

folder = Path("world-22/survey")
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

The `world-physics-voxel-1` manifest records a seed and world seal. Match both to `world.json` before using regional climate or soil data with a tile. `origin_m` gives the lower north-west corner as east, south and elevation. Horizontal metres start at the north-west map edge. The elevation datum is today's sea level. The requested cell may be offset from the tile centre at the map edge. `anchor_m` records its sample position in east and south metres. With an [explicit origin](AGENT.md#join-adjacent-slices) the anchor is the exact horizontal midpoint, which can lie anywhere inside `requested_cell`.

| File | Coordinate mapping from grid indices x, y, z |
|---|---|
| `blocks.bin` | Unsigned bytes, x fastest, then y, then z. Zero is air, 1 is sea water, 2 is fresh water. Look up the remaining IDs in the palette. |
| `terrain.vox` | Voxel at (x, side − 1 − y, z). Z points up. Palette zero is empty. Scale the editor units by `step_m` for metres. |
| `terrain.glb` | Mesh corners at ((x − side/2) × step, z × step, (y − side/2) × step). Y points up and positive Z points south. |

To position multiple GLBs in a scene, subtract a common reference point from each `glb_origin_m` and use the differences in east, elevation, south order. The origin is at the centre of the floor. Adjacent exports each have their own exterior faces. For seamless meshing, combine aligned raw grids before culling hidden faces at the join.

## Simulation and appearance

The [voxel engine](../src/world/voxel.rs) samples the regional geology at voxel centres. Regional heights are interpolated from a 1 km grid. Finer steps sample the same simulated terrain more densely. Narrow rivers, caves and thin beds can fall between samples. Cave passages include a procedural layout. The regional geology and the [chemical survey](CHEMISTRY.md) have separate histories.

`blocks.bin` keeps the simulated material, including interiors. The two visual exports share an occupancy grid and display palette. Exposed surfaces can be tinted by nearby land cover with procedural variations near transitions. Water colours vary with depth. These effects leave geometry and raw material IDs intact. In `tile.json`, `blocks` counts raw voxels and `display_blocks` counts coloured voxels. `srgb` gives three colour bytes. GLB materials include `extras.palette_id`. Adjacent faces of the same material are merged. Hidden faces are omitted, except that the solid faces behind water remain when the Water node is hidden.

The exporter follows the [MagicaVoxel VOX layout](https://github.com/ephtracy/voxel-model/blob/master/MagicaVoxel-file-format-vox.txt) and [binary glTF 2.0 layout](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html#glb-file-format-specification). The [contributor checks](../CONTRIBUTING.md) exercise both formats.

Keep the MIT license and copyright notices with redistributed copies. Read the [simulation notes](SIMULATOR.md) for the underlying model.
