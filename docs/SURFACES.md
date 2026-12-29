# Fine terrain

[Download the four landscapes](https://github.com/newjordan/world-physics/releases/download/v0.7.0/world-physics-fine-terrain.zip) · [Download the offline gallery](https://github.com/newjordan/world-physics/releases/download/v0.7.0/fine-terrain.html) · [Get the generator](https://github.com/newjordan/world-physics/tree/v0.7.0)

Open `index.html` from the ZIP or open the standalone gallery in a browser. Start at **Bluewater Cove** and hide the water. The lake covers a second depression behind the ridge. Switch from **Smooth** to **Voxels** to see the same lake bed in 12 m blocks. Drag to orbit, scroll to zoom and press Home to reset. Keyboard users can focus the landscape and use the arrows, + and −.

Use **Save smooth GLB** for a scene, **Save VOX** for a voxel editor or **Height** for an engine terrain system. The GLB download follows the selected view. The ZIP keeps the original filenames, scale data and MIT license together. The gallery uses WebGL 2 and browser gzip support. Static previews are available without 3D acceleration.

## Put the terrain into a scene

Each sample covers a square of World 22. The first image row faces north. All heights are metres above present sea level. The names are gallery labels.

| Folder | Landscape | Cell x, y | Width | Voxel | Map spacing | Height at black | Height at white |
|---|---|---|---:|---:|---:|---:|---:|
| cove | Bluewater Cove | 51, 171 | 1,536 m | 12 m | 6 m | 270 m | 758 m |
| hills | Folded Hills | 59, 139 | 2,048 m | 16 m | 8 m | −53 m | 578 m |
| ridge | High Divide | 179, 132 | 3,072 m | 24 m | 12 m | 1,012 m | 2,399 m |
| sands | Amber Sands | 92, 35 | 2,048 m | 16 m | 8 m | −56 m | 135 m |

### Mesh

Import `surface.glb` with vertex colours enabled. **Ground** has 257 × 257 vertices, 131,072 triangles, smooth normals and UV coordinates from (0, 0) at the northwest corner to (1, 1) at the southeast. The axis order is east, up, south. One unit is one metre. Both GLBs in a folder use the same coordinate system. Their local origin is at the centre of the voxel floor. To place one relative to another, subtract the two `glb_origin_m` arrays in `tile.json` and use the differences in east, elevation, south order.

- Keep **Ground** for terrain collision, painting or joining tiles. Remove **GroundSides** and **WaterSides** when placing it inside a larger map. These optional walls show a cut through the rock and the water at the edge. The base is open.
- Hide **Water** and **WaterSides** to replace the opaque water with your own shader. The mesh follows wet samples and extends one vertex under the shore where the ground clips it. Dry tiles omit water. The smooth model represents a single land surface, including the seabed.
- The matching `terrain.glb` has flat voxel faces. Use `terrain.vox` for the filled model or `blocks.bin` and `tile.json` for the original 128³ material grid, including the interior. See the [voxel guide](https://github.com/newjordan/world-physics/blob/v0.7.0/docs/VOXELS.md) for axis conventions and material IDs.

### Height fields and masks

For Bluewater Cove, import `height.png` as **16-bit grayscale data** or `height.r16` as **unsigned 16-bit little-endian** with no header. Set the resolution to 257 × 257, both horizontal spans to 1,536 m, vertical range to 488 m and base elevation to 270 m. Turn off colour conversion, gamma correction and lossy compression for height and mask data. A system that places its first row in the south needs a vertical flip for all three maps.

| File | Interpretation |
|---|---|
| `height.png` and `height.r16` | Same 65,536 possible values. Decode with `height_base_m + value × height_range_m / 65535`. The heights include river beds and exclude the water above them. |
| `color.png` | Unlit sRGB ground colour, also embedded as linear vertex colours. Use it once in your material to avoid multiplying the colours together. |
| `water.png` | Single-channel mask. A byte of 0 means dry, 128 means fresh water, 255 means sea. Use nearest-neighbour sampling for classification. |

In the `surface` section of `tile.json`, `side` counts vertices including both edges. Width is `(side − 1) × spacing_m`. Samples with both indices odd align with the voxel column centres. The first sample is at `origin_m` in east and south metres. Adjacent tiles may have different encoding ranges. Decode both to metres and share one row or column along a join. For common lighting across a seam, recompute normals after joining.

The Python standard library is enough to read a height. Run this from the unpacked ZIP.

```python
import json
import struct
from pathlib import Path

folder = Path("cove")
surface = json.loads((folder / "tile.json").read_text())["surface"]
n = surface["side"]
data = (folder / surface["raw"]).read_bytes()
assert len(data) == 2 * n * n

def height(x, y):
    if not 0 <= x < n or not 0 <= y < n:
        raise IndexError("outside the height field")
    value, = struct.unpack_from("<H", data, 2 * (y * n + x))
    return surface["height_base_m"] + value * surface["height_range_m"] / 65535

print(round(height(n // 2, n // 2), 3))
```

## Generate a crop

Use Rust 1.95 or newer from a v0.7.0 source checkout. Each export takes a new directory. The first command reproduces Bluewater Cove. The second gives a quick comparison at the same location.

```sh
cargo run --release --locked -- voxels 22 51 171 tile-cove 12 --fine --cache target/erosion
cargo run --release --locked -- voxels 22 51 171 tile-regional 12 --surface
```

- `--fine` uses the existing [erosion model](https://github.com/newjordan/world-physics/blob/v0.7.0/src/world/fine.rs) for both the voxel grid and surface exports. A first run can take minutes. `--cache DIR` is optional. It reuses 8 km simulation tiles grouped by world seal. A tile is about 7 MiB on disk. Crops near tile boundaries can need several tiles. Use a separate directory for the cache.
- `--surface` adds the mesh and maps to a regular voxel export and preserves the regional terrain and raw blocks. With neither option you get the original voxel files.
- Put these options after any [voxel size, side and bottom arguments](https://github.com/newjordan/world-physics/blob/v0.7.0/docs/VOXELS.md#make-a-tile). The map side is twice the voxel side plus one. An explicit bottom clips the volume vertically. The height map still describes the ground above that footprint.

## What the detail means

The regional atlas supplies one height per kilometre. Fine terrain starts from that landscape and models erosion by flowing water, uplift, slope failure and soil creep on a 16 m grid. The engine blends neighbouring simulation tiles, adds beaches and cuts channels. Smaller output spacing samples that model more densely. Bluewater Cove samples the 16 m model every 6 m.

The solver stops when its mean elevation change rate falls below 2% of mean uplift or after 60 million simulated years. `erosion_tiles` records the run length and final ratio (`settle`) for each contributing tile. High Divide reached the threshold. The other three samples reached the time limit. These are fictional landscapes. Narrow streams, caves and thin rock beds can fall between samples.

Rock, slope, land cover, temperature and procedural variation colour the smooth model. The pale snow tint and the colour of the water are visual effects. The edges sample 24 vertical intervals and fill cave openings for display. Use the raw grid to inspect actual rock, water and voids.

The project and sample pack include the MIT license. Keep the notices in `LICENSE` with redistributed copies. [Contributor checks](https://github.com/newjordan/world-physics/blob/v0.7.0/CONTRIBUTING.md#fine-terrain) cover the file formats, gallery and correspondence between meshes, voxels and maps.
