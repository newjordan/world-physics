# World Physics for Godot

[Editable project with four landscapes](https://github.com/newjordan/world-physics/releases/download/v0.8.0/world-physics-godot.zip) · [Ready-to-run PCK](https://github.com/newjordan/world-physics/releases/download/v0.8.0/terrain-explorer.pck) · [Terrain data guide](https://github.com/newjordan/world-physics/blob/v0.8.0/docs/SURFACES.md)

Unzip the project into an empty directory. Open `project.godot` in Godot 4.5.1, wait for the GLBs to import and press **F5**. The project includes four generated landscapes, the terrain loader, ground collision, two optional shaders and a small explorer. Everything runs locally. The source checkout contains the project without the large samples.

For a quick look with Godot 4.5.1 on your path, run the PCK directly.

```sh
godot --main-pack terrain-explorer.pck
```

The PCK contains the imported game data and requires the Godot executable. Use the ZIP to edit the project.

## Explore the ground

Start at Bluewater Cove. Click beside the lake to move the marker. The bottom left shows elevation above sea level and the highest solid voxel in that column. Hover over the coloured bar to read individual material layers from the base of the volume to the sky. Turn off **Water** to inspect the submerged slopes. Switch to **Voxels** to compare the continuous lake bed with the block model.

| Control | Action |
|---|---|
| Drag / wheel / click | Orbit, zoom and select a ground sample |
| Arrows beside the title, `[` and `]` | Previous or next tile |
| 1–9 | Select a tile by folder order |
| V / M | Switch mesh / hide or show water |
| F / Enter | Fly / land near the selected point |
| WASD / Shift | Move / move faster |
| Mouse / Q and E | Look around / descend and climb while flying |
| Space | Jump while walking |
| Esc / R | Return to orbit and release the pointer / reset the camera |
| H | Hide or restore the instruments |

The walker looks for a gentle landing spot near the marker. It can hide water when no dry ground is available. Water is visual and has no collision or swimming physics. The player uses demo movement settings. At a 12 m voxel size, many steps are too high to jump. Fly to move between them.

## Use your own landscapes

From the [World Physics source checkout](https://github.com/newjordan/world-physics/tree/v0.8.0), build a quick version of the cove and put it in the starter.

```sh
cargo run --release --locked -- voxels 22 51 171 integrations/godot/tiles/bluewater_cove 12 --surface
```

The public cove uses `--fine --cache target/erosion` in place of `--surface`. That invokes the 16 m erosion model and can take minutes. Each crop needs a new directory. To use the ready-made samples with a source checkout, copy any [fine terrain](https://github.com/newjordan/world-physics/releases/tag/v0.7.0) or [regional voxel](https://github.com/newjordan/world-physics/releases/tag/v0.6.0) folders into `tiles/`. Open or rescan the project in the editor to import the files.

Each immediate subfolder of `tiles/` containing `tile.json` appears as a landscape. Keep `blocks.bin`, `terrain.glb` and `LICENSE` together with the manifest. Include `surface.glb` and `height.r16` for smooth terrain. Use original filenames from the ZIP. Use surface crops with solid ground for the walking demo.

The Python packager also accepts one tile directory or a directory containing several tiles. From the repository root, this example creates a new project folder and a ZIP using the standard library.

```sh
python3 tools/godot_pack.py integrations/godot/tiles target/my-terrain
```

## Reuse the loader

Copy `world_terrain.gd` and its UID into your project. Add the tile files under `res://tiles/` and let Godot import the GLBs. Attach the script to a **Node3D** and set **Tile Directory**, or call it from another node.

```gdscript
extends Node3D

func _ready() -> void:
    var land := WorldTerrain.new()
    add_child(land)
    var result := land.load_tile("res://tiles/bluewater_cove")
    if result != OK:
        push_error(error_string(result))
        return

    # Query local metres without waiting for a physics frame.
    var height := land.ground_height(Vector2.ZERO)
    if is_nan(height):
        return
    var point := Vector3(0, height, 0)
    print("Map metres ", land.map_position(point))
    print("Scene position ", land.to_global(point))
    var core := land.core_at(point)
    for z in range(core.size() - 1, -1, -1):
        if core[z] > 2:
            print("Top solid material ", land.palette[core[z]].name)
            break
```

- **Coordinates** use X east, Y up and Z south. The origin is the centre of the voxel floor. Pass local positions to queries. Convert a world-space hit with `land.to_local(hit.position)`. For multiple tiles, set each node’s position to its `map_origin` minus a common reference point.
- **Elevation** comes from the height raster using the mesh triangle diagonal, or from the top solid block in voxel mode. `ground_height(Vector2(x, z))` returns local Y in metres. Outside the tile, above a missing solid column or without the smooth raster it returns `NAN`. The eastern and southern boundaries belong to the next tile.
- **Material data** uses `land.block_at(point)` to convert a local position to east, south, up indices. `land.material_id(index)` returns −1 outside, 0 for air, 1 for sea and 2 for fresh water. Read names and RGB values from `land.palette[id]`. `core_at` returns the whole column bottom first. The material at the smooth surface and the nearest sampled solid can differ.
- **Collision** uses a static triangle mesh from Ground or Terrain. Set `build_collision` and `ground_layer` before loading. The smooth cut sides are decorative. Imported vertices can differ slightly from the raw elevation samples. For exact contact with rendered geometry, raycast in a physics frame. Use `load_tile(path, true)` for a block mesh, or omit the second argument to prefer smooth ground.
- **Appearance** uses embedded GLB colours by default. Set `water_visible` or `sides_visible` to hide water or smooth cut sides. The example assigns the optional `ground.gdshader` and `water.gdshader` through ShaderMaterial resources in `main.tscn`. Their grain and moving highlights leave geometry and material IDs unchanged.

## Test and export

The supplied Linux preset includes the raw files. In another export preset include `*.json,*.bin,*.r16,LICENSE,*/LICENSE` alongside all resources. From the populated project folder, run

```sh
godot --headless --import
godot --headless --fixed-fps 60 --script check.gd
godot --headless --export-pack Terrain ../terrain-explorer.pck
```

The check compares terrain rays with independent height queries, verifies the raw block indexing, switches meshes, hides water and tests landing. The published ZIP and PCK were tested with Godot 4.5.1 on Linux. Keep the MIT license and both project copyright notices with redistributed copies.
